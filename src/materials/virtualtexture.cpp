#include "virtualtexture.h"
#include "texturecache.h"
#include <ImfChannelList.h>
#include <ImfFrameBuffer.h>
#include <ImfHeader.h>
#include <ImfTiledInputFile.h>
#include <ImfTestFile.h>
#include <half.h>
#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstring>
#include <future>
#include <map>
#include <cstdlib>
#include <stdexcept>
#ifdef __APPLE__
#include <unistd.h>
#endif

namespace {
// Check the header and tile offsets without decoding the source image.
// OpenEXR also supports single-level tiles and independent x/y resolutions.
// The CPU and Metal samplers require one chain of mip levels with square
// tiles. isComplete() checks the offset table. Page::Read checks the RGB
// values later, as each tile enters memory.
bool IsTexturePyramid(const Imf::TiledInputFile &file) {
  const auto &channels = file.header().channels();
  auto side = file.tileXSize();
  return file.levelMode() == Imf::MIPMAP_LEVELS && side == file.tileYSize() &&
         side >= 8 && side <= 1024 && file.isComplete() &&
         channels.findChannel("R") && channels.findChannel("G") && channels.findChannel("B");
}

// Layout shared with wavefront_textures.inc. Metal uses the first nine words
// as its ordinary queue counters. Only the request words change within a pass.
struct Header {
  uint32_t counters[9], bias, feedback, padding;
};
// Offsets count eight-byte pixels from the buffer base, just like Metal's
// half4 indexing. Zero is a safe marker for a missing page because the
// header and page table always occupy the beginning of the buffer.
struct Entry {
  uint32_t offset, requested;
};
struct Pixel {
  Imath::half rgb[3], pad;
};
static_assert(sizeof(Header) == 48 && sizeof(Entry) == 8 && sizeof(Pixel) == 8);
using RGB = std::array<float, 3>;

struct Source {
  Imf::TiledInputFile file;
  TiledImage image;
  explicit Source(const std::string &path) : file(path.c_str()) {}
};

struct Page {
  Source *source;
  int x, y, level;
  bool pinned;
  size_t last_use = 0;
  size_t Pixels() const {
    const auto &mip = source->image.levels[level];
    return pinned ? size_t(mip.width) * mip.height : size_t(source->image.side) * source->image.side;
  }
  void Read(Pixel *dest) const {
    Imf::FrameBuffer frame;
    int stride = pinned ? source->image.levels[level].width : source->image.side;
    const char *names[] = {"R", "G", "B"};
    for (int c = 0; c < 3; ++c)
      frame.insert(names[c], Imf::Slice(Imf::HALF, reinterpret_cast<char *>(&dest->rgb[c]),
                                       sizeof(Pixel), stride * sizeof(Pixel), 1, 1, 0, true, true));
    source->file.setFrameBuffer(frame);
    source->file.readTile(x, y, level);
    for (size_t i = 0; i < Pixels(); ++i)
      for (auto v : dest[i].rgb)
        if (!v.isFinite()) throw std::runtime_error("Nonfinite pixel in a tiled texture.");
  }
};

struct Batch {
  std::vector<uint32_t> ids;
  std::vector<Pixel> pixels;
};
}

struct VirtualTextureCache::State {
  // Pages and texture nodes keep pointers into these map entries while
  // other materials register files. Inserting a new key preserves them.
  std::map<std::string, Source> sources;
  std::vector<Page> pages;
  size_t bytes = 0, clock = 0, slot_pixels = 0, capacity = 0;
  std::unique_ptr<void, decltype(&std::free)> storage{nullptr, &std::free};
  Header *header = nullptr;
  bool navigating = false;
  Entry *entries = nullptr;
  Pixel *pixels = nullptr;
  std::vector<uint32_t> slots;
  std::vector<uint32_t> wanted;
  // Destroy the future before releasing its file handles, including on cancel.
  std::future<Batch> loading;
};

VirtualTextureCache::VirtualTextureCache(double mb) : state(std::make_unique<State>()) {
  if (!std::isfinite(mb) || mb < 1 || mb > 16384)
    throw std::runtime_error("texture_cache_mb must be between 1 and 16384 MiB.");
  stats.budget = size_t(mb * 1048576);
}
VirtualTextureCache::~VirtualTextureCache() = default;
void *VirtualTextureCache::Storage() const { return state->storage.get(); }
size_t VirtualTextureCache::StorageBytes() const { return state->bytes; }

bool VirtualTextureCache::CanOpen(const std::string &path) {
  // Ordinary scanline EXRs are valid inputs to texture_tiled(). Let the
  // image reader convert them without trying to open them as tiled files.
  if (!Imf::isTiledOpenExrFile(path.c_str())) return false;
  try {
    return IsTexturePyramid(Imf::TiledInputFile(path.c_str()));
  } catch (const std::exception &) {
    // An unreadable cache entry can be regenerated from its source.
    return false;
  }
}

const TiledImage &VirtualTextureCache::Open(const std::string &path) {
  auto &s = *state;
  auto key = fs::canonical(path).string();
  auto [it, inserted] = s.sources.try_emplace(key, key);
  auto &source = it->second;
  auto &image = source.image;
  if (!inserted) return image;
  if (s.header) throw std::runtime_error("Cannot register a tiled texture after rendering starts.");
  auto &file = source.file;
  image.side = file.tileXSize();
  // The file can change after R builds the material. Validate the handle
  // we will actually read before computing any page indices.
  if (!IsTexturePyramid(file))
    throw std::runtime_error("Expected a complete mipmapped RGB EXR with square tiles of size 8 to 1024.");
  for (int l = 0; l < file.numLevels(); ++l) {
    uint32_t w = file.levelWidth(l), h = file.levelHeight(l), columns = file.numXTiles(l);
    if (s.pages.size() + uint64_t(columns) * file.numYTiles(l) > stats.budget / sizeof(Entry))
      throw std::runtime_error("Tiled texture page table exceeds texture_cache_mb.");
    image.levels.push_back({w, h, uint32_t(s.pages.size()), columns});
    // Keep an overview and all smaller levels. They use compact rows instead
    // of one entire slot per tiny mip, so even a 1x1 mip costs just eight bytes.
    bool pinned = std::max(w, h) <= std::min(128u, image.side);
    if (!pinned) s.slot_pixels = std::max(s.slot_pixels, size_t(image.side) * image.side);
    for (int y = 0; y < file.numYTiles(l); ++y)
      for (int x = 0; x < file.numXTiles(l); ++x)
        s.pages.push_back({&source, x, y, l, pinned});
  }
  stats.files = s.sources.size();
  stats.pages = s.pages.size();
  return image;
}

void VirtualTextureCache::Prepare() {
  auto &s = *state;
  if (s.header) return;
  // Reserve the table and coarse levels first so every lookup has a
  // fallback. Size the remaining slots for the largest tile in the scene
  // so an evicted slot can serve a different image without fragmentation.
  size_t fixed = sizeof(Header) + sizeof(Entry) * s.pages.size(), dynamic = 0;
  for (const auto &page : s.pages) {
    if (page.pinned) fixed += sizeof(Pixel) * page.Pixels();
    else ++dynamic;
  }
#ifdef __APPLE__
  const size_t alignment = size_t(getpagesize());
#else
  const size_t alignment = alignof(std::max_align_t);
#endif
  // Metal wraps this allocation directly and needs a page-aligned length.
  // Round the budget down before rounding the final allocation up.
  const size_t limit = stats.budget / alignment * alignment;
  size_t slot_bytes = s.slot_pixels * sizeof(Pixel);
  if (fixed + slot_bytes > limit)
    throw std::runtime_error("Increase texture_cache_mb to hold the tiled overviews and one tile.");
  s.capacity = dynamic ? std::min(dynamic, (limit - fixed) / slot_bytes) : 0;
  stats.bytes = s.bytes = (fixed + s.capacity * slot_bytes + alignment - 1) / alignment * alignment;
#ifdef __APPLE__
  void *memory = nullptr;
  if (posix_memalign(&memory, alignment, s.bytes) != 0) throw std::bad_alloc();
  s.storage.reset(memory);
#else
  s.storage.reset(std::malloc(s.bytes));
  if (!s.storage) throw std::bad_alloc();
#endif
  // Pixel offsets in the table are measured from the start of the arena.
  std::memset(Storage(), 0, sizeof(Header) + s.pages.size() * sizeof(Entry));
  s.header = static_cast<Header *>(Storage());
  s.entries = reinterpret_cast<Entry *>(s.header + 1);
  s.pixels = static_cast<Pixel *>(Storage());
  size_t offset = (sizeof(Header) + s.pages.size() * sizeof(Entry)) / sizeof(Pixel);
  for (uint32_t id = 0; id < s.pages.size(); ++id) {
    const Page &page = s.pages[id];
    if (!page.pinned) continue;
    s.entries[id].offset = offset;
    page.Read(s.pixels + offset);
    offset += page.Pixels();
    ++stats.loads;
    ++stats.resident;
  }
  for (size_t i = 0; i < s.capacity; ++i)
    s.slots.push_back(uint32_t(offset + i * s.slot_pixels));
}

RGB VirtualTextureCache::Sample(const TiledImage &image, float u, float v, float lod, bool repeat) const {
  auto &s = *state;
  if (!s.header || !std::isfinite(u) || !std::isfinite(v) || !std::isfinite(lod)) return {};
  u = repeat ? u - std::floor(u) : std::clamp(u, 0.f, 1.f);
  v = repeat ? v - std::floor(v) : std::clamp(v, 0.f, 1.f);
  const int last = int(image.levels.size()) - 1;
  lod = std::clamp(lod + s.header->bias, 0.f, float(last));
  auto sample_level = [&](int desired) -> RGB {
    for (int l = desired; l <= last; ++l) {
      const auto &m = image.levels[l];
      // UVs start at the bottom left. The EXR starts at the top left.
      // Subtract half a texel so integer coordinates fall on pixel centers.
      float x = u * m.width - .5f, y = (1 - v) * m.height - .5f;
      int ix = int(std::floor(x)), iy = int(std::floor(y));
      float fx = x - ix, fy = y - iy;
      auto address = [repeat](int i, int size) {
        return repeat ? (i < 0 ? i + size : i % size) : std::clamp(i, 0, size - 1);
      };
      RGB value{};
      bool available = true;
      uint32_t previous = UINT32_MAX;
      for (int tap = 0; tap < 4; ++tap) {
        uint32_t a = address(ix + (tap & 1), m.width), b = address(iy + (tap >> 1), m.height);
        uint32_t id = m.first + (b / image.side) * m.columns + a / image.side;
        auto &entry = s.entries[id];
        // Record hits too, so eviction protects tiles this view still uses.
        // Ignore fallback levels. Workers only set a flag here and the
        // render thread collects it after all sampling workers finish.
        if (s.header->feedback && l == desired && id != previous && !s.pages[id].pinned) {
          std::atomic_ref<uint32_t>(entry.requested).store(1, std::memory_order_relaxed);
          previous = id;
        }
        if (!entry.offset) { available = false; continue; }
        uint32_t stride = s.pages[id].pinned ? m.width : image.side;
        const auto &pixel = s.pixels[entry.offset + (b % image.side) * stride + a % image.side];
        float weight = (tap & 1 ? fx : 1 - fx) * (tap & 2 ? fy : 1 - fy);
        for (int c = 0; c < 3; ++c) value[c] += weight * float(pixel.rgb[c]);
      }
      // Fall back as a whole footprint. Mixing individual missing taps creates
      // a visible seam across the edge of a resident page.
      if (available) return value;
    }
    return {};
  };
  RGB a = sample_level(int(lod));
  float blend = lod - int(lod);
  if (blend > 0) {
    auto b = sample_level(int(lod) + 1);
    for (int c = 0; c < 3; ++c) a[c] += blend * (b[c] - a[c]);
  }
  return a;
}

bool VirtualTextureCache::ResolveBeforeCommit() const {
  return !state->navigating && Pending();
}

void VirtualTextureCache::BeginView(bool navigating) {
  state->navigating = navigating;
  auto &s = *state;
  s.header->bias = stats.mip_bias = 0;
  s.header->feedback = 1;
  s.wanted.clear();
  for (size_t i = 0; i < s.pages.size(); ++i) s.entries[i].requested = 0;
}

bool VirtualTextureCache::Pending() const { return state->header->feedback != 0; }

bool VirtualTextureCache::Refine(bool interactive) {
  auto &s = *state;
  if (!Pending()) return false;
  // Snapshot just the first pass for a view. An unbounded sequence of new
  // diffuse bounces must not continually invalidate the film.
  if (s.wanted.empty()) {
    // Each first pass gets a new timestamp, including retries at a coarser
    // mip. A tile stamped with this value belongs to the current view.
    ++s.clock;
    for (uint32_t id = 0; id < s.pages.size(); ++id) {
      auto &entry = s.entries[id];
      if (entry.requested && !s.pages[id].pinned) {
        s.wanted.push_back(id);
        s.pages[id].last_use = s.clock;
      }
      entry.requested = 0;
    }
    stats.requests += s.wanted.size();
    if (s.wanted.size() > s.capacity) {
      // A consistent coarser mip avoids both arbitrary square holes and LRU
      // thrashing. The pinned overview guarantees termination.
      ++s.header->bias;
      stats.mip_bias = s.header->bias;
      s.wanted.clear();
      ++stats.restarts;
      return true;
    }
  }

  // Do not wait for stale camera I/O while navigating. At most one bounded
  // batch can be in flight. Publish only pages still wanted by this view.
  bool changed = false;
  for (;;) {
    if (s.loading.valid()) {
      if (interactive && s.loading.wait_for(std::chrono::seconds(0)) != std::future_status::ready)
        return false;
      Batch batch = s.loading.get();
      for (size_t i = 0; i < batch.ids.size(); ++i) {
        uint32_t id = batch.ids[i];
        // A read may have started before a camera move. Its result is still
        // useful if the new view independently requested the same page.
        if (s.pages[id].last_use != s.clock) continue;
        auto &entry = s.entries[id];
        if (entry.offset || s.slots.empty()) continue;
        entry.offset = s.slots.back();
        s.slots.pop_back();
        std::memcpy(s.pixels + entry.offset, batch.pixels.data() + i * s.slot_pixels,
                    s.slot_pixels * sizeof(Pixel));
        ++stats.loads;
        ++stats.resident;
        changed = true;
      }
    }
    std::vector<uint32_t> missing;
    for (uint32_t id : s.wanted)
      if (!s.entries[id].offset) missing.push_back(id);
    if (missing.empty()) {
      s.header->feedback = 0;
      if (changed) ++stats.restarts;
      return changed;
    }
    if (missing.size() > s.slots.size()) {
      // The capacity check above guarantees the full request fits. Evict
      // only older views' pages, keeping every hit from this pass valid
      // so Metal can retry just the pixels that missed.
      std::vector<uint32_t> victims;
      for (uint32_t id = 0; id < s.pages.size(); ++id)
        if (s.entries[id].offset && !s.pages[id].pinned && s.pages[id].last_use < s.clock)
          victims.push_back(id);
      std::stable_sort(victims.begin(), victims.end(), [&](uint32_t a, uint32_t b) {
        return s.pages[a].last_use < s.pages[b].last_use;
      });
      for (auto id : victims) {
        s.slots.push_back(s.entries[id].offset);
        s.entries[id].offset = 0;
        ++stats.evictions;
        --stats.resident;
        if (missing.size() <= s.slots.size()) break;
      }
    }
    // Stage at most 8 MiB. A worker only touches its EXR handle and private
    // pixels. It never calls R or accesses the resident arena.
    size_t batch_limit = 8388608 / (s.slot_pixels * sizeof(Pixel));
    missing.resize(std::min(batch_limit, missing.size()));
    auto read = [&s, ids = std::move(missing)]() mutable {
      Batch batch;
      batch.ids = std::move(ids);
      batch.pixels.resize(batch.ids.size() * s.slot_pixels);
      for (size_t i = 0; i < batch.ids.size(); ++i)
        s.pages[batch.ids[i]].Read(batch.pixels.data() + i * s.slot_pixels);
      return batch;
    };
    if (!interactive) Rcpp::checkUserInterrupt();
    s.loading = std::async(interactive ? std::launch::async : std::launch::deferred, std::move(read));
  }
}

Rcpp::List TextureCache::TiledReport() const {
  const auto &r = tiled->stats;
  return Rcpp::List::create(Rcpp::_["files"] = double(r.files), Rcpp::_["pages"] = double(r.pages),
      Rcpp::_["resident"] = double(r.resident), Rcpp::_["bytes"] = double(r.bytes),
      Rcpp::_["budget"] = double(r.budget), Rcpp::_["loads"] = double(r.loads),
      Rcpp::_["evictions"] = double(r.evictions), Rcpp::_["requests"] = double(r.requests),
      Rcpp::_["retraced_pixels"] = double(r.retraced_pixels),
      Rcpp::_["restarts"] = double(r.restarts), Rcpp::_["mip_bias"] = int(r.mip_bias));
}
