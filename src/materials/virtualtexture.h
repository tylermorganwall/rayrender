#ifndef RAYRENDER_VIRTUAL_TEXTURE_H
#define RAYRENDER_VIRTUAL_TEXTURE_H

#include <array>
#include <cstdint>
#include <memory>
#include <string>
#include <vector>

struct TiledLevel {
  uint32_t width, height, first, columns;
};

struct TiledImage {
  uint32_t side;
  std::vector<TiledLevel> levels;
};

// One table and one resident pixel arena per render, shared by all graph nodes.
// Only the render thread changes mappings, between completed CPU/Metal passes.
class VirtualTextureCache {
public:
  explicit VirtualTextureCache(double memory_mb);
  ~VirtualTextureCache();
  const TiledImage &Open(const std::string &path);
  void Prepare();
  std::array<float, 3> Sample(const TiledImage &image, float u, float v, float lod, bool repeat) const;

  // A pass reports the desired pages even on a cache hit. At a camera change
  // old requests lose priority but the tiles themselves stay reusable.
  void BeginView(bool navigating = false);
  bool ResolveBeforeCommit() const;
  bool Refine(bool interactive);
  bool Pending() const;
  struct Report {
    size_t files = 0, pages = 0, resident = 0, bytes = 0, budget = 0;
    size_t loads = 0, evictions = 0, restarts = 0, requests = 0;
    size_t retraced_pixels = 0;
    uint32_t mip_bias = 0;
  } stats;

  // The Metal session wraps this page-aligned allocation without a copy.
  // Queue counters and streaming controls occupy the first twelve words.
  void *Storage() const;
  size_t StorageBytes() const;

private:
  struct State;
  std::unique_ptr<State> state;
};

#endif
