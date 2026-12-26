#include <Rcpp.h>
#include "materials/virtualtexture.h"
#include <ImfChannelList.h>
#include <ImfFrameBuffer.h>
#include <ImfHeader.h>
#include <ImfTiledOutputFile.h>
#include <half.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <vector>

// texture_tiled() calls this once on a cache miss. Only the finest level
// reads from R. Each coarser level filters its children before releasing
// their pixels, so building the next level requires no reads from disk.
// [[Rcpp::export(rng = false)]]
void write_texture_pyramid(std::string path, int width, int height, int side,
                           Rcpp::Function window, bool srgb) {
  if (width < 1 || height < 1 || side < 8 || side > 1024 || (side & (side - 1)))
    Rcpp::stop("Invalid texture dimensions or tile size.");
  Imf::Header header(width, height);
  // ROUND_UP preserves the last row and column when a dimension is odd.
  // The box filter below duplicates that edge to complete each 2x2 block.
  header.setTileDescription(Imf::TileDescription(side, side, Imf::MIPMAP_LEVELS, Imf::ROUND_UP));
  // Children are emitted before their parent. Avoid buffering all the
  // out-of-order compressed tiles inside OpenEXR.
  header.lineOrder() = Imf::RANDOM_Y;
  const char *names[] = {"R", "G", "B"};
  for (auto name : names) header.channels().insert(name, Imf::Channel(Imf::HALF));
  Imf::TiledOutputFile output(path.c_str(), header);
  using Pixel = std::array<Imath::half, 3>;
  using Tile = std::vector<Pixel>;

  // Visit the pyramid depth first. Hold at most one working tile per level,
  // even for a file-backed source much larger than memory.
  auto emit = [&](auto &self, int level, int tx, int ty) -> Tile {
    Rcpp::checkUserInterrupt();
    int x0 = tx * side, y0 = ty * side;
    int nx = std::min(side, output.levelWidth(level) - x0);
    int ny = std::min(side, output.levelHeight(level) - y0);
    Tile tile(side * ny);
    if (level == 0) {
      // OpenEXR counts from (0, 0) in x,y order. The R window starts at
      // (1, 1) in row,column order and returns an array shaped [ny, nx, 3].
      Rcpp::NumericVector pixels = window(y0 + 1, x0 + 1, ny, nx);
      if (pixels.size() != 3 * nx * ny) Rcpp::stop("Expected a three-channel texture window.");
      // Convert column-major channel planes to interleaved RGB rows. Decode
      // sRGB here so every subsequent average is taken in linear light.
      for (int y = 0; y < ny; ++y)
        for (int x = 0; x < nx; ++x)
          for (int c = 0; c < 3; ++c) {
            double value = pixels[y + ny * (x + nx * c)];
            if (srgb && value > .04045) value = std::pow((value + .055) / 1.055, 2.4);
            else if (srgb) value /= 12.92;
            if (!std::isfinite(value) || std::abs(value) > 65504)
              Rcpp::stop("Texture pixels must be finite and fit in half precision.");
            tile[y * side + x][c] = float(value);
          }
    } else {
      // An even tile edge keeps each linear-light box filter inside a child.
      // Replicate the last sample on odd edges and one-pixel strips.
      for (int dy = 0; dy < 2; ++dy) {
        int cy = ty * 2 + dy;
        if (cy >= output.numYTiles(level - 1)) continue;
        int h = std::min(side, output.levelHeight(level - 1) - cy * side);
        for (int dx = 0; dx < 2; ++dx) {
          int cx = tx * 2 + dx;
          if (cx >= output.numXTiles(level - 1)) continue;
          int w = std::min(side, output.levelWidth(level - 1) - cx * side);
          auto child = self(self, level - 1, cx, cy);
          for (int y = 0; y < h; y += 2)
            for (int x = 0; x < w; x += 2) {
              int row = y * side, below = std::min(y + 1, h - 1) * side;
              int right = std::min(x + 1, w - 1);
              // Each child contributes one quadrant. Include its offset
              // before halving so partial edge tiles land in the right place.
              auto &out = tile[((dy * side + y) / 2) * side + (dx * side + x) / 2];
              for (int c = 0; c < 3; ++c)
                out[c] = .25f * (float(child[row+x][c]) + float(child[row+right][c]) +
                                  float(child[below+x][c]) + float(child[below+right][c]));
            }
        }
      }
    }
    // The two true flags make OpenEXR address each tile from its own origin.
    // Even a partial tile uses the full tile width as its row stride.
    Imf::FrameBuffer frame;
    for (int c = 0; c < 3; ++c)
      frame.insert(names[c], Imf::Slice(Imf::HALF, reinterpret_cast<char *>(&tile[0][c]),
                                       sizeof(Pixel), side * sizeof(Pixel), 1, 1, 0, true, true));
    output.setFrameBuffer(frame);
    output.writeTile(tx, ty, level);
    return tile;
  };
  emit(emit, output.numLevels() - 1, 0, 0);
}

// R uses this probe for both source EXRs and previously cached files.
// Keep the eligibility rules in the renderer so both paths agree on which
// files can be streamed directly.
// [[Rcpp::export(rng = false)]]
bool is_texture_pyramid(std::string path) {
  return VirtualTextureCache::CanOpen(path);
}
