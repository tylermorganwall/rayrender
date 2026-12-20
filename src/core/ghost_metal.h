#ifndef RAYRENDER_GHOST_METAL_H
#define RAYRENDER_GHOST_METAL_H

#include <cstddef>
#include <memory>
#include <vector>

namespace ghostmetal {
#define GHOST_LAYOUT(...) __VA_ARGS__
#include "ghost_layout.inc"
#undef GHOST_LAYOUT
static_assert(sizeof(Params) == 16 && sizeof(Pair) == 8 && sizeof(Ray) == 188 &&
              sizeof(Result) == 32 && sizeof(Interface) == 28 &&
              sizeof(Fit) == 317 * sizeof(float));

struct Lens {
  std::vector<Interface> surfaces;
  std::vector<Pair> pairs;
  std::vector<Fit> fits;
  float iris;
};

// One frame owns its lens and bounded shared input/output buffers. Results
// remain valid until Run is called again. A failed batch commits no pixels.
class Session {
public:
  virtual ~Session() = default;
  virtual Ray *Inputs() = 0;
  virtual const Result *Run(std::size_t count) = 0;
  static std::unique_ptr<Session> Create(const Lens &lens, const std::vector<int> &directory,
                                         std::size_t capacity);
};
} // namespace ghostmetal
#endif
