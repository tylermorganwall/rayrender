#ifndef RAYRENDER_GHOST_OPTICS_H
#define RAYRENDER_GHOST_OPTICS_H
#include <Rcpp.h>
#include "front_glass.h"
#include <array>
#include <vector>
#include <memory>
#include <cmath>
namespace ghost {
using std::fabs;
using std::sqrt;
#define ADAPTER_THREAD
#define RAY_ADAPTER_CODE(...) __VA_ARGS__
#include "ghost_adapter.inc"
#undef RAY_ADAPTER_CODE
#undef ADAPTER_THREAD
} // namespace ghost
class RayCamera;
class hitable;
class PointLightSet;
class InfiniteLight;

// Inputs are entrance-plane X/Y in mm and X/Y slopes toward the sensor.
// Outputs are X/Y on the rear vertex plane, two exit slopes, largest relative
// glass radius, largest iris radius in mm, and three bands of Fresnel throughput.
class GhostOptics {
public:
  using Input = std::array<double, 4>;
  using Output = std::array<double, 9>;
  GhostOptics(Rcpp::NumericMatrix glass, int axis, Rcpp::NumericVector coatings);
  static std::shared_ptr<const GhostOptics> Read(Rcpp::NumericMatrix glass, Rcpp::List spec,
                                                float irisShape);
  static frontglass::GlassAttachment ReadAttachment(Rcpp::NumericMatrix glass);
  Rcpp::List Fit();
  bool Transfer(size_t pair, const Input &input, double stop, Output &out, bool &fitted) const;
  size_t PairCount() const { return pairs.size(); }
  int Axis() const { return axis; }
  static void Render(RayCamera *camera, Rcpp::List image, hitable &world,
                     const PointLightSet *points, const InfiniteLight *environment);

private:
  static constexpr int terms = 35;
  struct PreparedRay {
    int cell = -1;
    std::array<double, terms> basis{};
    double cosine = 1, sine = 0, flipX = 1, flipY = 1;
  };
  PreparedRay Prepare(const Input &in) const;
  bool Transfer(size_t pair, const Input &in, const PreparedRay &prepared, double iris, Output &out,
                bool &fitted) const;
  struct Surface {
    double radius, z, diameter, before, after, coating;
    int cylinder;
  };
  std::array<int, 4> bins{};
  Input lower{}, upper{};
  int cells = 0;
  struct FitCell {
    std::array<Output, terms> c{};
    double glassError = 0, irisError = 0;
  };
  struct Pair {
    int front, rear;
  };
  bool Trace(Pair pair, const Input &in, Output &out, double iris = -1) const;
  bool FitOne(Pair pair, int cell, FitCell &fit) const;
  std::vector<Surface> surfaces;
  std::vector<Pair> pairs;
  std::vector<int> directory;
  std::vector<FitCell> fits;
  frontglass::GlassAttachment attachment{};
  int axis, samples = 0;
  float irisShape = 0;
  double clearFraction = 1;
  double strength = 1, pupilRadius = 0;
};
#endif
