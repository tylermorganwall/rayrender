#ifndef RAYRENDER_GHOST_OPTICS_H
#define RAYRENDER_GHOST_OPTICS_H
#include <Rcpp.h>
#include "polynomial_lens.h"
float ReadSqueeze(Rcpp::NumericMatrix descriptor);
std::vector<LensMount> ReadLensStack(Rcpp::NumericMatrix descriptor);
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
class InfiniteAreaLight;
class RayMatrix;
namespace RcppThread { class ThreadPool; }

// Inputs are entrance-plane X/Y in mm and X/Y slopes toward the sensor.
// Outputs are X/Y on the rear vertex plane, two exit slopes, largest relative
// glass radius, largest iris radius in mm, and three bands of Fresnel throughput.
struct LensTrace {
  using Input = std::array<double, 4>;
  using Output = std::array<double, 9>;
  // Geometry in unscaled prescription millimetres at the current focus.
  struct Sensor {
    double rear, width, height;
  };
  struct Surface {
    double radius, z, diameter, before, after, coating;
    int cylinder;
    front::FrontModel plate{};
    frontglass::GlassAttachment facet{};
    // Ideal filter clearances are physical metres, independent of camera_scale.
    double fixedDistance = 0;
    double Vertex(double mm) const { return z + fixedDistance/mm; }
  };
  struct Pair {
    int front, rear;
  };
  struct SensorBounce {
    vec3<double> point{0., 0., 0.}, direction{0., 0., 0.};
    Output throughput{};
    bool valid = false;
  };
  enum class Segment { complete, movingCylinder, fixedGlass, clearPupil, focus };
  bool Trace(Pair pair, const Input &in, Output &out, double iris = -1, double mm = .001,
             const SensorBounce *bounce = nullptr, Segment segment = Segment::complete) const;
  bool Project(const Output &ray, const Sensor &sensor, double &x, double &y, double &t) const;
  // This view borrows the current prescription. It needs no fitted profile,
  // ghost pairs or R objects when tracing a point for focus.
  const std::vector<Surface> &surfaces;
  const LensIris &opening;
};

class GhostOptics {
public:
  using Input = LensTrace::Input;
  using Output = LensTrace::Output;
  using Sensor = LensTrace::Sensor;
  GhostOptics(Rcpp::NumericMatrix glass, int axis, Rcpp::NumericVector coatings);
  static std::shared_ptr<const GhostOptics> Read(Rcpp::NumericMatrix glass, Rcpp::List spec,
                                                const LensIris &iris);
  static frontglass::GlassAttachment ReadAttachment(Rcpp::NumericMatrix glass);
  Rcpp::List Fit();
  bool Transfer(size_t pair, const Input &input, double stop, Output &out, bool &fitted,
                const Sensor *sensor = nullptr) const;
  size_t PairCount() const { return pairs.size() + sensorTargets.size(); }
  int Axis() const { return axis; }
private:
  friend class GhostPass;
  class Transport;
  static constexpr int terms = 35;
  using Surface = LensTrace::Surface;
  using Pair = LensTrace::Pair;
  using SensorBounce = LensTrace::SensorBounce;
  using Segment = LensTrace::Segment;
  struct PreparedRay {
    SensorBounce bounce;
    std::array<double, 3> entrancePower{1, 1, 1};
    double entranceRadius = 0;
    int cell = -1;
    std::array<double, terms> basis{};
    double cosine = 1, sine = 0, flipX = 1, flipY = 1;
  };
  PreparedRay Prepare(const Input &in, double iris, double mm, const Sensor *sensor) const;
  bool ReflectSensor(const Input &in, double iris, double mm, const Sensor &sensor,
                     SensorBounce &bounce) const;
  bool Transfer(size_t pair, const Input &in, const PreparedRay &prepared, double iris, Output &out,
                bool &fitted, double mm = .001) const;
  std::array<int, 4> bins{};
  Input lower{}, upper{};
  int cells = 0;
  struct FitCell {
    std::array<Output, terms> c{};
    double glassError = 0, irisError = 0;
  };
  LensTrace Geometry() const { return {surfaces, opening}; }
  void SetConverterTravel(const std::vector<float> &travel);
  bool FitOne(Pair pair, int cell, FitCell &fit) const;
  std::vector<Surface> surfaces;
  std::vector<size_t> converterGaps;
  std::vector<Pair> pairs;
  // Only glass pairs index the sparse map. Sensor paths depend on film pose.
  std::vector<int> sensorTargets;
  std::array<double, 3> sensorReflectance{};
  // Only the small surface list moves. Camera exposures share the same
  // immutable fit of the stationary glass, including during a focus pull.
  struct Calibration {
    std::vector<int> directory;
    std::vector<FitCell> fits;
  };
  std::shared_ptr<const Calibration> calibration = std::make_shared<Calibration>();
  frontglass::GlassAttachment attachment{};
  int axis, samples = 0;
  enum class Reconstruction : unsigned char { adaptive, bilinear, wavelet };
  Reconstruction reconstruction = Reconstruction::adaptive;
  LensIris opening;
  bool stacked = false;
  double clearFraction = 1;
  double strength = 1, pupilRadius = 0;
};

// One exposure, shared by progressive display and the final linear composite.
// The scene owns the light sources and the render pool outlives the pass.
class GhostPass {
public:
  // An open preview can outlive the configured exposure. A finite render
  // advances toward that budget and keeps any extra preview samples.
  enum class Update { Refine, Budgeted, Finish };

  GhostPass(hitable &world, const PointLightSet *points, const InfiniteAreaLight *background,
            RcppThread::ThreadPool &pool, bool metal);
  ~GhostPass();
  void Reset();
  bool Toggle(const RayCamera *camera);
  bool Enabled() const { return enabled; }
  void Preview(RayCamera *camera, RayMatrix &display, Update update);
  void Finish(RayCamera *camera, Rcpp::List image);

private:
  struct State;
  std::unique_ptr<State> state;
  hitable &world;
  const PointLightSet *points;
  const InfiniteAreaLight *background;
  RcppThread::ThreadPool &pool;
  bool metal;
  // The switch belongs to this render and survives camera/film resets.
  bool enabled = true;
  static bool Configured(const RayCamera *camera);
  void Advance(RayCamera *camera, RayMatrix *display, Update update);
};
#endif
