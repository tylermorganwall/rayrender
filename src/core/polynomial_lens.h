#ifndef RAYRENDER_POLYNOMIAL_LENS_H
#define RAYRENDER_POLYNOMIAL_LENS_H

#include "ray.h"
#include "front_glass.h"
#include <array>
#include <memory>
#include <vector>

namespace pupil {
using std::atan2;
using std::cos;
using std::exp;
using std::fabs;
using std::floor;
using std::fmod;
using std::sin;
using std::sqrt;
using MaskPixel = std::array<float, 4>;
#define IRIS_MAP const MaskPixel *
#define RAY_PUPIL_CODE(...) __VA_ARGS__
#include "pupil_ray.inc"
#undef RAY_PUPIL_CODE
#undef IRIS_MAP
}
namespace front {
using std::atan2;
using std::cos;
using std::fabs;
using std::floor;
using std::sin;
#define RAY_FRONT_CODE(...) __VA_ARGS__
#include "front_optic.inc"
#undef RAY_FRONT_CODE
}
class RealisticCamera;
class GhostOptics;

// Distances are measured in metres from the front rim of the objective.
struct FrontAttachment {
  front::FrontModel model{};
  Float rimOffset = 0, distance = 0;
  Float PlaneZ(Float vertex, Float scale) const { return vertex + scale * rimOffset + distance; }
  void Apply(Ray &ray, Float planeZ) const;
};

// Version 1, shared with the Metal camera. Positions are metres at unit camera
// scale. A cell directory points to ten pairs of float4 quadratic coefficients.
struct LensIris {
  pupil::IrisModel model{0,1,0,0,0,0,0,1,0,0};
  std::vector<pupil::MaskPixel> pixels;
  pupil::FilmBasis film = pupil::film_basis(0,0,0,0);
  bool Active() const {
    return model.shape || model.width || model.obstruction || model.apodization || model.vignette;
  }
};

struct LensMount {
  FrontAttachment ideal{};
  frontglass::GlassAttachment glass{};
  int axis = 0;
  float squeeze = 1.5f;
};

class PolynomialLens {
public:
  using Record = std::array<float, 4>;
  using Records = std::vector<Record>;
  enum class Result { fallback, blocked, transmitted };
  static constexpr int fields = 32, columns = 12, rows = 6, terms = 10;
  static constexpr int directory = 1 + fields;
  static constexpr int firstCoefficient = directory + fields * columns * rows;
  static constexpr int maxRecords = firstCoefficient + fields * columns * rows * terms * 2;

  explicit PolynomialLens(Records records, FrontAttachment filter = {});
  explicit PolynomialLens(pupil::PupilModel model, FrontAttachment filter)
      : attachment(filter), pupilModel(model) {}
  frontglass::GlassAttachment glassAdapter{};
  LensIris iris;
  float squeeze = 1.5f;
  std::vector<LensMount> stack;
  int adapterAxis = 0; // 0 = bare objective, 1 = horizontal squeeze, 2 = vertical squeeze
  std::shared_ptr<const GhostOptics> ghosts;
  bool HasAnalyticPupil() const { return pupilModel.squeeze > 0; }
  const pupil::PupilModel &Pupil() const { return pupilModel; }
  const FrontAttachment &Attachment() const { return attachment; }
  static PolynomialLens Fit(const RealisticCamera &reference);
  Result Evaluate(const point3f &film, const point3f &rear, Float scale, Float stopRadius,
                  Float time, Ray *out, Float *transmission = nullptr) const;
  // Compare identical production pupil samples with the geometric tracer.
  struct Comparison {
    int transmitted = 0, fitted = 0, blocked = 0, mismatches = 0;
    double maxPosition = 0, maxDirection = 0;
  };
  Comparison Compare(const RealisticCamera &camera, int samples) const;
  const Records &Data() const { return records; }

private:
  Records records;
  FrontAttachment attachment;
  pupil::PupilModel pupilModel{};
};

#endif
