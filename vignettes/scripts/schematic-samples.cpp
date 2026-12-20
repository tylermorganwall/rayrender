// Offline probes for the vignette. Both models come from the renderer headers.
#include <Rcpp.h>
#include <array>
#include <cmath>

namespace pupil {
using namespace std;
#define IRIS_MAP const std::array<float, 4> *
#define RAY_PUPIL_CODE(...) __VA_ARGS__
#include "pupil_ray.inc"
#undef RAY_PUPIL_CODE
#undef IRIS_MAP
}

namespace front {
using namespace std;
#define RAY_FRONT_CODE(...) __VA_ARGS__
#include "front_optic.inc"
#undef RAY_FRONT_CODE
}

// Follow scene light in the selected meridian. The primary camera travels in
// reverse, so the afocal height and slope multipliers trade places here.
// [[Rcpp::export]]
Rcpp::NumericVector diagram_plate(Rcpp::NumericVector p, double angle, double height,
                                  double slope) {
  const double rad = std::acos(-1.0) / 180;
  const double c = std::cos(angle * rad), s = std::sin(angle * rad);
  front::FrontModel plate{int(p[0]), float(std::cos(p[2]*rad)), float(std::sin(p[2]*rad)),
    float(p[3]/1000), float(p[1]), float(p[4]/1000), float(1/p[6]),
    float(std::tan(p[7]*rad)), int(p[8])};
  auto hit = front::transfer_front_ray(plate, c*height/1000, s*height/1000,
                                       c*slope, s*slope, 1);
  if (std::abs(hit.dy*c - hit.dx*s) > 1e-6)
    Rcpp::stop("Ray left the illustrated section");
  return Rcpp::NumericVector::create(1000*(hit.x*c + hit.y*s), hit.dx*c + hit.dy*s);
}

namespace anamorphic {
using namespace std;
#define ADAPTER_THREAD
#define RAY_ADAPTER_CODE(...) __VA_ARGS__
#include "ghost_adapter.inc"
#undef RAY_ADAPTER_CODE
#undef ADAPTER_THREAD
}

// [[Rcpp::export]]
Rcpp::NumericMatrix cylindrical_surfaces(double squeeze = 1.5) {
  Rcpp::NumericMatrix rows(4, 4);
  for (int i = 0; i < 4; ++i) {
    rows(i, 0) = anamorphic::adapter_radius(i, squeeze);
    double next = i < 3 ? anamorphic::adapter_vertex(i+1, squeeze) : anamorphic::adapter_length(squeeze);
    rows(i, 1) = next - anamorphic::adapter_vertex(i, squeeze);
    rows(i, 2) = i % 2 == 0 ? 1.5 : 1.0;
    rows(i, 3) = anamorphic::adapter_diameter(i);
  }
  return rows;
}

// [[Rcpp::export]]
Rcpp::NumericMatrix diagram_pupil_samples(Rcpp::NumericVector p, double focal_mm,
                                         double diameter_mm, double film_mm,
                                         double field, int count) {
  const double rad = std::acos(-1.0) / 180;
  pupil::PupilModel model{float(p[0]), float(p[1]), float(p[2]), float(p[3]),
    float(p[4]), float(p[5]), float(p[6]), float(p[7]), float(std::tan(p[8]*rad)),
    float(std::tan(p[9]*rad)), float(p[10]/1000), float(p[11]/1000)};
  const double focal = focal_mm / 1000, radius = diameter_mm / 2000, diagonal = film_mm / 1000;
  const double spacing = 2*focal / (1 + std::sqrt(1 - 4*focal/3.0));
  const double height = field * diagonal / (2 * std::sqrt(2.0));
  pupil::IrisModel iris{0, 1, 0, 0, 0, 0, 0, float(radius), 0, 0};
  Rcpp::NumericMatrix samples(count, 5);
  for (int i = 0; i < count; ++i) {
    double u = (i + .5) / count;
    double v = std::fmod(i * .6180339887498949, 1.0);
    auto r = pupil::sample_camera_pupil(model, height, height, diagonal, u, v,
                                        focal, spacing, radius, radius, iris, nullptr);
    if (r.weight <= 0) continue;
    samples(i,0) = 1000*r.ox;
    samples(i,1) = 1000*r.oy;
    double t = (2.0 - r.oz) / r.dz;
    samples(i,2) = 1000*(r.ox + t*r.dx);
    samples(i,3) = 1000*(r.oy + t*r.dy);
    samples(i,4) = r.weight;
  }
  return samples;
}
