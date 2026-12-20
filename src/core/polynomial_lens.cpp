#include "polynomial_lens.h"
#include "camera.h"
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <random>

namespace {
using Values = std::array<double, 8>;
using Coefficients = std::array<Values, PolynomialLens::terms>;

int cellIndex(int field, int x, int y) {
  return PolynomialLens::directory + (field * PolynomialLens::columns + x) * PolynomialLens::rows +
         y;
}

template <class T> std::array<T, 10> basis(T r, T x, T y) {
  return {T(1), r, x, y, r * r, x * x, y * y, r * x, r * y, x * y};
}

// Fit the full quadratic (including all mixed terms). Axial samples determine
// slopes and curvature; four symmetric edge samples determine each mixed term.
// Corners and interior validation samples do not participate in the fit.
template <class Sample>
bool fitCell(Sample sample, Coefficients &c, Float rearRadius, float &stopError) {
  if (!sample({0, 0, 0}, c[0]))
    return false;
  for (int axis = 0; axis < 3; ++axis) {
    std::array<double, 3> p{};
    Values plus, minus;
    p[axis] = 1;
    if (!sample(p, plus))
      return false;
    p[axis] = -1;
    if (!sample(p, minus))
      return false;
    for (int j = 0; j < 8; ++j) {
      c[1 + axis][j] = (plus[j] - minus[j]) / 2;
      c[4 + axis][j] = (plus[j] + minus[j]) / 2 - c[0][j];
    }
  }
  int term = 7;
  for (int a = 0; a < 3; ++a)
    for (int b = a + 1; b < 3; ++b, ++term) {
      for (int u : {-1, 1})
        for (int v : {-1, 1}) {
          std::array<double, 3> p{};
          p[a] = u;
          p[b] = v;
          Values value;
          if (!sample(p, value))
            return false;
          for (int j = 0; j < 8; ++j)
            c[term][j] += u * v * value[j] / 4;
        }
    }

  const double positionTolerance = 0.0004 * rearRadius;
  double worstStop = 0;
  for (double offset : {1.0, 0.5})
    for (int i = 0; i < 8; ++i) {
      double r = (i & 1) ? offset : -offset;
      double x = (i & 2) ? offset : -offset;
      double y = (i & 4) ? offset : -offset;
      Values error;
      if (!sample({r, x, y}, error))
        return false;
      auto weights = basis(r, x, y);
      for (int k = 0; k < PolynomialLens::terms; ++k)
        for (int j = 0; j < 8; ++j)
          error[j] -= weights[k] * c[k][j];
      double position = std::hypot(error[0], std::hypot(error[1], error[2]));
      double direction = std::hypot(error[4], std::hypot(error[5], error[6]));
      worstStop = std::max(worstStop, std::hypot(error[3], error[7]));
      if (position > positionTolerance || direction > 0.00006 || worstStop > positionTolerance)
        return false;
    }
  stopError = float(4 * worstStop + 0.00001 * rearRadius);
  return true;
}
} // namespace

PolynomialLens PolynomialLens::Fit(const RealisticCamera &cam) {
  Records data(firstCoefficient);
  Float filmRadius = cam.diag / 2, rear = cam.LensRearZ(), radius = cam.RearElementRadius();
  data[0] = {float(rear), float(filmRadius), float(radius), 1};
  for (int f = 0; f < fields; ++f) {
    Float r0 = filmRadius * f / fields, r1 = filmRadius * (f + 1) / fields;
    // This search only places the fit. Outside its domain we trace the glass.
    auto bounds = cam.BoundExitPupil(r0, r1, 4096);
    Float lo = bounds.pMin[0], hi = bounds.pMax[0];
    Float top = std::max(-bounds.pMin[1], bounds.pMax[1]);
    data[1 + f] = {float(lo), float(hi), float(top), 0};
    for (int i = 0; i < columns; ++i)
      for (int j = 0; j < rows; ++j) {
        auto sample = [&](std::array<double, 3> p, Values &value) {
          Float field = r0 + (p[0] + 1) * 0.5 * (r1 - r0);
          Float x = lo + (hi - lo) * (i + (p[1] + 1) * 0.5) / columns;
          Float y = top * (j + (p[2] + 1) * 0.5) / rows;
          RealisticCamera::LensProbe probe;
          Ray ray;
          if (!cam.TraceFilm<true>(
                  Ray(point3f(field, 0, 0), unit_vector(vec3f(x - field, y, rear))), &ray,
                  &probe) ||
              probe.clearance < 0.002)
            return false;
          auto d = unit_vector(ray.d);
          value = {ray.o[0], ray.o[1], ray.o[2] - rear, probe.stop[0], d[0],
                   d[1],     d[2],     probe.stop[1]};
          return std::all_of(value.begin(), value.end(), [](double a) { return std::isfinite(a); });
        };
        Coefficients coefficients{};
        float stopError;
        if (!fitCell(sample, coefficients, radius, stopError))
          continue;
        data[cellIndex(f, i, j)] = {float(data.size()), stopError, 0, 0};
        for (const auto &v : coefficients) {
          data.push_back({float(v[0]), float(v[1]), float(v[2]), float(v[3])});
          data.push_back({float(v[4]), float(v[5]), float(v[6]), float(v[7])});
        }
      }
  }
  return PolynomialLens(std::move(data));
}

void FrontAttachment::Apply(Ray &ray, Float planeZ) const {
  if (ray.d[2] <= 0) return;
  Float t = (planeZ - ray.o[2]) / ray.d[2];
  if (t < 0) return;
  point3f hit = ray(t);
  auto out = front::transfer_front_ray(model, hit[0], hit[1], ray.d[0], ray.d[1], ray.d[2]);
  if (!out.changed) return;
  ray.o = point3f(out.x, out.y, hit[2]);
  ray = ray.WithDirection(unit_vector(vec3f(out.dx, out.dy, ray.d[2])));
}

PolynomialLens::PolynomialLens(Records data, FrontAttachment filter)
    : records(std::move(data)), attachment(filter) {
  auto invalid = [] { throw std::invalid_argument("Invalid version-1 polynomial lens profile."); };
  if (records.size() < firstCoefficient || records.size() > maxRecords ||
      (records.size() - firstCoefficient) % (2 * terms) != 0)
    invalid();
  for (const Record &row : records)
    for (float x : row)
      if (!std::isfinite(x))
        invalid();
  if (!(records[0][0] > 0 && records[0][1] > 0 && records[0][2] > 0 && records[0][3] == 1))
    invalid();
  for (int i = 1; i < directory; ++i)
    if (!(records[i][1] > records[i][0] && records[i][2] > 0))
      invalid();
  for (int i = directory; i < firstCoefficient; ++i) {
    float offset = records[i][0];
    if (offset == 0)
      continue;
    if (offset < firstCoefficient || offset + 2 * terms > records.size() ||
        offset != std::floor(offset) || (int(offset) - firstCoefficient) % (2 * terms) ||
        records[i][1] < 0)
      invalid();
  }
}

PolynomialLens::Result PolynomialLens::Evaluate(const point3f &film, const point3f &rear,
                                                Float scale, Float stopRadius, Float time,
                                                Ray *out, Float *transmission) const {
  if (stopRadius < 0)
    return Result::fallback;
  // Intersect the same incident ray with the calibration film plane. Focusing
  // translates this plane relative to the rear vertex; no coefficients change.
  const auto &meta = records[0];
  Float px = rear[0] / scale, py = rear[1] / scale;
  Float fx = px + (film[0] - rear[0]) * meta[0] / (rear[2] - film[2]);
  Float fy = py + (film[1] - rear[1]) * meta[0] / (rear[2] - film[2]);
  Float radius = std::sqrt(fx * fx + fy * fy);
  Float field = radius * fields / meta[1];
  if (!(field >= 0 && field < fields))
    return Result::fallback;
  int f = int(field);
  Float cs = radius > 0 ? fx / radius : 1, sn = radius > 0 ? fy / radius : 0;
  Float tangent = cs * py - sn * px;
  const auto &band = records[1 + f];
  Float x = (cs * px + sn * py - band[0]) * columns / (band[1] - band[0]);
  Float y = std::abs(tangent) * rows / band[2];
  if (!(x >= 0 && x < columns && y >= 0 && y < rows))
    return Result::fallback;
  const auto &cell = records[cellIndex(f, int(x), int(y))];
  int start = int(cell[0]);
  if (!start)
    return Result::fallback;
  auto weights =
      basis(float(2 * (field - f) - 1), float(2 * (x - int(x)) - 1), float(2 * (y - int(y)) - 1));
  Record origin{}, direction{};
  for (int k = 0; k < terms; ++k)
    for (int j = 0; j < 4; ++j) {
      origin[j] += weights[k] * records[start + 2 * k][j];
      direction[j] += weights[k] * records[start + 2 * k + 1][j];
    }
  Float stop = std::sqrt(Sqr(origin[3]) + Sqr(direction[3]));
  if (stop > stopRadius + cell[1])
    return Result::blocked;
  if (stop >= stopRadius - cell[1])
    return Result::fallback;
  if (iris.Active()) {
    float mask = pupil::fitted_pupil_mask(origin[3], direction[3], tangent, cs, sn,
                                         stopRadius, iris.model, iris.pixels.data(), cell[1]);
    if (mask < 0) return Result::fallback;
    if (mask == 0) return Result::blocked;
    if (transmission) *transmission = mask;
  }
  if (tangent < 0) {
    origin[1] = -origin[1];
    direction[1] = -direction[1];
  }
  *out = Ray(point3f(scale * (cs * origin[0] - sn * origin[1]),
                     scale * (sn * origin[0] + cs * origin[1]), rear[2] + scale * origin[2]),
             vec3f(cs * direction[0] - sn * direction[1], sn * direction[0] + cs * direction[1],
                   direction[2]),
             time);
  return Result::transmitted;
}

PolynomialLens::Comparison PolynomialLens::Compare(const RealisticCamera &cam, int samples) const {
  Comparison stats;
  std::mt19937 random(34928);
  auto uniform = [&]() { return Float((random() + 0.5) / 4294967296.0); };
  const auto extent = cam.GetPhysicalExtent();
  for (int i = 0; i < samples; ++i) {
    Float u = uniform(), v = uniform();
    auto film = extent.Lerp(point2f(u, v));
    point3f origin = cam.FilmPoint(film);
    u = uniform();
    v = uniform();
    auto rear = cam.SampleExitPupil(point2f(origin[0],origin[1]), point2f(u, v), nullptr);
    Ray exact, fitted;
    bool transmitted = cam.TraceLensesFromFilm(Ray(origin, unit_vector(rear - origin)), &exact);
    auto result =
        Evaluate(origin, rear, cam.lens_source->camera_scale, cam.polynomialStop, 0, &fitted);
    stats.transmitted += transmitted;
    if (result == Result::fallback)
      continue;
    stats.fitted += result == Result::transmitted;
    stats.blocked += result == Result::blocked;
    stats.mismatches += transmitted != (result == Result::transmitted);
    if (transmitted && result == Result::transmitted) {
      stats.maxPosition = std::max(stats.maxPosition, double((exact.o - fitted.o).length()));
      stats.maxDirection = std::max(
          stats.maxDirection, double((unit_vector(exact.d) - unit_vector(fitted.d)).length()));
    }
  }
  return stats;
}
