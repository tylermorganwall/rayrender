#include "ghost_optics.h"
#include "polynomial_lens.h"
#include "../math/vec3.h"
#include <algorithm>
#include <limits>
#include <complex>

namespace {
using V = vec3<double>;
constexpr double slopes = .40; // exact tracing outside the calibrated field
constexpr double wavelength[3] = {610, 550, 460};

double fresnel(double ni, double nt, double ci, double ct, double film, int band) {
  auto amplitude = [](double a, double b) { return (a - b) / (a + b); };
  if (film == 0) {
    double s = amplitude(ni * ci, nt * ct), p = amplitude(nt * ci, ni * ct);
    return .5 * (s * s + p * p);
  }
  constexpr double nc = 1.38;
  double cc2 = 1 - (ni * ni / (nc * nc)) * (1 - ci * ci);
  if (cc2 <= 0) {
    // A finite low-index film between two higher-index glasses can transmit
    // via an evanescent field even above the first interface's critical angle.
    using C = std::complex<double>;
    C cc(0, std::sqrt(std::max(1e-20, -cc2)));
    double propagation = std::exp(-4 * M_PI * nc * film * cc.imag() / wavelength[band]);
    auto power = [propagation](C a, C b, C c) {
      C r = (a - b) / (a + b), t = (b - c) / (b + c);
      return std::norm((r + t * propagation) / (1. + r * t * propagation));
    };
    return .5 * (power(ni * ci, nc * cc, nt * ct) + power(ci / ni, cc / nc, ct / nt));
  }
  double cc = std::sqrt(cc2);
  double phase = std::cos(4 * M_PI * nc * film * cc / wavelength[band]);
  auto interfere = [phase](double r, double t) {
    double cross = 2 * r * t * phase;
    return (r * r + t * t + cross) / (1 + r * r * t * t + cross);
  };
  return .5 * (interfere(amplitude(ni * ci, nc * cc), amplitude(nc * cc, nt * ct)) +
               interfere(amplitude(nc * ci, ni * cc), amplitude(nt * cc, nc * ct)));
}

std::array<double, 35> weights(const GhostOptics::Input &x) {
  std::array<double, 35> w{};
  w[0] = 1;
  for (int i = 0; i < 4; ++i) {
    w[1 + i] = x[i];
    w[5 + i] = x[i] * x[i];
    w[9 + i] = w[5 + i] * x[i];
  }
  int t = 13;
  for (int i = 0; i < 4; ++i)
    for (int j = i + 1; j < 4; ++j) {
      double pair = x[i] * x[j];
      w[t++] = pair;
      w[t++] = pair * x[i];
      w[t++] = pair * x[j];
    }
  for (int i = 0; i < 4; ++i)
    for (int j = i + 1; j < 4; ++j)
      for (int k = j + 1; k < 4; ++k)
        w[t++] = x[i] * x[j] * x[k];
  return w;
}

template <class Coefficients>
GhostOptics::Output evaluate(const Coefficients &coeff, const std::array<double, 35> &w) {
  GhostOptics::Output result{};
  for (size_t k = 0; k < w.size(); ++k)
    for (size_t j = 0; j < result.size(); ++j)
      result[j] += w[k] * coeff[k][j];
  return result;
}

double sag(double radius, double r2) {
  if (radius == 0)
    return 0;
  return r2 / (radius + std::copysign(std::sqrt(std::max(0., radius * radius - r2)), radius));
}
} // namespace

frontglass::GlassAttachment GhostOptics::ReadAttachment(Rcpp::NumericMatrix glass) {
  if (!glass.hasAttribute("front_glass")) return {};
  Rcpp::NumericVector a = glass.attr("front_glass");
  if (a.size() != 9) Rcpp::stop("Invalid glass adapter.");
  for (double v : a) if (!std::isfinite(float(v))) Rcpp::stop("Invalid glass adapter setting.");
  if (!(a[2] > 0 && a[3] >= 0 && a[4] > 0 && a[5] > 1) ||
      a[6] != std::floor(a[6]) || !(a[6] == 0 || (a[6] >= 2 && a[6] <= 32)) ||
      a[7] < 0 || a[7] >= 90 || (a[0] && std::abs(a[0]) <= a[4]/2) ||
      (a[1] && std::abs(a[1]) <= a[4]/2))
    Rcpp::stop("Invalid glass adapter dimensions or refractive index.");
  return {float(a[0]), float(a[1]), float(a[2]), float(a[3]), float(a[4]/2), float(a[5]),
          int(a[6]), float(std::tan(a[7]*M_PI/180)), float(a[8]*M_PI/180)};
}

GhostOptics::GhostOptics(Rcpp::NumericMatrix glass, int orientation, Rcpp::NumericVector coatings)
    : axis(orientation) {
  if (glass.ncol() != 4 || glass.nrow() < 2 || axis < 0 || axis > 2)
    Rcpp::stop("Invalid ghost lens geometry.");
  attachment = ReadAttachment(glass);
  if (axis && attachment.index) Rcpp::stop("Supply one front attachment.");
  int count = glass.nrow() + (axis ? 4 : attachment.index ? 2 : 0);
  if (coatings.size() != count)
    Rcpp::stop("Expected one coating thickness per surface.");
  double z = 0, medium = 1;
  auto append = [&](double radius, double gap, double after, double diameter, int cylinder) {
    double coating = coatings[surfaces.size()];
    if (!std::isfinite(radius) || !std::isfinite(gap) || gap < 0 || !std::isfinite(after) ||
        after < 0 || !(diameter > 0) || !std::isfinite(diameter) || !std::isfinite(coating) ||
        coating < 0)
      Rcpp::stop("Invalid ghost lens surface.");
    surfaces.push_back({radius, z, diameter, medium, after, coating, cylinder});
    z += gap;
    if (after > 0)
      medium = after;
  };
  if (axis)
    for (int i = 0; i < 4; ++i) {
      double gap = i == 3 ? 3. : ghost::adapter_vertex(i + 1) - ghost::adapter_vertex(i);
      append(ghost::adapter_radius(i), gap, i % 2 ? 1. : 1.5, ghost::adapter_diameter(i), axis);
    }
  if (attachment.index) {
    append(attachment.front, attachment.thickness, attachment.index, 2*attachment.radius, 0);
    append(attachment.back, attachment.gap, 1., 2*attachment.radius, 0);
  }
  for (int i = 0; i < glass.nrow(); ++i)
    append(glass(i, 0), glass(i, 1), glass(i, 2), glass(i, 3), 0);
  for (int j = 1; j < count; ++j)
    if (surfaces[j].after > 0)
      for (int i = 0; i < j; ++i)
        if (surfaces[i].after > 0)
          pairs.push_back({i, j});
  if (pairs.empty())
    Rcpp::stop("Ghosts need two refracting surfaces.");
  pupilRadius = surfaces.front().diameter / 2;
  if (surfaces.front().radius)
    pupilRadius = std::min(pupilRadius, std::abs(surfaces.front().radius));
  // A spherical system is invariant under rotations. Rotating the input pupil
  // point onto +X removes one whole dimension. Cylinders keep both angles
  // and use only the two actual mirror symmetries of the optical assembly.
  bins = axis ? std::array<int, 4>{8, 8, 16, 16} : std::array<int, 4>{16, 1, 32, 16};
  lower = {0, 0, -slopes, axis ? -slopes : 0.};
  upper = {pupilRadius, axis ? pupilRadius : 0., slopes, slopes};
  // Facet ridges are discontinuities. Evaluate this assembly exactly.
  if (attachment.facets) bins = {1,1,1,1};
  cells = bins[0] * bins[1] * bins[2] * bins[3];
}

bool GhostOptics::Trace(Pair pair, const Input &in, Output &out, double iris) const {
  const auto &front = surfaces.front();
  double x = in[0], y = in[1];
  double r2 = (front.cylinder == 2 ? 0 : x * x) + (front.cylinder == 1 ? 0 : y * y);
  if (front.radius && r2 >= front.radius * front.radius)
    return false;
  double firstZ = sag(front.radius, r2);
  if (attachment.facets) {
    double a = frontglass::facet_angle(attachment, x, y);
    firstZ = attachment.slope*(x*std::cos(a)+y*std::sin(a));
  }
  V o(x, y, firstZ), d = unit_vector(V(in[2], in[3], 1));
  out = {0, 0, 0, 0, 0, 0, 1, 1, 1};
  int step = 1, turns = 0;
  for (int i = 0; i < int(surfaces.size()); i += step) {
    const auto &s = surfaces[i];
    V n(0, 0, -1);
    if (i == 0 && attachment.facets) {
      float gx = 0, gy = 0;
      if (turns) {
        frontglass::GlassRay ray{float(o[0]),float(o[1]),float(o[2]),float(d[0]),float(d[1]),float(d[2])};
        double t = frontglass::exit_facet(attachment,ray,gx,gy);
        if (!(t >= -1e-5 && t < 1e30)) return false;
        o += t*d;
      } else {
        double a = frontglass::facet_angle(attachment,x,y);
        gx = attachment.slope*std::cos(a); gy = attachment.slope*std::sin(a);
      }
      n = unit_vector(V(gx,gy,-1));
    } else if (!s.radius) {
      if (d[2] == 0)
        return false;
      double t = (s.z - o[2]) / d[2];
      if (t < -1e-7)
        return false;
      o += t * d;
    } else {
      V offset = o - V(0, 0, s.z + s.radius), velocity = d;
      if (s.cylinder)
        offset[2 - s.cylinder] = velocity[2 - s.cylinder] = 0;
      if (i != 0 || turns != 0) {
        double a = dot(velocity, velocity), b = dot(offset, velocity);
        double c = dot(offset, offset) - s.radius * s.radius, disc = b * b - a * c;
        if (disc < 0 || !(a > 0))
          return false;
        double root = std::copysign(std::sqrt(disc), d[2] * s.radius);
        double t = b * root < 0 && root != b ? c / (root - b) : (-b - root) / a;
        if (t < -1e-7 || !std::isfinite(t))
          return false;
        o += t * d;
        offset += t * velocity;
      }
      n = offset / std::abs(s.radius);
    }
    double radius = std::hypot(o[0], o[1]);
    if (!s.after) {
      if (iris >= 0 && radius > iris)
        return false;
      if (irisShape != 0 && iris > 0 && !pupil::pupil_mask(o[0]/iris, o[1]/iris, irisShape))
        return false;
      out[5] = std::max(out[5], radius);
      continue;
    }
    if (iris >= 0 && radius > s.diameter / 2)
      return false;
    out[4] = std::max(out[4], 2 * radius / s.diameter);
    double ci = -dot(d, n);
    if (ci < 0) {
      n = -n;
      ci = -ci;
    }
    ci = std::min(1., ci);
    double ni = step > 0 ? s.before : s.after, nt = step > 0 ? s.after : s.before, eta = ni / nt;
    double ct2 = 1 - eta * eta * (1 - ci * ci);
    bool bounce = (turns == 0 && i == pair.rear) || (turns == 1 && i == pair.front);
    if (ct2 <= 0 && !bounce)
      return false;
    double ct = std::sqrt(std::max(0., ct2));
    double reflect = ct2 <= 0 ? 1. : fresnel(ni, nt, ci, ct, s.coating, 0);
    for (int band = 0; band < 3; ++band) {
      if (band && s.coating && ct2 > 0)
        reflect = fresnel(ni, nt, ci, ct, s.coating, band);
      out[6 + band] *= bounce ? reflect : 1 - reflect;
    }
    if (bounce) {
      d += 2 * ci * n;
      step = -step;
      ++turns;
    } else
      d = eta * d + (eta * ci - ct) * n;
  }
  if (!(d[2] > 1e-7) || turns != 2)
    return false;
  out[2] = d[0] / d[2];
  out[3] = d[1] / d[2];
  out[0] = o[0] + (surfaces.back().z - o[2]) * out[2];
  out[1] = o[1] + (surfaces.back().z - o[2]) * out[3];
  for (double v : out)
    if (!std::isfinite(v))
      return false;
  return true;
}

// Sparse total-degree-three transfer (35 terms versus 256 tensor terms).
// Fit from axis and mixed geometric probes, then check the corners and held-out
// interior locations for transport, clipping and throughput errors.
bool GhostOptics::FitOne(Pair pair, int cell, FitCell &fit) const {
  Input center{}, half{};
  for (int k = 0; k < 4; ++k) {
    half[k] = (upper[k] - lower[k]) / (2 * bins[k]);
    center[k] = lower[k] + (2 * (cell % bins[k]) + 1) * half[k];
    cell /= bins[k];
  }
  auto sample = [&](const Input &local, Output &out) {
    Input in = center;
    for (int k = 0; k < 4; ++k)
      in[k] += local[k] * half[k];
    return Trace(pair, in, out);
  };
  auto &c = fit.c;
  if (!sample({}, c[0]))
    return false;
  for (int k = 0; k < 4; ++k) {
    if (half[k] == 0)
      continue;
    Input p{};
    Output plus, minus, innerPlus, innerMinus;
    p[k] = 1;
    if (!sample(p, plus))
      return false;
    p[k] = -1;
    if (!sample(p, minus))
      return false;
    p[k] = .5;
    if (!sample(p, innerPlus))
      return false;
    p[k] = -.5;
    if (!sample(p, innerMinus))
      return false;
    for (int j = 0; j < 9; ++j) {
      double odd = (plus[j] - minus[j]) * .5;
      c[9 + k][j] = (odd - innerPlus[j] + innerMinus[j]) * (4. / 3);
      c[1 + k][j] = odd - c[9 + k][j];
      c[5 + k][j] = (plus[j] + minus[j]) * .5 - c[0][j];
    }
  }
  int term = 13;
  for (int k = 0; k < 4; ++k)
    for (int m = k + 1; m < 4; ++m, term += 3) {
      if (half[k] == 0 || half[m] == 0)
        continue;
      for (int a : {-1, 1})
        for (int b : {-1, 1}) {
          Input p{};
          Output v;
          p[k] = a;
          p[m] = b;
          if (!sample(p, v))
            return false;
          for (int j = 0; j < 9; ++j) {
            c[term][j] += a * b * v[j] * .25;
            c[term + 1][j] += b * v[j] * .25;
            c[term + 2][j] += a * v[j] * .25;
          }
        }
      for (int j = 0; j < 9; ++j) {
        c[term + 1][j] -= c[1 + m][j] + c[9 + m][j];
        c[term + 2][j] -= c[1 + k][j] + c[9 + k][j];
      }
    }
  for (int k = 0; k < 4; ++k)
    for (int m = k + 1; m < 4; ++m)
      for (int n = m + 1; n < 4; ++n, ++term) {
        if (half[k] == 0 || half[m] == 0 || half[n] == 0)
          continue;
        for (int a : {-1, 1})
          for (int b : {-1, 1})
            for (int d : {-1, 1}) {
              Input p{};
              Output v;
              p[k] = a;
              p[m] = b;
              p[n] = d;
              if (!sample(p, v))
                return false;
              for (int j = 0; j < 9; ++j)
                c[term][j] += a * b * d * v[j] * .125;
            }
      }
  for (int i = 0; i < 32; ++i) {
    Input p{};
    for (int k = 0; k < 4; ++k)
      p[k] = ((i >> k) & 1 ? 1 : -1) * (i < 16 ? 1. : (.25 + .12 * k));
    Output exact;
    if (!sample(p, exact))
      return false;
    Output v = evaluate(c, weights(p));
    if (std::hypot(v[0] - exact[0], v[1] - exact[1]) > .04 ||
        std::hypot(v[2] - exact[2], v[3] - exact[3]) > .0005)
      return false;
    for (int k = 6; k < 9; ++k)
      if (std::abs(v[k] - exact[k]) > .04 * exact[k] + 1e-8)
        return false;
    fit.glassError = std::max(fit.glassError, std::abs(v[4] - exact[4]));
    fit.irisError = std::max(fit.irisError, std::abs(v[5] - exact[5]));
  }
  return true;
}

Rcpp::List GhostOptics::Fit() {
  directory.assign(cells * pairs.size(), -1);
  for (size_t p = 0; p < pairs.size(); ++p) {
    Rcpp::checkUserInterrupt();
    if (attachment.facets) continue;
    for (int cell = 0; cell < cells; ++cell) {
      FitCell fit;
      if (!FitOne(pairs[p], cell, fit))
        continue;
      directory[cell * pairs.size() + p] = int(fits.size());
      fits.push_back(fit);
    }
  }
  Rcpp::NumericMatrix data(terms * 9 + 2, fits.size());
  for (size_t i = 0; i < fits.size(); ++i) {
    auto dest = data.begin() + i * data.nrow();
    for (auto &term : fits[i].c)
      dest = std::copy(term.begin(), term.end(), dest);
    dest[0] = fits[i].glassError;
    dest[1] = fits[i].irisError;
  }
  return Rcpp::List::create(Rcpp::_["directory"] = directory, Rcpp::_["coefficients"] = data);
}

std::shared_ptr<const GhostOptics> GhostOptics::Read(Rcpp::NumericMatrix glass, Rcpp::List spec,
                                                     float irisShape) {
  if (Rcpp::as<int>(spec["version"]) != 1)
    Rcpp::stop("Unknown ghost map version.");
  if (!glass.hasAttribute("front_glass") && spec.containsElementNamed("front_glass")) {
    glass = Rcpp::clone(glass);
    glass.attr("front_glass") = spec["front_glass"];
  }
  auto model =
      std::make_shared<GhostOptics>(glass, Rcpp::as<int>(spec["axis"]), spec["coating_nm"]);
  model->irisShape = irisShape;
  // Ghost fits store only the largest radius across all iris crossings.
  // A disc of radius 1/3 lies inside every nonpolygonal mask (including
  // the sieve's central hole). Outside that core, trace each crossing.
  if (irisShape != 0)
    model->clearFraction = irisShape >= 3 ? std::cos(M_PI / irisShape) : 1.0 / 3;
  model->samples = Rcpp::as<int>(spec["samples"]);
  model->strength = Rcpp::as<double>(spec["strength"]);
  if (model->samples < 1 || !std::isfinite(model->strength) || model->strength < 0)
    Rcpp::stop("Invalid ghost sampling settings.");
  if (!Rf_isNull(spec["map"])) {
    Rcpp::List map = spec["map"];
    Rcpp::IntegerVector index = map["directory"];
    Rcpp::NumericMatrix data = map["coefficients"];
    if (size_t(index.size()) != model->cells * model->pairs.size() ||
        data.nrow() != 9 * terms + 2 || data.ncol() > index.size())
      Rcpp::stop("Invalid ghost map dimensions.");
    model->directory.assign(index.begin(), index.end());
    for (int n : index)
      if (n < -1 || n >= data.ncol())
        Rcpp::stop("Invalid ghost cell index.");
    model->fits.resize(data.ncol());
    auto src = data.begin();
    for (auto &fit : model->fits) {
      for (auto &term : fit.c)
        for (auto &v : term)
          v = *src++;
      fit.glassError = *src++;
      fit.irisError = *src++;
    }
    for (double v : data)
      if (!std::isfinite(v))
        Rcpp::stop("Nonfinite ghost coefficients.");
  }
  return model;
}

GhostOptics::PreparedRay GhostOptics::Prepare(const Input &in) const {
  PreparedRay result;
  if (fits.empty())
    return result;
  Input canonical = in, local{};
  if (axis) {
    result.flipX = std::copysign(1., in[0]);
    result.flipY = std::copysign(1., in[1]);
    canonical = {in[0] * result.flipX, in[1] * result.flipY, in[2] * result.flipX,
                 in[3] * result.flipY};
  } else {
    double r = std::hypot(in[0], in[1]);
    if (r > 0) {
      result.cosine = in[0] / r;
      result.sine = in[1] / r;
    }
    double perpendicular = -result.sine * in[2] + result.cosine * in[3];
    result.flipY = std::copysign(1., perpendicular);
    canonical = {r, 0., result.cosine * in[2] + result.sine * in[3], std::abs(perpendicular)};
  }
  int cell = 0, stride = 1;
  for (int k = 0; k < 4; ++k) {
    if (bins[k] == 1)
      continue;
    double u = (canonical[k] - lower[k]) * bins[k] / (upper[k] - lower[k]);
    if (!(u >= 0 && u < bins[k]))
      return result;
    int bin = int(u);
    local[k] = 2 * (u - bin) - 1;
    cell += stride * bin;
    stride *= bins[k];
  }
  result.cell = cell;
  result.basis = weights(local);
  return result;
}

bool GhostOptics::Transfer(size_t p, const Input &in, double iris, Output &out,
                           bool &fitted) const {
  return Transfer(p, in, Prepare(in), iris, out, fitted);
}

bool GhostOptics::Transfer(size_t p, const Input &in, const PreparedRay &prepared, double iris,
                           Output &out, bool &fitted) const {
  fitted = false;
  if (prepared.cell >= 0) {
    int index = directory[prepared.cell * pairs.size() + p];
    if (index >= 0) {
      const auto &fit = fits[index];
      out = evaluate(fit.c, prepared.basis);
      double margin = 2 * fit.irisError + .002;
      if (std::abs(out[4] - 1) > 2 * fit.glassError + .002 &&
          (out[5] > iris + margin || out[5] < iris * clearFraction - margin)) {
        fitted = true;
        for (int j : {0, 2}) {
          double rx = out[j] * prepared.flipX, ry = out[j + 1] * prepared.flipY;
          out[j] = prepared.cosine * rx - prepared.sine * ry;
          out[j + 1] = prepared.sine * rx + prepared.cosine * ry;
        }
      }
    }
  }
  if (!fitted && !Trace(pairs[p], in, out, iris))
    return false;
  return out[4] <= 1 && out[5] <= iris;
}
