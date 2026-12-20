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
  auto mounts = ReadLensStack(glass);
  stacked = !mounts.empty();
  if (axis || attachment.index) mounts.push_back({{},attachment,axis,ReadSqueeze(glass)});
  int count = glass.nrow();
  for (const auto &mount : mounts) count += mount.axis ? 4 : mount.glass.index ? 2 : 0;
  if (coatings.size() != count)
    Rcpp::stop("Expected one coating thickness per surface.");
  double z = 0, medium = 1;
  int coatingIndex = 0;
  auto append = [&](double radius, double gap, double after, double diameter, int cylinder) {
    double coating = coatings[coatingIndex++];
    if (!std::isfinite(radius) || !std::isfinite(gap) || gap < 0 || !std::isfinite(after) ||
        after < 0 || !(diameter > 0) || !std::isfinite(diameter) || !std::isfinite(coating) ||
        coating < 0)
      Rcpp::stop("Invalid ghost lens surface.");
    surfaces.push_back({radius, z, diameter, medium, after, coating, cylinder});
    z += gap;
    if (after > 0)
      medium = after;
  };
  // Mount order is objective outward. Incident light traverses that
  // sequence in reverse. Ideal planes transmit on every crossing and
  // consume neither a coating slot nor a reflection pair.
  for (auto it=mounts.rbegin(); it!=mounts.rend(); ++it) {
    if (it->axis) {
      float factor = it->squeeze;
      converterGaps.push_back(surfaces.size() + 2);
      for (int i=0; i<4; ++i) {
        double gap = i==3 ? 3. : ghost::adapter_vertex(i+1,factor)-ghost::adapter_vertex(i,factor);
        append(ghost::adapter_radius(i,factor),gap,i%2 ? 1. : 1.5,ghost::adapter_diameter(i),it->axis);
      }
    } else if (it->glass.index) {
      const auto &g = it->glass;
      append(g.front,g.thickness,g.index,2*g.radius,0);
      surfaces.back().facet = g;
      append(g.back,g.gap,1.,2*g.radius,0);
    } else {
      surfaces.push_back({0,z,glass(0,3),medium,0,0,0,it->ideal.model});
      surfaces.back().fixedDistance = it->ideal.distance;
      z += 1000*it->ideal.rimOffset;
    }
  }
  if (!surfaces.empty()) attachment = surfaces.front().facet;
  for (int i = 0; i < glass.nrow(); ++i)
    append(glass(i, 0), glass(i, 1), glass(i, 2), glass(i, 3), 0);
  double distance = 0;
  for (auto &surface : surfaces) {
    double gap = surface.fixedDistance;
    surface.fixedDistance = distance;
    distance += gap;
  }
  for (int j = 1; j < int(surfaces.size()); ++j)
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
  if (stacked || attachment.facets) bins = {1,1,1,1};
  cells = bins[0] * bins[1] * bins[2] * bins[3];
}

void GhostOptics::SetConverterTravel(const std::vector<float> &travel) {
  // Start each exposure from the immutable prescription. Light encounters
  // the mounts in reverse camera order. The origin stays at the front face.
  if (travel.size() != converterGaps.size())
    throw std::runtime_error("Anamorphic mounts and ghost prescription disagree.");
  for (size_t i = 0; i < converterGaps.size(); ++i) {
    double shift = travel[travel.size() - 1 - i];
    for (size_t j = converterGaps[i]; j < surfaces.size(); ++j) surfaces[j].z += shift;
  }
}

bool LensTrace::Trace(Pair pair, const Input &in, Output &out, double iris, double mm,
                        const SensorBounce *sensor, Segment segment) const {
  V o, d;
  const bool primary = segment == Segment::clearPupil || segment == Segment::focus;
  // The flat entrance face of the stationary cylinder is the handoff plane.
  // A path reflecting in the moving element always uses a complete trace.
  int start = segment == Segment::fixedGlass ? 2 : 0;
  int end = segment == Segment::movingCylinder ? 2 : int(surfaces.size());
  int step = 1, turns = 0;
  if (sensor) {
    // Light has already traversed the objective and reflected at the film.
    o = sensor->point;
    d = sensor->direction;
    out = sensor->throughput;
    step = -1;
    turns = 1;
    start = int(surfaces.size()) - 1;
  } else {
    const auto &front = surfaces[start];
    double x = in[0], y = in[1];
    double r2 = (front.cylinder == 2 ? 0 : x * x) + (front.cylinder == 1 ? 0 : y * y);
    if (front.radius && r2 >= front.radius * front.radius)
      return false;
    double firstZ = sag(front.radius, r2);
    const auto &attachment = front.facet;
    if (attachment.facets) {
      double a = frontglass::facet_angle(attachment, x, y);
      firstZ = attachment.slope*(x*std::cos(a)+y*std::sin(a));
    }
    o = V(x, y, front.Vertex(mm) + firstZ);
    d = unit_vector(V(in[2], in[3], 1));
    out = {0, 0, 0, 0, 0, 0, 1, 1, 1};
  }
  for (int i = start; i >= 0 && i < end; i += step) {
    const auto &s = surfaces[i];
    const double vertex = s.Vertex(mm);
    V n(0, 0, -1);
    if (s.facet.facets) {
      float gx = 0, gy = 0;
      if (step < 0) {
        frontglass::GlassRay ray{float(o[0]),float(o[1]),float(o[2]-vertex),float(d[0]),float(d[1]),float(d[2])};
        double t = frontglass::exit_facet(s.facet,ray,gx,gy);
        if (!(t >= -1e-5 && t < 1e30)) return false;
        o += t*d;
      } else {
        // Enter the intersection of the facet half-spaces.
        double t = 0;
        for (int face=0;face<s.facet.facets;++face) {
          double a=s.facet.angle+2*M_PI*face/s.facet.facets;
          double sx=s.facet.slope*std::cos(a), sy=s.facet.slope*std::sin(a);
          double rate=d[2]-sx*d[0]-sy*d[1];
          if (rate>0) t=std::max(t,(vertex+sx*o[0]+sy*o[1]-o[2])/rate);
        }
        o += t*d;
        double a=frontglass::facet_angle(s.facet,o[0],o[1]);
        gx=s.facet.slope*std::cos(a); gy=s.facet.slope*std::sin(a);
        if (std::abs(o[2]-vertex-gx*o[0]-gy*o[1]) > 1e-4) return false;
      }
      n = unit_vector(V(gx,gy,-1));
    } else if (!s.radius) {
      if (d[2] == 0)
        return false;
      double t = (vertex - o[2]) / d[2];
      if (t < -1e-7)
        return false;
      o += t * d;
    } else {
      V offset = o - V(0, 0, vertex + s.radius), velocity = d;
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
    if (s.plate.kind) {
      auto optic = s.plate;
      if (step > 0 && optic.kind == front::front_afocal) optic.magnification = 1/optic.magnification;
      auto hit = front::transfer_front_ray(optic,o[0]*mm,o[1]*mm,d[0],d[1],std::abs(d[2]));
      o[0] = hit.x/mm; o[1] = hit.y/mm;
      d = unit_vector(V(hit.dx,hit.dy,d[2]));
      continue;
    }
    if (!s.after) {
      const double stop = primary ? s.diameter / 2 : iris;
      if (stop >= 0 && radius > stop)
        return false;
      if (stop >= 0 && segment != Segment::clearPupil && opening.Active()) {
        double t = pupil::glass_iris(opening.model,opening.pixels.data(),o[0]*.001,o[1]*.001,
                                     .001*std::min(stop,s.diameter/2),-d[0]/d[2],-d[1]/d[2]);
        if (!(t > 0)) return false;
        for (int band=6;band<=8;++band) out[band] *= t;
      }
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
    // Direct camera rays use the iris transmission without coating losses.
    if (primary) {
      d = eta * d + (eta * ci - ct) * n;
      continue;
    }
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
  // An empty pair is the shared direct segment of all sensor paths.
  if (!(d[2] > 1e-7) || turns != (pair.front < 0 ? 0 : 2))
    return false;
  out[2] = d[0] / d[2];
  out[3] = d[1] / d[2];
  double plane = segment == Segment::movingCylinder ? surfaces[2].Vertex(mm) : surfaces.back().Vertex(mm);
  out[0] = o[0] + (plane - o[2]) * out[2];
  out[1] = o[1] + (plane - o[2]) * out[3];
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
    return Geometry().Trace(pair, in, out, -1, .001, nullptr, axis ? Segment::fixedGlass : Segment::complete);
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
  std::vector<int> directory(cells * pairs.size(), -1);
  std::vector<FitCell> fits;
  for (size_t p = 0; p < pairs.size(); ++p) {
    Rcpp::checkUserInterrupt();
    if (stacked || attachment.facets || (axis && pairs[p].front < 2)) continue;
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
  auto map = Rcpp::List::create(Rcpp::_["directory"] = directory, Rcpp::_["coefficients"] = data);
  if (axis) map["first_surface"] = 2;
  return map;
}

std::shared_ptr<const GhostOptics> GhostOptics::Read(Rcpp::NumericMatrix glass, Rcpp::List spec,
                                                     const LensIris &iris) {
  if (Rcpp::as<int>(spec["version"]) != 1)
    Rcpp::stop("Unknown ghost map version.");
  if (!glass.hasAttribute("front_glass") && spec.containsElementNamed("front_glass")) {
    glass = Rcpp::clone(glass);
    glass.attr("front_glass") = spec["front_glass"];
  }
  for (auto key : {"adapter_stack","adapter_squeeze"}) {
    const char *field = std::string(key)=="adapter_stack" ? "stack" : key;
    if (!glass.hasAttribute(key) && spec.containsElementNamed(field)) {
      glass=Rcpp::clone(glass);
      glass.attr(key) = spec[field];
    }
  }
  auto model =
      std::make_shared<GhostOptics>(glass, Rcpp::as<int>(spec["axis"]), spec["coating_nm"]);
  model->opening = iris;
  auto irisShape = iris.model.shape;
  // Ghost fits store only the largest radius across all iris crossings.
  // A disc of radius 1/3 lies inside every nonpolygonal mask (including
  // the sieve's central hole). Outside that core, trace each crossing.
  if (irisShape != 0)
    model->clearFraction = irisShape >= 3 ? std::cos(M_PI / irisShape) : 1.0 / 3;
  if (spec.containsElementNamed("sensor_reflectance")) {
    auto values = Rcpp::as<Rcpp::NumericVector>(spec["sensor_reflectance"]);
    if (values.size() != 1 && values.size() != 3)
      Rcpp::stop("Expected one sensor reflectance or three RGB values.");
    for (int band = 0; band < 3; ++band) {
      double r = values[values.size() == 1 ? 0 : band];
      if (!(r >= 0 && r <= 1)) Rcpp::stop("Invalid sensor reflectance.");
      model->sensorReflectance[band] = r;
    }
    if (std::any_of(values.begin(), values.end(), [](double r) { return r > 0; })) {
      for (size_t i = 0; i < model->surfaces.size(); ++i)
        if (model->surfaces[i].after > 0) model->sensorTargets.push_back(int(i));
    }
  }
  model->samples = Rcpp::as<int>(spec["samples"]);
  model->strength = Rcpp::as<double>(spec["strength"]);
  if (spec.containsElementNamed("reconstruction")) {
    auto mode = Rcpp::as<std::string>(spec["reconstruction"]);
    if (mode == "bilinear") model->reconstruction = Reconstruction::bilinear;
    else if (mode == "wavelet") model->reconstruction = Reconstruction::wavelet;
    else if (mode != "adaptive") Rcpp::stop("Invalid ghost reconstruction.");
  }
  if (model->samples < 1 || !std::isfinite(model->strength) || model->strength < 0)
    Rcpp::stop("Invalid ghost sampling settings.");
  // A maximum radius cannot recover attenuation or the individual
  // crossing coordinates needed by obstruction, masks or a second stop.
  if (iris.model.width || iris.model.apodization || iris.model.obstruction || iris.model.vignette)
    return model;
  if (!Rf_isNull(spec["map"])) {
    Rcpp::List map = spec["map"];
    // Older maps included the moving element at its infinity spacing. Keep
    // those saved lenses usable by tracing their paths at the current gap.
    if (model->axis && (!map.containsElementNamed("first_surface") ||
                        Rcpp::as<int>(map["first_surface"]) != 2)) return model;
    Rcpp::IntegerVector index = map["directory"];
    Rcpp::NumericMatrix data = map["coefficients"];
    if (size_t(index.size()) != model->cells * model->pairs.size() ||
        data.nrow() != 9 * terms + 2 || data.ncol() > index.size())
      Rcpp::stop("Invalid ghost map dimensions.");
    auto table = std::make_shared<Calibration>();
    table->directory.assign(index.begin(), index.end());
    for (int n : index)
      if (n < -1 || n >= data.ncol())
        Rcpp::stop("Invalid ghost cell index.");
    table->fits.resize(data.ncol());
    auto src = data.begin();
    for (auto &fit : table->fits) {
      for (auto &term : fit.c)
        for (auto &v : term)
          v = *src++;
      fit.glassError = *src++;
      fit.irisError = *src++;
    }
    for (double v : data)
      if (!std::isfinite(v))
        Rcpp::stop("Nonfinite ghost coefficients.");
    model->calibration = table;
  }
  return model;
}

// Both visits to the sensor use the same translated, tilted plane as the
// primary camera. The transfer ends at the rear vertex, with z toward film.
bool LensTrace::Project(const Output &ray, const Sensor &sensor, double &x, double &y,
                          double &t) const {
  const auto &b = opening.film;
  double denom = b.nz - b.nx * ray[2] - b.ny * ray[3];
  if (!(denom > 0)) return false;
  t = ((ray[0] + b.shiftX)*b.nx + (ray[1] + b.shiftY)*b.ny + sensor.rear*b.nz) / denom;
  if (!(t >= 0)) return false;
  double px = ray[0] + b.shiftX + t*ray[2], py = ray[1] + b.shiftY + t*ray[3];
  double pz = sensor.rear - t;
  x = px*b.ux + pz*b.uz;
  y = px*b.vx + py*b.vy + pz*b.vz;
  return true;
}

bool GhostOptics::ReflectSensor(const Input &in, double iris, double mm, const Sensor &sensor,
                                SensorBounce &bounce) const {
  auto &ray = bounce.throughput;
  if (!Geometry().Trace({-1, -1}, in, ray, iris, mm)) return false;
  double x, y, t;
  if (!Geometry().Project(ray, sensor, x, y, t) ||
      std::abs(x) > sensor.width / 2 || std::abs(y) > sensor.height / 2)
    return false;
  const auto &b = opening.film;
  // The optical tracer's z axis is reversed relative to camera coordinates.
  V normal = unit_vector(V(b.nx, b.ny, -b.nz));
  V incident = unit_vector(V(ray[2], ray[3], 1));
  bounce.direction = incident - 2 * dot(incident, normal) * normal;
  bounce.point = V(ray[0] + t*ray[2], ray[1] + t*ray[3], surfaces.back().Vertex(mm) + t);
  for (int band = 0; band < 3; ++band)
    ray[6 + band] *= sensorReflectance[band];
  return bounce.direction[2] < -1e-7;
}

GhostOptics::PreparedRay GhostOptics::Prepare(const Input &in, double iris, double mm,
                                              const Sensor *sensor) const {
  PreparedRay result;
  if (!sensorTargets.empty() && sensor)
    result.bounce.valid = ReflectSensor(in, iris, mm, *sensor, result.bounce);
  if (calibration->fits.empty())
    return result;
  Input canonical = in, local{};
  if (axis) {
    // Trace the moving cylinder once per incident sample, carrying position,
    // direction, clipping and coating losses into every stationary pair.
    Output entry;
    if (!Geometry().Trace({-1,-1}, in, entry, iris, mm, nullptr, Segment::movingCylinder)) return result;
    result.entranceRadius = entry[4];
    std::copy_n(entry.begin() + 6, 3, result.entrancePower.begin());
    result.flipX = std::copysign(1., entry[0]);
    result.flipY = std::copysign(1., entry[1]);
    canonical = {entry[0] * result.flipX, entry[1] * result.flipY, entry[2] * result.flipX,
                 entry[3] * result.flipY};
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
                           bool &fitted, const Sensor *sensor) const {
  return Transfer(p, in, Prepare(in, iris, .001, sensor), iris, out, fitted);
}

bool GhostOptics::Transfer(size_t p, const Input &in, const PreparedRay &prepared, double iris,
                           Output &out, bool &fitted, double mm) const {
  fitted = false;
  if (p >= pairs.size()) {
    if (!prepared.bounce.valid) return false;
    int target = sensorTargets[p - pairs.size()];
    return Geometry().Trace({target, -1}, in, out, iris, mm, &prepared.bounce) &&
           out[4] <= 1 && out[5] <= iris;
  }
  if (prepared.cell >= 0) {
    int index = calibration->directory[prepared.cell * pairs.size() + p];
    if (index >= 0) {
      const auto &fit = calibration->fits[index];
      out = evaluate(fit.c, prepared.basis);
      double margin = 2 * fit.irisError + .002;
      if (std::abs(out[4] - 1) > 2 * fit.glassError + .002 &&
          (out[5] > iris + margin || out[5] < iris * clearFraction - margin)) {
        fitted = true;
        out[4] = std::max(out[4], prepared.entranceRadius);
        for (int band = 0; band < 3; ++band) out[6 + band] *= prepared.entrancePower[band];
        for (int j : {0, 2}) {
          double rx = out[j] * prepared.flipX, ry = out[j + 1] * prepared.flipY;
          out[j] = prepared.cosine * rx - prepared.sine * ry;
          out[j + 1] = prepared.sine * rx + prepared.cosine * ry;
        }
      }
    }
  }
  if (!fitted && !Geometry().Trace(pairs[p], in, out, iris, mm))
    return false;
  return out[4] <= 1 && out[5] <= iris;
}
