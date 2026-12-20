#include "intel_functional.h"
#include "ghost_optics.h"
#include "ghost_metal.h"
#include "ghost_wavelet.h"
#include <RcppThread.h>
#include <algorithm>
#include <cstdint>
#include <numeric>
#include <string>
#include <type_traits>
#include "camera.h"
#include "polynomial_lens.h"
#include "bvh.h"
#include "../hitables/instance.h"
#include "../hitables/infinite_area_light.h"
#include "../math/RayMatrix.h"
#include "../hitables/mesh3d.h"
#include "../hitables/plymesh.h"
#include "../hitables/trimesh.h"
#include "../hitables/raymesh.h"
#include "../lights/infinite.h"
#include "../lights/point.h"
#include "../materials/openpbr.h"
#include "../math/onbh.h"
#include "../volumes/boundary.h"

namespace {
struct Emitter {
  hitable *object;
  Transform toWorld, toLocal;
  point3f center;
  double radius;
};

bool emissive(const material *m) {
  if (auto pbr = dynamic_cast<const OpenPBRMaterial *>(m))
    return pbr->EmissionEstimate() > 0;
  return dynamic_cast<const diffuse_light *>(m) || dynamic_cast<const spot_light *>(m);
}

// Sampling bounds are only proposals. Actual geometry, material emission and
// occlusion are evaluated per sample, including within nested instances.
void findEmitters(hitable &node, const Transform &pose, Float time, std::vector<Emitter> &out) {
  if (auto bvh = dynamic_cast<BVHAggregate *>(&node)) {
    for (auto &item : bvh->Primitives())
      findEmitters(*item, pose, time, out);
    return;
  }
  if (auto placement = dynamic_cast<instance *>(&node)) {
    findEmitters(*placement->original_scene, pose * *placement->ObjectToWorld, time, out);
    return;
  }
  if (auto animated = dynamic_cast<AnimatedHitable *>(&node)) {
    Transform at;
    animated->PrimitiveToWorld.Interpolate(time, &at);
    findEmitters(*animated->primitive, pose * at, time, out);
    return;
  }
  if (!emissive(node.mat_ptr.get())) {
    const TriangleMesh *mesh = nullptr;
    if (auto m = dynamic_cast<mesh3d *>(&node))
      mesh = m->mesh.get();
    else if (auto m = dynamic_cast<raymesh *>(&node))
      mesh = m->mesh.get();
    else if (auto m = dynamic_cast<trimesh *>(&node))
      mesh = m->mesh.get();
    else if (auto m = dynamic_cast<plymesh *>(&node))
      mesh = m->mesh.get();
    if (!mesh || std::none_of(mesh->mesh_materials.begin(), mesh->mesh_materials.end(),
                              [](auto &m) { return emissive(m.get()); }))
      return;
  }
  aabb bounds;
  if (node.bounding_box(time, time, bounds)) {
    auto b = pose(bounds);
    out.push_back({&node, pose, Inverse(pose), b.Centroid(), .5 * b.Diag().length()});
  }
}

bool unblocked(hitable &world, const Ray &ray, Float end, random_gen &rng) {
  Float from = 0;
  hit_record rec;
  while (world.hit(ray, from, end, rec, rng)) {
    if (!rec.alpha_miss && !(rec.medium_boundary && !rec.medium_boundary->keep_surface))
      return false;
    if (!(rec.t >= from))
      return false;
    from = std::nextafter(rec.t, Float(INFINITY));
  }
  return true;
}

point3f sampleEmitter(const Emitter &lamp, const point3f &origin, Float time, random_gen &rng,
                      hitable &world, vec3f &wi) {
  vec3f to = lamp.center - origin;
  double distance = to.length();
  if (!(lamp.radius > 0 && distance > 0))
    return point3f(0);
  double ratio = lamp.radius / distance;
  double cap = ratio >= 1 ? 2 : ratio * ratio / (1 + std::sqrt(1 - ratio * ratio));
  double h = cap * rng.unif_rand(), phi = 2 * M_PI * rng.unif_rand();
  double radial = std::sqrt(h * (2 - h));
  onb basis;
  basis.build_from_w(to);
  wi = basis.local(radial * std::cos(phi), radial * std::sin(phi), 1 - h);
  Ray ray(origin, wi, time);
  hit_record rec;
  if (!lamp.object->hit(lamp.toLocal(ray), 0, INFINITY, rec, rng) || rec.alpha_miss)
    return point3f(0);
  rec = lamp.toWorld(rec);
  // Offset the endpoint toward the pupil so the emitter does not shadow itself.
  Float end =
      rec.t - std::max(Float(1e-6), Float(8) * std::numeric_limits<Float>::epsilon() * rec.t);
  if (!unblocked(world, ray, end, rng))
    return point3f(0);
  bool invisible = false;
  auto emitted = rec.mat_ptr->emitted(ray, rec, rec.u, rec.v, rec.p, invisible);
  return invisible ? point3f(0) : emitted * Float(2 * M_PI * cap);
}
// Propagate from a flat attachment plane to the vertex branch of the
// objective's first surface. Coordinates and the sag radius here are in mm.
bool enterObjective(double z, double radius, double pupil, GhostOptics::Input &ray) {
  auto [x,y,dx,dy] = ray;
  double t = -z;
  if (radius != 0) {
    double a = 1 + dx*dx + dy*dy, b = x*dx + y*dy + z-radius;
    double c = x*x + y*y + z*(z-2*radius);
    double disc = b*b - a*c;
    if (disc < 0) return false;
    double root = std::copysign(std::sqrt(disc), radius);
    t = b*root < 0 && root != b ? c/(root-b) : (-b-root)/a;
  }
  if (!(t >= -1e-5) || !std::isfinite(t)) return false;
  ray[0] = x+t*dx; ray[1] = y+t*dy;
  return ray[0]*ray[0]+ray[1]*ray[1] <= pupil*pupil;
}

// Two implicit diffusion steps in each dimension give a smooth, positive
// kernel of variance 4*lambda per axis. At a film edge there is only one
// neighbour, so the operation preserves both constant fields and total flux.
// Factor the tridiagonal system once per axis and reuse it for all RGB lines.
void diffuseAxis(double *pixels, int nx, int ny, bool horizontal, double lambda,
                 RcppThread::ThreadPool &pool) {
  const int length = horizontal ? nx : ny;
  if (length <= 1) return;
  const int lines = horizontal ? ny : nx;
  const size_t stride = horizontal ? ny : 1;
  std::vector<double> inverse(length);
  inverse[0] = 1 / (1 + lambda);
  for (int i = 1; i < length; ++i) {
    double diagonal = 1 + (i == length - 1 ? lambda : 2 * lambda);
    inverse[i] = 1 / (diagonal - lambda * lambda * inverse[i - 1]);
  }
  auto solve = [&](int line) {
    double *p = pixels + size_t(line / lines) * nx * ny
                       + size_t(line % lines) * (horizontal ? 1 : ny);
    for (int step = 0; step < 2; ++step) {
      p[0] *= inverse[0];
      for (int i = 1; i < length; ++i)
        p[i*stride] = (p[i*stride] + lambda * p[(i-1)*stride]) * inverse[i];
      for (int i = length - 2; i >= 0; --i)
        p[i*stride] += lambda * inverse[i] * p[(i+1)*stride];
    }
  };
  if (pool.getNumThreads() > 1) {
    pool.parallelFor(0, 3 * lines, solve);
    pool.join();
  } else {
    for (int line = 0; line < 3 * lines; ++line) solve(line);
  }
}

void reconstruct(double *pixels, int nx, int ny, int64_t incident, RcppThread::ThreadPool &pool) {
  // Measure bandwidth in film units so doubling resolution doubles its
  // pixel width. Halve sigma for every 16x increase in incident rays. This
  // lets more rays contribute per footprint even as the footprint shrinks.
  constexpr double filmFraction = 1. / 12.;
  const double variance = double(nx) * ny * filmFraction * filmFraction / std::sqrt(1. + incident);
  const double lambda = variance / 4;
  diffuseAxis(pixels, nx, ny, false, lambda, pool);
  diffuseAxis(pixels, nx, ny, true, lambda, pool);
}
} // namespace

// Keep source RNGs, scene queries and R objects on the calling thread. A block
// owns a contiguous interval of incident rays, including all pairs for each ray.
// Commit the sparse hits in that order, independent of worker scheduling.
class GhostOptics::Transport {
  struct Incident {
    Input input;
    point3f light;
    double gain, area, cosine;
    double *subset;
  };
  struct Hit {
    size_t index;
    double x, y, rgb[3];
  };
  static constexpr size_t blockSize = 32;
  static constexpr size_t maxTransfers = 524288;
  const GhostOptics &model;
  Sensor sensor;
  double iris, mm;
  int nx, ny;
  RcppThread::ThreadPool &pool;
  bool flip;
  double *pixels;
  size_t capacity;
  std::vector<Incident> incident;
  std::vector<std::vector<Hit>> blocks;
  std::unique_ptr<ghostmetal::Session> device;
  const ghostmetal::Result *results = nullptr;
  std::string fallback;
  bool usedMetal = false;

  void StartMetal() {
#ifdef RAY_HAS_METAL_BVH
    // These paths require per-crossing masks, additional planes, or a
    // sensor bounce. Preserve the full CPU model for the entire assembly.
    if (model.stacked || model.attachment.facets || model.opening.Active() ||
        !model.sensorTargets.empty()) {
      fallback = "This aperture, sensor or attachment requires CPU tracing";
      return;
    }
    const auto &table = *model.calibration;
    if (model.pairs.size() > maxTransfers || table.directory.size() > UINT32_MAX) {
      fallback = "Ghost table exceeds Metal batch limits";
      return;
    }
    try {
      ghostmetal::Lens lens;
      static_assert(terms == std::extent_v<decltype(ghostmetal::Ray::basis)>);
      lens.iris = float(iris);
      for (const auto &s : model.surfaces)
        lens.surfaces.push_back({float(s.radius), float(s.Vertex(mm)), float(s.diameter/2),
                                 float(s.before), float(s.after), float(s.coating), s.cylinder});
      for (const auto &p : model.pairs) lens.pairs.push_back({p.front, p.rear});
      lens.fits.resize(table.fits.size());
      for (size_t i = 0; i < table.fits.size(); ++i) {
        const auto &src = table.fits[i];
        auto &dst = lens.fits[i];
        for (int k = 0; k < terms; ++k)
          std::copy(src.c[k].begin(), src.c[k].end(), dst.c[k]);
        dst.glassError = float(src.glassError);
        dst.irisError = float(src.irisError);
      }
      device = ghostmetal::Session::Create(lens, table.directory, capacity);
    } catch (const std::exception &e) {
      fallback = e.what();
    }
#else
    fallback = "Metal not compiled";
#endif
  }

  void RunMetal() {
    auto *rays = device->Inputs();
    for (size_t i = 0; i < incident.size(); ++i) {
      const auto &in = incident[i].input;
      const auto a = model.Prepare(in, iris, mm, &sensor);
      auto &r = rays[i];
      r.x = float(in[0]); r.y = float(in[1]);
      r.dx = float(in[2]); r.dy = float(in[3]);
      r.cell = a.cell;
      r.cosine = float(a.cosine); r.sine = float(a.sine);
      r.flipX = float(a.flipX); r.flipY = float(a.flipY);
      std::copy(a.entrancePower.begin(), a.entrancePower.end(), r.entrancePower);
      std::copy(a.basis.begin(), a.basis.end(), r.basis);
    }
    try {
      results = device->Run(incident.size());
      usedMetal = true;
    } catch (const std::exception &e) {
      // Nothing from this batch has reached the sensor. Reprocess it once
      // on the CPU, retaining earlier batches and their original order.
      results = nullptr;
      device.reset();
      fallback = e.what();
    }
  }

  void TransferBlock(size_t block) {
    auto &hits = blocks[block];
    hits.clear();
    size_t end = std::min(incident.size(), (block + 1) * blockSize);
    for (size_t i = block * blockSize; i < end; ++i) {
      const auto &a = incident[i];
      PreparedRay prepared;
      bool ready = false;
      for (size_t p = 0; p < model.PairCount(); ++p) {
        Output ray;
        const auto *hitRay = results ? results + i * model.PairCount() + p : nullptr;
        if (hitRay && hitRay->status == ghostmetal::blocked) continue;
        if (hitRay && hitRay->status == ghostmetal::transmitted) {
          ray = {hitRay->x, hitRay->y, hitRay->dx, hitRay->dy, 0, 0,
                 hitRay->red, hitRay->green, hitRay->blue};
        } else {
          if (!ready) {
            prepared = model.Prepare(a.input, iris, mm, &sensor);
            ready = true;
          }
          bool fitted;
          if (!model.Transfer(p, a.input, prepared, iris, ray, fitted, mm)) continue;
        }
        double x, y, t;
        if (!model.Geometry().Project(ray, sensor, x, y, t)) continue;
        double u = .5 - x / sensor.width;
        if (flip) u = 1 - u;
        double px = u * nx - .5, py = (.5 + y / sensor.height) * ny - .5;
        if (!(px > -1 && px < nx && py > -1 && py < ny)) continue;
        Hit hit{i, px, py, {}};
        for (int c = 0; c < 3; ++c)
          hit.rgb[c] = a.light[c] * std::clamp(ray[6 + c], 0., 1.);
        hits.push_back(hit);
      }
    }
  }

  void Splat(const Hit &hit) {
    const auto &a = incident[hit.index];
    int ix = int(std::floor(hit.x)), iy = int(std::floor(hit.y));
    for (int j = 0; j < 2; ++j)
      for (int i = 0; i < 2; ++i) {
        if (ix + i < 0 || ix + i >= nx || iy + j < 0 || iy + j >= ny)
          continue;
        double weight = (1 - std::abs(hit.x - ix - i)) * (1 - std::abs(hit.y - iy - j))
                      * a.gain * a.area * a.cosine;
        size_t offset = iy + j + size_t(ny) * (ix + i);
        for (int c = 0; c < 3; ++c)
          pixels[offset + size_t(nx) * ny * c] += hit.rgb[c] * weight;
        if (a.subset)
          a.subset[offset] += GhostWavelet::luminance(hit.rgb[0], hit.rgb[1], hit.rgb[2]) * weight;
      }
  }

public:
  Transport(const GhostOptics &model, Sensor sensor, double iris, double mm, int nx, int ny,
            bool flip, double *pixels, RcppThread::ThreadPool &pool, bool metal)
      : model(model), sensor(sensor), iris(iris), mm(mm), nx(nx), ny(ny), pool(pool),
        flip(flip), pixels(pixels) {
    // Limit both work between interrupt checks and memory for large prescriptions.
    capacity = std::clamp<size_t>(maxTransfers / model.PairCount(), 1, 8192);
    incident.reserve(capacity);
    blocks.resize((capacity + blockSize - 1) / blockSize);
    if (metal) StartMetal();
  }

  void Report(Rcpp::List image) const {
    image.attr("ghost_backend") = !usedMetal ? "cpu" : fallback.empty() ? "metal" : "mixed";
    if (!fallback.empty()) image.attr("ghost_fallback") = fallback;
  }

  void Add(const Input &in, const point3f &light, double gain, double area, double cosine,
           double *subset) {
    incident.push_back({in, light, gain, area, cosine, subset});
    if (incident.size() == capacity) Flush();
  }

  void Flush() {
    if (incident.empty()) return;
    Rcpp::checkUserInterrupt();
    if (device) RunMetal();
    int n = int((incident.size() + blockSize - 1) / blockSize);
    if (pool.getNumThreads() > 1 && n > 1) {
      pool.parallelFor(0, n, [this](int block) { TransferBlock(block); });
      // Finish the whole batch before checking for interruption. A partial
      // block must never be combined with hits from the preceding batch.
      pool.join();
      Rcpp::checkUserInterrupt();
    } else {
      for (int block = 0; block < n; ++block) TransferBlock(block);
    }
    for (int i = 0; i < n; ++i)
      for (const auto &hit : blocks[i]) Splat(hit);
    incident.clear();
  }
};

struct GhostPass::State {
  RayCamera *camera = nullptr;
  std::shared_ptr<const GhostOptics> lens;
  std::unique_ptr<GhostOptics> focused;
  Float focus = 0, aperture = 0;
  Rcpp::NumericVector film, image;
  std::unique_ptr<GhostWavelet> wavelet;
  std::vector<double> subset;
  std::unique_ptr<GhostOptics::Transport> transport;
  std::vector<int> sampleCounts;
  struct View {
    Transform pose, inverse;
    Float time;
    std::vector<Emitter> emitters;
  };
  std::vector<View> shutter;
  int batches = 0;
  int64_t completed = 0, incident = 0;
};

GhostPass::GhostPass(hitable &world, const PointLightSet *points, const InfiniteAreaLight *background,
                     RcppThread::ThreadPool &pool, bool metal)
    : world(world), points(points), background(background), pool(pool), metal(metal) {}

GhostPass::~GhostPass() = default;

void GhostPass::Reset() {
  state.reset();
}

bool GhostPass::Configured(const RayCamera *camera) {
  auto cam = dynamic_cast<const RealisticCamera *>(camera);
  return cam && cam->polynomial && cam->polynomial->ghosts && cam->polynomial->ghosts->strength > 0;
}

bool GhostPass::Toggle(const RayCamera *camera) {
  if (!Configured(camera)) return false;
  enabled = !enabled;
  return true;
}

void GhostPass::Preview(RayCamera *camera, RayMatrix &display, Update update) {
  // Leave both the accumulator and its last reconstructed image intact.
  if (!enabled) return;
  Advance(camera, &display, update);
  if ((!state || !state->transport) && !display.data.empty()) display = RayMatrix();
}

void GhostPass::Finish(RayCamera *camera, Rcpp::List image) {
  if (!enabled) return;
  Advance(camera, nullptr, Update::Finish);
  if (!state || !state->transport) return;
  if (metal) state->transport->Report(image);
  image.attr("lens_ghost_radiance") = state->image;
}

void GhostPass::Advance(RayCamera *camera, RayMatrix *display, Update update) {
  using Input = GhostOptics::Input;
  using Sensor = GhostOptics::Sensor;
  if (!Configured(camera)) {
    Reset();
    return;
  }
  auto cam = static_cast<RealisticCamera *>(camera);
  if (state && (state->camera != cam || state->lens != cam->polynomial->ghosts ||
                state->focus != cam->focusDistance || state->aperture != cam->authored_aperture))
    Reset();
  if (state && !state->transport) return; // No light sources in this view.
  if (state && update != Update::Refine && state->completed >= state->batches) return;
  const bool starting = !state;
  if (starting) {
    state = std::make_unique<State>();
    state->camera = cam;
    state->lens = cam->polynomial->ghosts;
    state->focus = cam->focusDistance;
    state->aperture = cam->authored_aperture;
    if (!cam->converterTravel.empty()) {
      state->focused = std::make_unique<GhostOptics>(*state->lens);
      state->focused->SetConverterTravel(cam->converterTravel);
    }
  }
  auto &work = *state;
  const auto &model = work.focused ? *work.focused : *work.lens;
  const InfiniteLight *environment = background ? background->light.get() : nullptr;
  const int nx = int(cam->cam_width), ny = int(cam->cam_height);
  auto extent = cam->GetPhysicalExtent();
  const double mm = .001 * cam->lens_source->camera_scale;
  const double width = 2 * extent.pMax[0] / mm, height = 2 * extent.pMax[1] / mm;
  const double rear = cam->LensRearZ() / mm, front = rear + model.surfaces.back().Vertex(mm);
  const Sensor sensor{rear, width, height};
  double iris = INFINITY;
  for (auto &s : cam->elementInterfaces)
    if (s.eta == 0)
      iris = std::min(iris, double(s.apertureRadius) / mm);
  auto first = model.surfaces.front();
  const auto &attachment = cam->polynomial->Attachment();
  auto optic = attachment.model;
  bool ideal = optic.kind == front::front_afocal ? optic.magnification != 1 :
               optic.kind == front::front_prism ? optic.deviation != 0 : optic.power != 0;
  const double plane = first.plate.kind ? front : attachment.PlaneZ(cam->LensFrontZ(), cam->lens_source->camera_scale)/mm;
  // The afocal transfer scales pupil coordinates oppositely under reversal.
  double proposal = model.pupilRadius * (optic.kind == front::front_afocal ? optic.magnification : 1)
                  + .25 * std::max(0., plane-front);
  if (optic.kind == front::front_afocal) optic.magnification = 1/optic.magnification;
  const int steps = cam->shutterOpen == cam->shutterClose ? 1 : std::min(model.samples, 8);
  auto makeView = [&](Float unit) {
    State::View view;
    Float motion = cam->sample_motion_time(unit);
    view.time = cam->sample_ray_time(cam->shutterOpen, cam->shutterClose, motion);
    view.pose = cam->ExposurePose(motion, view.time);
    view.inverse = Inverse(view.pose);
    findEmitters(world, Transform(), view.time, view.emitters);
    return view;
  };
  // Reuse the transformed lights at each shutter time across redraws.
  if (starting) {
    work.shutter.reserve(steps);
    for (int j = 0; j < steps; ++j)
      work.shutter.push_back(makeView((j + .5f) / steps));
  }
  const size_t npoints = points ? points->Lights().size() : 0;
  const size_t count = npoints + work.shutter.front().emitters.size() + (environment ? 1 : 0);
  if (!count) return;
  const double exposure =
      cam->iso * (cam->scene_camera_time ? 1 : cam->shutterClose - cam->shutterOpen);
  struct PupilSample {
    double x, y, gx, gy, area;
    point3f origin;
  };
  auto samplePupil = [&](const Transform &pose, int k, int n, double offset = .5, double rotation = 0) {
    double u = (k + offset)/n, a = k * 2.399963229728653 + rotation;
    double r = model.pupilRadius * std::sqrt(u);
    double area = M_PI*model.pupilRadius*model.pupilRadius;
    if (ideal || first.plate.kind) {
      // The ideal plates have unlimited diameter. Mix a disk near the
      // entrance pupil with an unbounded tail for displaced off-axis rays.
      double v = (u-.75)*4;
      r = proposal * std::sqrt(u < .75 ? u/.75 : v/(1-v));
      double q = 1 + (r/proposal)*(r/proposal);
      area = M_PI*proposal*proposal / ((r <= proposal ? .75 : 0) + .25/(q*q));
      double x = r*std::cos(a), y = r*std::sin(a);
      return PupilSample{x,y,0,0,area,pose(point3f(x*mm,y*mm,plane*mm))};
    }
    double x = r * std::cos(a), y = r * std::sin(a);
    double cx = first.cylinder == 2 ? 0 : x, cy = first.cylinder == 1 ? 0 : y;
    double sag = 0, gx = 0, gy = 0;
    if (first.radius) {
      // The equal-area sample is strictly inside the clear disk.
      double root =
          std::copysign(std::sqrt(first.radius * first.radius - cx * cx - cy * cy), first.radius);
      sag = (cx * cx + cy * cy) / (first.radius + root);
      gx = cx / root;
      gy = cy / root;
    }
    if (model.attachment.facets) {
      double f = frontglass::facet_angle(model.attachment,x,y);
      gx = model.attachment.slope*std::cos(f); gy = model.attachment.slope*std::sin(f);
      sag = x*gx+y*gy;
    }
    return PupilSample{x, y, gx, gy, area, pose(point3f(x * mm, y * mm, (front - sag) * mm))};
  };
  auto entranceRay = [&](const PupilSample &sample, const vec3f &d, Input &in) {
    if (!(d[2] > 0)) return false;
    in = {sample.x, sample.y, -d[0]/d[2], -d[1]/d[2]};
    if (!ideal) return true;
    // Incoming slopes use z toward the sensor. A thin power or wedge
    // therefore has the same signed kick as the reversed camera path.
    auto hit = front::transfer_front_ray(optic, sample.x*mm, sample.y*mm, in[2], in[3], 1);
    in = {hit.x/mm,hit.y/mm,hit.dx,hit.dy};
    return enterObjective(front-plane,first.radius,model.pupilRadius,in);
  };
  auto sampleLight = [&](const State::View &view, size_t source, const point3f &origin,
                         random_gen &rng, vec3f &wi) {
    const auto &emitters = view.emitters;
    const Float time = view.time;
    point3f light(0);
    if (source < npoints) {
      auto s = points->Lights()[source].Sample(origin);
      if (s.radiance.squared_length() == 0)
        return point3f(0);
      wi = s.wi;
      if (unblocked(world, Ray(origin, wi, time), (s.position - origin).length(), rng))
        light = s.radiance;
    } else if (source < npoints + emitters.size()) {
      light = sampleEmitter(emitters[source - npoints], origin, time, rng, world, wi);
    } else if (environment && source == count-1) {
      wi = environment->Sample(origin, vec2f(rng.unif_rand(), rng.unif_rand()), time);
      Float pdf = environment->Pdf(origin, wi, time);
      if (pdf > 0 && unblocked(world, Ray(origin, wi, time), INFINITY, rng))
        light = environment->Radiance(origin, wi, time) / pdf;
    }
    return light;
  };

  // Stratify the work among sources in proportion to the irradiance they send
  // into the pupil. Independent pilot samples never contribute to the image.
  // A guaranteed share per source covers partially visible or tiny emitters.
  auto &sampleCounts = work.sampleCounts;
  if (starting) sampleCounts.assign(count, model.samples);
  if (starting && count > 1 && model.samples > 16) {
    const auto midpoint = makeView(.5f);
    std::vector<double> power(count);
    double totalPower = 0;
    for (size_t source = 0; source < count; ++source) {
      Rcpp::checkUserInterrupt();
      random_gen pilot(95831 + source);
      for (int k = 0; k < 32; ++k) {
        auto sample = samplePupil(midpoint.pose, k, 32);
        vec3f wi(0);
        auto light = sampleLight(midpoint, source, sample.origin, pilot, wi);
        auto d = midpoint.inverse(wi);
        Input incoming;
        if (entranceRay(sample,d,incoming))
          power[source] += std::max({light[0], light[1], light[2]}) * d[2] * sample.area;
      }
      totalPower += power[source];
    }
    if (totalPower > 0 && std::isfinite(totalPower)) {
      int floor = std::max(16, model.samples / 16);
      double budget = double(model.samples - floor) * count;
      for (size_t i = 0; i < count; ++i)
        sampleCounts[i] = int(std::min(double(std::numeric_limits<int>::max()),
                                       floor + std::round(budget * (power[i] / totalPower))));
    }
  }
  if (starting) {
    // Each batch estimates the entire exposure. Divide the exact per-source
    // budgets into nearly equal parts, with at least one sample of every light.
    constexpr int target = 32768;
    const int64_t total = std::accumulate(sampleCounts.begin(), sampleCounts.end(), int64_t(0));
    work.batches = int(std::min<int64_t>(*std::min_element(sampleCounts.begin(), sampleCounts.end()),
                                         1 + (total - 1) / target));
    work.film = Rcpp::NumericVector(R_xlen_t(nx) * ny * 3);
    work.film.attr("dim") = Rcpp::IntegerVector::create(ny, nx, 3);
    if (model.reconstruction == GhostOptics::Reconstruction::wavelet) {
      work.wavelet = std::make_unique<GhostWavelet>(nx, ny, pool);
      work.subset.resize(size_t(nx) * ny);
    }
    work.transport = std::make_unique<GhostOptics::Transport>(
        model, sensor, iris, mm, nx, ny, cam->get_camera_flip_x(), work.film.begin(), pool, metal);
  }
  auto &transport = *work.transport;
  const double gain = model.strength * exposure * nx * ny / (width * height);
  uint64_t attempts = 0;
  // A separate stream keeps the first exposure's variance estimate independent
  // of light sampling. All paths and splats from a ray stay in the same group.
  random_gen splitRng(79451);
  do {
    // Repeat only the per-light allocation. The pupil sequence, shutter
    // phase, source RNGs and normalization advance across budget boundaries.
    const int64_t batch = work.completed;
    // Keep just the luminance of batches 2, 4, ... alongside the complete RGB
    // sum. Until the second batch arrives use a random split of the first one.
    if (work.wavelet && batch == 1)
      std::fill(work.subset.begin(), work.subset.end(), 0.);
    double *even = work.wavelet && batch % 2 == 1 ? work.subset.data() : nullptr;
    const bool splitFirst = work.wavelet && batch == 0 &&
                            (update != Update::Finish || work.batches == 1);
    const int64_t slot = batch % work.batches;
    const int64_t cycle = batch / work.batches;
    // Shift the equal-area strata and rotate the spiral independently so
    // successive batches cover the full pupil without replaying the same rays.
    const double offset = std::fmod(.5 + batch * .7548776662466927, 1.);
    const double rotation = 2 * M_PI * std::fmod(batch * .5698402909980532, 1.);
    for (size_t source = 0; source < count; ++source) {
      const int64_t budget = sampleCounts[source];
      const int64_t begin = budget * slot / work.batches;
      const int n = int(budget * (slot + 1) / work.batches - begin);
      const double weight = gain / n;
      // Avoid locking the same pupil radii to one shutter time when n is
      // divisible by the number of time strata.
      const int shift = int(n * std::fmod(batch * .6180339887498949, 1.));
      // Interleave shutter times even for lights with fewer samples than
      // time strata in this batch. Continue their cycle on the next redraw.
      for (int j = 0; j < std::min(n, steps); ++j) {
        const int t = int(((cycle % steps) * budget + begin + j) % steps);
        const auto &view = work.shutter[t];
        random_gen rng(17041 + source + (size_t(batch) * steps + t) * count);
        for (int64_t k = j; k < n; k += steps) {
          if ((attempts++ % 1024) == 0) Rcpp::checkUserInterrupt();
          auto sample = samplePupil(view.pose, int((k + shift) % n), n, offset, rotation);
          vec3f wi(0);
          auto light = sampleLight(view, source, sample.origin, rng, wi);
          if (!(light.squared_length() > 0)) continue;
          vec3f d = view.inverse(wi);
          double cosine = d[2] + sample.gx * d[0] + sample.gy * d[1];
          Input in;
          if (cosine > 0 && entranceRay(sample, d, in)) {
            // Count a visible pupil ray once, regardless of how many glass
            // pairs or optional sensor reflections it produces.
            ++work.incident;
            double *subset = splitFirst && splitRng.unif_rand() < .5 ? work.subset.data() : even;
            transport.Add(in, light, weight, sample.area, cosine, subset);
          }
        }
      }
    }
    transport.Flush();
    ++work.completed;
  } while (update == Update::Finish && work.completed < work.batches);

  // Reconstruct from the raw sum every time, never from the previous display.
  // Even a one-batch preview can receive more splats. Only a standalone
  // final render can safely normalize and filter the film in place.
  if (!work.image.size()) {
    work.image = display ? Rcpp::NumericVector(Rcpp::no_init(work.film.size())) : work.film;
    work.image.attr("dim") = work.film.attr("dim");
  }
  double *image = work.image.begin();
  const double scale = 1. / work.completed;
  std::transform(work.film.begin(), work.film.end(), image, [scale](double x) { return x * scale; });
  if (work.wavelet)
    work.wavelet->reconstruct(image, work.subset.data(), work.completed);
  else if (model.reconstruction == GhostOptics::Reconstruction::adaptive)
    reconstruct(image, nx, ny, work.incident, pool);
  if (!display) return;
  if (display->rows() != unsigned(nx) || display->cols() != unsigned(ny))
    *display = RayMatrix(nx, ny, 3);
  // R stores planar channels. The interactive display reverses both axes.
  for (int x = 0; x < nx; ++x)
    for (int y = 0; y < ny; ++y)
      for (int c = 0; c < 3; ++c)
        (*display)(nx-1-x, ny-1-y, c) = float(image[y + size_t(ny)*(x + size_t(nx)*c)]);
}

#ifdef NOT_CRAN
#include "../hitables/hitablelist.h"
#include <testthat.h>

context("Interactive ghost sampling") {
  test_that("wavelets preserve shared detail and reject noise on small and narrow films") {
    RcppThread::ThreadPool pool(2);
    for (int nx : {1, 7, 31}) {
      for (int ny : {1, 5, 67}) {
        int area = nx * ny;
        GhostWavelet wavelet(nx, ny, pool);
        std::vector<double> film(3*area), group(area);
        film[0] = 1;
        film[area] = 2;
        group[0] = GhostWavelet::luminance(1, 2, 0);
        auto shared = film;
        // Three batches with identical means have no estimated noise.
        wavelet.reconstruct(shared.data(), group.data(), 3);
        expect_true(shared == film);
        // If one of two batches contains all the light, all bands of the
        // difference have the same energy as the signal.
        group[0] *= 2;
        wavelet.reconstruct(film.data(), group.data(), 2);
        if (area > 1) expect_true(film[0] < 1);
        expect_true(std::abs(std::accumulate(film.begin(), film.begin()+area, 0.)-1) < 1e-12);
        expect_true(std::abs(std::accumulate(film.begin()+area, film.begin()+2*area, 0.)-2) < 1e-12);
        expect_true(std::all_of(film.begin(), film.end(), [](double x) { return x >= 0 && std::isfinite(x); }));
        expect_true(std::all_of(film.begin()+2*area, film.end(), [](double x) { return x == 0; }));
      }
    }
  }

  test_that("ghost reconstruction narrows continuously and conserves flux at film edges") {
    RcppThread::ThreadPool pool(1);
    constexpr int nx = 41, ny = 31, area = nx * ny, center = area / 2;
    auto impulse = [&](int samples) {
      std::vector<double> film(3 * area);
      film[center] = 1;
      film[area] = 2;
      std::fill(film.begin() + 2*area, film.end(), 3.);
      reconstruct(film.data(), nx, ny, samples, pool);
      return film;
    };
    auto sparse = impulse(area), dense = impulse(16 * area);
    expect_true(sparse[center] < dense[center]);
    expect_true(dense[center] < 1);
    for (auto film : {&sparse, &dense}) {
      auto p = film->begin();
      expect_true(std::abs(std::accumulate(p, p+area, 0.) - 1) < 1e-12);
      expect_true(std::abs(std::accumulate(p+area, p+2*area, 0.) - 2) < 1e-12);
      expect_true(std::all_of(p+2*area, film->end(), [](double x) { return std::abs(x-3) < 1e-12; }));
      expect_true(*std::min_element(p, film->end()) >= 0);
    }
    auto adjacent = impulse(area + 1);
    expect_true(adjacent[center] > sparse[center]);
    expect_true(adjacent[center] - sparse[center] < .001 * sparse[center]);
  }

  test_that("each redraw refines both lights on the film used by the final render") {
    // A singlet and stop give one two-reflection path. Separate colors let us
    // detect a partial redraw that shows only the first source.
    std::vector<Float> data = {50,4,1.5,22, -50,2,1,22, 0,47,0,18};
    Transform pose;
    AnimatedTransform transform(&pose, 0, &pose, 1);
    RealisticCamera reference(transform, 0, 1, 18, 160, 100, 3, false, data, .035,
                              1, 1, vec3f(0,1,0), pose, point3f(0,0,3), nullptr, false);
    auto lens = std::make_shared<PolynomialLens>(PolynomialLens::Fit(reference));
    Rcpp::NumericMatrix glass(3, 4);
    for (int i = 0; i < 12; ++i) glass(i/4, i%4) = data[i];
    using Rcpp::_;
    auto ghosts = [&](int samples, const char *mode = "adaptive") {
      return GhostOptics::Read(glass, Rcpp::List::create(
        _["version"] = 1, _["axis"] = 0, _["coating_nm"] = Rcpp::NumericVector(3),
        _["samples"] = samples, _["strength"] = 1., _["map"] = R_NilValue,
        _["reconstruction"] = mode), lens->iris);
    };
    lens->ghosts = ghosts(400003);
    RealisticCamera camera(transform, 0, 1, 18, 160, 100, 3, false, data, .035,
                           1, 1, vec3f(0,1,0), pose, point3f(0,0,3), lens);
    auto light = [](double x, double red, double blue) {
      return Rcpp::List::create(_["type"] = "point", _["intensity"] = 1e6,
        _["position"] = Rcpp::NumericVector::create(x, 0, 1000),
        _["color"] = Rcpp::NumericVector::create(red, 0, blue));
    };
    PointLightSet lights(Rcpp::List::create(light(-30, 1, 0), light(30, 0, 1)));
    hitable_list world;
    RcppThread::ThreadPool pool(1);
    GhostPass pass(world, &lights, nullptr, pool, false);
    using Update = GhostPass::Update;
    RayMatrix display;
    expect_false(pass.Toggle(&reference));
    expect_true(pass.Enabled());
    pass.Preview(&camera, display, Update::Refine);
    auto initial = display.data;
    // Hiding a partial exposure pauses it, even if the primary film finishes.
    expect_true(pass.Toggle(&camera));
    expect_false(pass.Enabled());
    pass.Preview(&camera, display, Update::Finish);
    expect_true(display.data == initial);
    Rcpp::List direct = Rcpp::List::create();
    pass.Finish(&camera, direct);
    expect_false(direct.hasAttribute("lens_ghost_radiance"));
    expect_true(pass.Toggle(&camera));
    expect_true(pass.Enabled());
    // Both sources must still change after the 25-batch budget runs out.
    for (int iteration = 1; iteration < 28; ++iteration) {
      auto previous = display.data;
      pass.Preview(&camera, display, Update::Refine);
      for (int channel : {0, 2}) {
        double before = 0, after = 0, difference = 0;
        for (size_t i = channel; i < initial.size(); i += 3) {
          before += previous[i];
          after += display.data[i];
          difference += std::abs(previous[i] - display.data[i]);
        }
        expect_true(before > 0);
        expect_true(difference > 0);
        expect_true(std::abs(after - before) < .1 * before);
      }
    }
    Rcpp::List finished = Rcpp::List::create();
    pass.Finish(&camera, finished);
    Rcpp::NumericVector image = finished.attr("lens_ghost_radiance");
    bool same = true;
    for (int x = 0; x < 160; ++x)
      for (int y = 0; y < 100; ++y)
        for (int c = 0; c < 3; ++c)
          same &= display(159-x, 99-y, c) == float(image[y + 100*(x + 160*c)]);
    expect_true(same);
    auto finalDisplay = display.data;
    expect_true(pass.Toggle(&camera));
    pass.Finish(&camera, direct);
    expect_false(direct.hasAttribute("lens_ghost_radiance"));
    expect_true(pass.Toggle(&camera));
    pass.Preview(&camera, display, Update::Budgeted);
    expect_true(display.data == finalDisplay);
    // Moving the camera while muted clears the film but keeps the switch off.
    expect_true(pass.Toggle(&camera));
    pass.Reset();
    expect_false(pass.Enabled());
    expect_true(pass.Toggle(&camera));
    pass.Preview(&camera, display, Update::Refine);
    expect_true(display.data == initial);
    pass.Preview(&camera, display, Update::Finish);
    expect_true(display.data != finalDisplay);
    auto budgeted = display.data;
    pass.Preview(&camera, display, Update::Budgeted);
    expect_true(display.data == budgeted);
    GhostPass offlinePass(world, &lights, nullptr, pool, false);
    Rcpp::List fixed = Rcpp::List::create();
    offlinePass.Finish(&camera, fixed);
    Rcpp::NumericVector fixedImage = fixed.attr("lens_ghost_radiance");
    Rcpp::List fromPreview = Rcpp::List::create();
    pass.Finish(&camera, fromPreview);
    Rcpp::NumericVector partial = fromPreview.attr("lens_ghost_radiance");
    expect_true(std::equal(fixedImage.begin(), fixedImage.end(), partial.begin(), partial.end()));
    for (int i = 0; i < 3; ++i) pass.Preview(&camera, display, Update::Refine);
    expect_true(display.data == finalDisplay);

    // Five updates of a one-batch lens must reproduce a five-batch render
    // exactly. This also catches filtering the raw film in place on redraw.
    PointLightSet single(Rcpp::List::create(light(-30, 1, 0)));
    for (auto mode : {"adaptive", "wavelet"}) {
      GhostPass live(world, &single, nullptr, pool, false);
      lens->ghosts = ghosts(32768, mode);
      live.Preview(&camera, display, Update::Refine);
      auto first = display.data;
      for (int i = 1; i < 5; ++i) live.Preview(&camera, display, Update::Refine);
      expect_true(display.data != first);
      Rcpp::List refined = Rcpp::List::create();
      live.Finish(&camera, refined);
      Rcpp::NumericVector accumulated = refined.attr("lens_ghost_radiance");
      lens->ghosts = ghosts(5 * 32768, mode);
      live.Reset();
      Rcpp::List standalone = Rcpp::List::create();
      live.Finish(&camera, standalone);
      Rcpp::NumericVector offline = standalone.attr("lens_ghost_radiance");
      expect_true(std::equal(offline.begin(), offline.end(), accumulated.begin(), accumulated.end()));
    }
  }
}
#endif
