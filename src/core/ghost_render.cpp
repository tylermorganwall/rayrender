#include "ghost_optics.h"
#include "camera.h"
#include "polynomial_lens.h"
#include "bvh.h"
#include "../hitables/instance.h"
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
} // namespace

void GhostOptics::Render(RayCamera *camera, Rcpp::List image, hitable &world,
                         const PointLightSet *points, const InfiniteLight *environment) {
  auto cam = dynamic_cast<RealisticCamera *>(camera);
  if (!cam || !cam->polynomial || !cam->polynomial->ghosts)
    return;
  const auto &model = *cam->polynomial->ghosts;
  if (model.strength == 0)
    return;
  const int nx = int(cam->cam_width), ny = int(cam->cam_height);
  auto extent = cam->GetPhysicalExtent();
  const double mm = .001 * cam->lens_source->camera_scale;
  const double width = 2 * extent.pMax[0] / mm, height = 2 * extent.pMax[1] / mm;
  const double rear = cam->LensRearZ() / mm, front = rear + model.surfaces.back().z;
  double iris = INFINITY;
  for (auto &s : cam->elementInterfaces)
    if (s.eta == 0)
      iris = std::min(iris, double(s.apertureRadius) / mm);
  auto first = model.surfaces.front();
  const auto &attachment = cam->polynomial->Attachment();
  auto optic = attachment.model;
  bool ideal = optic.kind == front::front_afocal ? optic.magnification != 1 :
               optic.kind == front::front_prism ? optic.deviation != 0 : optic.power != 0;
  const double plane = attachment.PlaneZ(cam->LensRearZ(), cam->lens_source->camera_scale)/mm;
  // The afocal transfer scales pupil coordinates oppositely under reversal.
  double proposal = model.pupilRadius * (optic.kind == front::front_afocal ? optic.magnification : 1)
                  + .25 * std::max(0., plane-front);
  if (optic.kind == front::front_afocal) optic.magnification = 1/optic.magnification;
  auto &pose = cam->CamTransform;
  Transform inverse = Inverse(pose);
  Float time = cam->scene_camera_time ? cam->scene_camera_time->ray_anchor
                                      : (cam->shutterOpen + cam->shutterClose) * .5f;
  std::vector<Emitter> emitters;
  findEmitters(world, Transform(), time, emitters);
  size_t npoints = points ? points->Lights().size() : 0;
  size_t count = npoints + emitters.size() + (environment ? 1 : 0);
  if (!count)
    return;
  const double exposure =
      cam->iso * (cam->scene_camera_time ? 1 : cam->shutterClose - cam->shutterOpen);
  struct PupilSample {
    double x, y, gx, gy, area;
    point3f origin;
  };
  auto samplePupil = [&](int k, int n) {
    double u = (k + .5)/n, a = k * 2.399963229728653;
    double r = model.pupilRadius * std::sqrt(u);
    double area = M_PI*model.pupilRadius*model.pupilRadius;
    if (ideal) {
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
  auto sampleLight = [&](size_t source, const point3f &origin, random_gen &rng, vec3f &wi) {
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
    } else {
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
  std::vector<int> sampleCounts(count, model.samples);
  if (count > 1 && model.samples > 16) {
    std::vector<double> power(count);
    double totalPower = 0;
    for (size_t source = 0; source < count; ++source) {
      Rcpp::checkUserInterrupt();
      random_gen pilot(95831 + source);
      for (int k = 0; k < 32; ++k) {
        auto sample = samplePupil(k, 32);
        vec3f wi(0);
        auto light = sampleLight(source, sample.origin, pilot, wi);
        auto d = inverse(wi);
        Input incoming;
        if (entranceRay(sample,d,incoming))
          power[source] += std::max({light[0], light[1], light[2]}) * d[2] * sample.area;
      }
      totalPower += power[source];
    }
    if (totalPower > 0 && std::isfinite(totalPower)) {
      int floor = std::max(16, model.samples / 16);
      double pool = double(model.samples - floor) * count;
      for (size_t i = 0; i < count; ++i)
        sampleCounts[i] = int(std::min(double(std::numeric_limits<int>::max()),
                                       floor + std::round(pool * (power[i] / totalPower))));
    }
  }
  Rcpp::NumericVector pass(R_xlen_t(nx) * ny * 3);
  pass.attr("dim") = Rcpp::IntegerVector::create(ny, nx, 3);
  for (size_t source = 0; source < count; ++source) {
    // Fixed quadrature/seed across frames keeps static lamps stable in focus pulls.
    random_gen rng(17041 + source);
    int ns = sampleCounts[source];
    const double gain = model.strength * exposure /
                        ns * nx * ny / (width * height);
    for (int k = 0; k < ns; ++k) {
      if ((k % 1024) == 0)
        Rcpp::checkUserInterrupt();
      auto sample = samplePupil(k, ns);
      auto &origin = sample.origin;
      vec3f wi(0);
      auto light = sampleLight(source, origin, rng, wi);
      if (!(light.squared_length() > 0))
        continue;
      vec3f d = inverse(wi);
      double cosine = d[2] + sample.gx * d[0] + sample.gy * d[1];
      Input in;
      if (!(cosine > 0) || !entranceRay(sample,d,in)) continue;
      const auto prepared = model.Prepare(in);
      for (size_t p = 0; p < model.PairCount(); ++p) {
        Output ray;
        bool fitted;
        if (!model.Transfer(p, in, prepared, iris, ray, fitted))
          continue;
        double u = .5 - (ray[0] + rear * ray[2]) / width;
        if (cam->get_camera_flip_x())
          u = 1 - u;
        double px = u * nx - .5, py = (.5 + (ray[1] + rear * ray[3]) / height) * ny - .5;
        if (!(px > -1 && px < nx && py > -1 && py < ny))
          continue;
        int ix = int(std::floor(px)), iy = int(std::floor(py));
        for (int j = 0; j < 2; ++j)
          for (int i = 0; i < 2; ++i) {
            if (ix + i < 0 || ix + i >= nx || iy + j < 0 || iy + j >= ny)
              continue;
            double weight =
                (1 - std::abs(px - ix - i)) * (1 - std::abs(py - iy - j)) * gain * sample.area * cosine;
            R_xlen_t offset = iy + j + R_xlen_t(ny) * (ix + i);
            for (int c = 0; c < 3; ++c)
              pass[offset + R_xlen_t(nx) * ny * c] +=
                  light[c] * std::clamp(ray[6 + c], 0., 1.) * weight;
          }
      }
    }
  }
  image.attr("lens_ghost_radiance") = pass;
}
