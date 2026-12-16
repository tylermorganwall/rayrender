#ifndef HITABLEH
#define HITABLEH

#include "../math/aabb.h"
#include "../core/ray.h"
#include "../math/vectypes.h"
#include "../materials/texture.h"
#include "../math/rng.h"
#include "../math/sampler.h"
#include <Rcpp.h>
#include "../math/transform.h"
#include "../math/animatedtransform.h"
#include <memory>
#include <optional>
#include <cfloat>
#include <tuple>
#include <unordered_map>

class material;
class hitable;
class MediumBoundary;

// Opt-in only: these intersections must be deterministic and have no alpha or
// medium boundaries. Emissive surfaces also block connections to other lights.
enum class OpaqueShadowType { Unsupported, Opaque, Light, Mixed };

// Intern complete instance paths without hashing their geometry or allocating
// during intersection. Only placements containing sampled lights need a table.
class LightPlacementMap {
  std::unique_ptr<std::unordered_map<uint64_t, uint64_t>> ids;
public:
  void Reset() { ids.reset(); }
  uint64_t Register(uint64_t child, uint64_t &next) {
    if (!ids) ids = std::make_unique<std::unordered_map<uint64_t, uint64_t>>();
    auto inserted = ids->emplace(child, next);
    if (inserted.second) ++next;
    return inserted.first->second;
  }
  uint64_t Resolve(uint64_t child) const {
    if (!ids) return 0;
    auto found = ids->find(child);
    return found == ids->end() ? 0 : found->second;
  }
};

void get_sphere_uv(const vec3f& p, Float& u, Float& v);
void get_sphere_uv(const normal3f& p, Float& u, Float& v);

void get_sphere_uv_z(const vec3f &p, Float &u, Float &v);
void get_sphere_uv_z(const normal3f &p, Float &u, Float &v);
void SetEllipsoidDerivatives(hit_record& hit, const vec3f& axes);

struct alignas(16) hit_record {
  hit_record() : has_bump(false), alpha_miss(false), infinite_area_hit(false) {};
  point3f p; //PBRT: In Interaction
  point3f texture_object_p{0};
  normal3f texture_object_normal{0, 1, 0};
  Float t; //PBRT: In Interaction
  // Ordered medium crossings can be closer than one Float ULP. Keep the
  // computed distance for nearest-hit selection instead of rounding away
  // a thin entry/exit interval at a sharp mesh edge.
  double precise_t = INFINITY;
  double OrderedDistance() const {
    return std::isfinite(precise_t) ? precise_t : double(t);
  }
  Float DistanceUpperBound() const {
    return double(t) < OrderedDistance() ? std::nextafter(t, Float(INFINITY)) : t;
  }
  normal3f normal; //PBRT: In interaction
  normal3f geometric_normal{0};
  // View-independent interpolated normal before bump mapping. Mesh smoothing
  // defines the diffuse base surface, not a perturbation of each flat triangle.
  // Zero falls back to geometric_normal for primitives without smooth normals.
  normal3f base_shading_normal{0};
  // Raw smooth (and, when present, corrected bump) input before ray-dependent
  // triangle repairs. Zero means an analytic primitive: use its normal/bump.
  normal3f physical_shading_normal{0};
  const MediumBoundary* medium_boundary = nullptr;
  uint64_t boundary_id = 0; // Scene-assigned placement ID; zero for ordinary surfaces.
  // Ordinary candidate intersections need no medium placement. Keep its two
  // matrices unconstructed until a boundary supplies them, without allocating.
  std::optional<Transform> medium_to_world;
#ifdef DEBUGBVH
  Float bvh_nodes;
#endif
  vec3f dpdu, dpdv; //PBRT: In SurfaceInteraction
  normal3f dndu{0}, dndv{0};
  vec3f dpdx{0}, dpdy{0};
  Float dudx = 0, dvdx = 0, dudy = 0, dvdy = 0;
  bool has_differentials = false;
  void ComputeDifferentials(const Ray& ray);
  vec3f pError; //PBRT: In Interaction
  Float u; //PBRT: In SurfaceInteraction
  Float v; //PBRT: In SurfaceInteraction
  bool has_bump; 
  bool alpha_miss;
  bool infinite_area_hit;
  normal3f bump_normal{0};

  // vec3f wo; //PBRT: In Interaction, negative ray direction
  const hitable* shape = nullptr; //PBRT: In SurfaceInteraction, const Shape *shape
  uint64_t light_placement = 0; // Distinguishes shared emitters in nested instances.
  material* mat_ptr; //PBRT: In SurfaceInteraction as bsdf or bssrdf

  const Transform& MediumToWorld() const {
    if (medium_to_world) return *medium_to_world;
    static const Transform identity;
    return identity;
  }

  // mutable vec3f dpdx, dpdy;
  // mutable normal3f dndu, dndv;
  // mutable Float dudx, dvdx, dudy, dvdy;
  //const Shape *shape (recording the shape)
  //const Primitive *primitive (recording the primitive)
  //int faceIndex (for ptex lookups)
};

// Deterministic surface events preserve a first-order beam. Diffuse/rough or
// volume scattering must clear it rather than reuse unrelated incoming UVs.
void PropagateRayDifferentials(const Ray& incoming, const hit_record& hit, Ray& outgoing,
                              bool transmission, Float eta, bool passthrough = false);

class hitable {
  public:
    hitable() : reverseOrientation(false), transformSwapsHandedness(false) {}
    hitable(Transform* ObjectToWorld, 
            Transform* WorldToObject, 
            std::shared_ptr<material> mat_ptr,
            bool reverseOrientation) : 
      ObjectToWorld(ObjectToWorld), 
      WorldToObject(WorldToObject), 
      mat_ptr(mat_ptr), 
      reverseOrientation(reverseOrientation),
      transformSwapsHandedness(ObjectToWorld->SwapsHandedness()) {}
    virtual const bool hit(const Ray& r, Float t_min, Float t_max, hit_record& rec, random_gen& rng) const = 0;
    virtual const bool hit(const Ray& r, Float tmin, Float tmax, hit_record& rec, Sampler* sampler) const = 0;
    virtual bool HitP(const Ray &r, Float t_min, Float t_max, random_gen& rng) const {
      hit_record tmp;
      return hit(r, t_min, t_max, tmp, rng);
    }
    virtual bool HitP(const Ray &r, Float t_min, Float t_max, Sampler* sampler) const {
      hit_record tmp;
      return hit(r, t_min, t_max, tmp, sampler);
    }

    virtual OpaqueShadowType ShadowType() const { return OpaqueShadowType::Unsupported; }
    // Queried only when constructing a texture context; ordinary intersections
    // need neither a larger hit record nor another per-hit assignment.
    virtual int TextureFaceIndex() const { return -1; }
    virtual bool OpaqueHit(const Ray&, Float, Float, random_gen&) const { return false; }


    // virtual const bool hit(const CompactRay& r, Float t_min, Float t_max, hit_record& rec, random_gen& rng) const = 0;
    // virtual const bool hit(const CompactRay& r, Float t_min, Float t_max, hit_record& rec, Sampler* sampler) const = 0;

    virtual bool bounding_box(Float t0, Float t1, aabb& box) const = 0;
    virtual Float pdf_value(const point3f& o, const vec3f& v, random_gen& rng, Float time = 0) {
      return(0.0);
    }
    virtual Float pdf_value(const point3f& o, const vec3f& v, Sampler* sampler, Float time = 0) {
      return(0.0);
    }
    virtual vec3f random(const point3f& o, random_gen& rng, Float time = 0) {
      return(vec3f(0,1,0));
    }
    virtual vec3f random(const point3f& o, Sampler* sampler, Float time = 0) {
      return(vec3f(0,1,0));
    }
    virtual std::string GetName() const = 0;

    virtual size_t GetSize() = 0;
    virtual std::pair<size_t,size_t> CountNodeLeaf() {
      return(std::pair<size_t,size_t>(0,1));
    }

    virtual void hitable_info_bounds(Float t0, Float t1) const = 0;
    
    virtual ~hitable() {}
    Transform* ObjectToWorld;
    Transform* WorldToObject;
    const std::shared_ptr<material> mat_ptr;
    const bool reverseOrientation;
    const bool transformSwapsHandedness;
};


class AnimatedHitable: public hitable {
public:
  AnimatedHitable(std::shared_ptr<hitable> &primitive,
                  const AnimatedTransform &PrimitiveToWorld)
    : primitive(primitive), sampling_primitive(primitive), PrimitiveToWorld(PrimitiveToWorld) {}
  ~AnimatedHitable() {}
  const bool hit(const Ray& r, Float t_min, Float t_max, hit_record& rec, random_gen& rng) const;
  const bool hit(const Ray& r, Float tmin, Float tmax, hit_record& rec, Sampler* sampler) const;
  virtual bool HitP(const Ray &r, Float t_min, Float t_max, random_gen& rng) const {
    hit_record tmp;
    return hit(r, t_min, t_max, tmp, rng);
  }
  virtual bool HitP(const Ray &r, Float t_min, Float t_max, Sampler* sampler) const {
    hit_record tmp;
    return hit(r, t_min, t_max, tmp, sampler);
  }

  Float pdf_value(const point3f& o, const vec3f& v, random_gen& rng, Float time = 0);
  Float pdf_value(const point3f& o, const vec3f& v, Sampler* sampler, Float time = 0);
  vec3f random(const point3f& o, random_gen& rng, Float time = 0);
  vec3f random(const point3f& o, Sampler* sampler, Float time = 0);
  std::string GetName() const;
  size_t GetSize() {
    return(sizeof(*this));
  }
  virtual void hitable_info_bounds(Float t0, Float t1) const {
    aabb box;
    bounding_box(t0, t1, box);
    Rcpp::Rcout << GetName() << ": " <<  box.min() << "-" << box.max() << "\n";
  }
  bool bounding_box(Float t0, Float t1, aabb& box) const;
  std::shared_ptr<hitable> primitive;
  // Imported meshes can sample just their emissive faces under the same placement.
  std::shared_ptr<hitable> sampling_primitive;
  const AnimatedTransform PrimitiveToWorld;
  LightPlacementMap light_placements;
};



#endif
