#ifndef CAMERAH
#define CAMERAH

#include "../math/vec3.h"
#include "../math/point3.h"
#include "../math/onbh.h"
#include "../math/animatedtransform.h"
#include "../math/bounds.h"
#include "../math/mathinline.h"

#include <cmath>
#include <stdexcept>


struct CameraSample {
  point2f pFilm;
  point2f pLens;
  Float time;
  CameraSample(point2f pFilm_, point2f pLens_, Float time_) : 
    pFilm(pFilm_), pLens(pLens_), time(time_) {};
  CameraSample(vec2f pFilm_, vec2f pLens_, Float time_) : 
    pFilm(point2f(pFilm_.xy.x,pFilm_.xy.y)), pLens(point2f(pLens_.xy.x,pLens_.xy.y)), time(time_) {};
};

namespace animation { class CameraTrack; }

class RayCamera {
  public:
    RayCamera() {};
    virtual ~RayCamera() {};
    // Authored camera data are immutable. Only the frame clock is republished,
    // on the owning thread between completed sampling batches.
    std::shared_ptr<const animation::CameraTrack> scene_camera_track;
  std::shared_ptr<SceneTimeContext> scene_camera_time;
  Float scene_camera_aspect = 1;
    virtual Ray get_ray(Float s, Float t, point3f u3, Float u) {
      return(Ray());
    };
    virtual void update_position(vec3f delta, bool update_uvw, bool update_focal = true) = 0;
    virtual void update_fov(Float delta_fov)  = 0;
    virtual void update_aperture(Float delta_aperture)  = 0;
    virtual void update_focal_distance(Float delta_focus)  = 0;
    virtual void update_look_direction(vec3f dir) = 0;
    virtual void update_lookat(point3f point) = 0;
    virtual void update_up(vec3f up) = 0;
    virtual void rotate_up(Float angle_degrees) = 0;
    virtual void rotate_forward(Float angle_degrees) = 0;
    virtual void update_position_absolute(point3f point) = 0;
    virtual void update_ortho_absolute(vec2f o_size) = 0;
    virtual void update_aperture_absolute(Float aperture) = 0;
    virtual void update_focal_absolute(Float focal_length) = 0;
    virtual void update_fov_absolute(Float fov) = 0;
    virtual void set_camera_motion_blur(bool enabled) = 0;
    virtual bool get_camera_motion_blur() const = 0;
    virtual void set_camera_motion_blur_range(point3f start_origin,
                                              point3f start_lookat,
                                              vec3f start_up,
                                              Float start_focal,
                                              point3f end_origin,
                                              point3f end_lookat,
                                              vec3f end_up,
                                              Float end_focal) = 0;
    void set_shutter_speed(Float value) {
      if(std::isnan(value) ||
         value < static_cast<Float>(1) ||
         (std::isinf(value) && value < static_cast<Float>(0))) {
        throw std::runtime_error("shutter_speed must be greater than or equal to 1, or Inf.");
      }
      shutter_speed = value;
    }
    Float get_shutter_speed() const {return(shutter_speed);}
    std::pair<Float, Float> ShutterInterval() const;
    // Reverse film coordinates before tracing, so preview, picking and ray
    // differentials use the same handedness as the final image.
    void set_camera_flip_x(bool value) { camera_flip_x = value; }
    bool get_camera_flip_x() const { return camera_flip_x; }
    // Navigation follows the displayed horizontal axis, including imported
    // camera reflections. Keep get_u() unchanged for projection/export code.
    vec3f get_navigation_u() { return camera_flip_x ? -get_u() : get_u(); }
    void rotate_navigation_up(Float angle_degrees) {
      rotate_up(camera_flip_x ? -angle_degrees : angle_degrees);
    }
    
    virtual void reset()  = 0;
    virtual Float GenerateRay(const CameraSample &sample, Ray* ray2) const {
      return(0.0);
    };
    Ray get_ray_differential(Float s, Float t, point3f lens, Float time,
                             Float ds, Float dt, Float scale = 1);
    Float GenerateRayDifferential(const CameraSample& sample, Ray* ray,
                                  Float ds, Float dt, Float scale = 1) const;
    virtual vec3f get_w() = 0;
    virtual vec3f get_u() = 0;
    virtual vec3f get_v() = 0;
    virtual Float get_fov() = 0;
    virtual Float get_aperture() = 0;
    virtual Float get_focal_distance() = 0;
    virtual point3f get_origin() = 0;
    virtual Float get_iso() {return(1.f);}
    virtual vec3f get_up() {return(vec3f(0,1,0));}
    virtual point3f get_lookat() {return(point3f(0,0,0));}
    virtual point2f get_ortho() {return(point2f(1.f,1.f));}
    
  protected:
    Float film_x(Float value) const { return camera_flip_x ? 1 - value : value; }
    bool camera_flip_x = false;
    Float sample_ray_time(Float begin, Float end, Float motion_time) const {
      // Full-pose samples publish a double scene epoch. Keep the ray exactly at
      // its anchor instead of rounding epoch + shutter offset into a float.
      if (scene_camera_time && scene_camera_time->shutter_unit >= 0)
        return scene_camera_time->ray_anchor;
      return begin + (end - begin) * motion_time;
    }
    Float sample_motion_time(Float unit_time) const {
      if (scene_camera_time && scene_camera_time->shutter_unit >= 0)
        unit_time = scene_camera_time->shutter_unit;
      Float u = clamp(unit_time, static_cast<Float>(0), static_cast<Float>(1));
      if(std::isinf(shutter_speed)) {
        return static_cast<Float>(0);
      }
      return u / shutter_speed;
    }
    Float shutter_speed = static_cast<Float>(2);
    
};

class camera : public RayCamera {
  public:
    camera(point3f lookfrom, point3f _lookat, vec3f _vup, Float vfov, Float aspect, Float aperture, Float _focus_dist,
           Float t0, Float t1, Float _iso);
    Ray get_ray(Float s, Float t, point3f u3, Float u);

    void update_position(vec3f delta, bool update_uvw, bool update_focal = true);
    void update_fov(Float delta_fov);
    void update_aperture(Float delta_aperture);
    void update_focal_distance(Float delta_focus);
    void update_look_direction(vec3f dir);
    void update_lookat(point3f point);
    void update_up(vec3f up);
    void rotate_up(Float angle_degrees);
    void rotate_forward(Float angle_degrees);
    void update_position_absolute(point3f point);
    void update_ortho_absolute(vec2f o_size);
    void update_aperture_absolute(Float aperture);
    void update_focal_absolute(Float focal_length);
    void update_fov_absolute(Float fov_new);
    void set_camera_motion_blur(bool enabled);
    bool get_camera_motion_blur() const {return(camera_motion_blur);}
    void set_camera_motion_blur_range(point3f start_origin,
                                      point3f start_lookat,
                                      vec3f start_up,
                                      Float start_focal,
                                      point3f end_origin,
                                      point3f end_lookat,
                                      vec3f end_up,
                                      Float end_focal);
    
    void reset();
    vec3f get_w() {return(w);}
    vec3f get_u() {return(u);}
    vec3f get_v() {return(v);}
    Float get_fov() {return(fov);}
    Float get_aperture() {return(lens_radius * 2);}
    Float get_focal_distance() {return(focus_dist);}

    point3f get_origin() {return(origin);}
    vec3f get_up() {return(vup);}
    point3f get_lookat() {return(lookat);}
    point2f get_ortho() {return(point2f(1.f,1.f));}
    Float get_iso() {return(iso);}

    Float half_height;
    Float half_width;
    point3f origin;
    point3f lookat;
    Float focus_dist;
    vec3f vup;
    point3f lower_left_corner;
    vec3f horizontal;
    vec3f vertical;
    vec3f u, v, w;
    Float time0, time1;
    Float lens_radius;
    Float start_lens_radius;
    point3f start_origin;
    Float start_focus_dist;
    Float aspect;
    Float fov;
    Float start_fov;
    point3f start_lookat;
    vec3f start_vup;
    bool camera_motion_blur;
    bool camera_motion_blur_has_range;
    point3f camera_motion_start_origin;
    point3f camera_motion_start_lookat;
    vec3f camera_motion_start_up;
    Float camera_motion_start_focal;
    point3f camera_motion_end_origin;
    point3f camera_motion_end_lookat;
    vec3f camera_motion_end_up;
    Float camera_motion_end_focal;
	Float iso;
    
};

class ortho_camera : public RayCamera {
public:
  ortho_camera(point3f lookfrom, point3f _lookat, vec3f _vup, 
               Float _cam_width, Float _cam_height, 
               Float t0, Float t1, Float _iso);
  Ray get_ray(Float s, Float t, point3f u3, Float u);
  void update_position(vec3f delta, bool update_uvw, bool update_focal = true);
  void update_fov(Float delta_fov);
  void update_aperture(Float delta_aperture);
  void update_focal_distance(Float delta_focus);
  void update_look_direction(vec3f dir);
  void update_lookat(point3f point);
  void update_up(vec3f up);
  void rotate_up(Float angle_degrees);
  void rotate_forward(Float angle_degrees);
  void update_position_absolute(point3f point);
  void update_ortho_absolute(vec2f o_size);
  void update_aperture_absolute(Float aperture);
  void update_focal_absolute(Float focal_length);
  void update_fov_absolute(Float fov_new);
  void set_camera_motion_blur(bool enabled);
  bool get_camera_motion_blur() const {return(camera_motion_blur);}
  void set_camera_motion_blur_range(point3f start_origin,
                                    point3f start_lookat,
                                    vec3f start_up,
                                    Float start_focal,
                                    point3f end_origin,
                                    point3f end_lookat,
                                    vec3f end_up,
                                    Float end_focal);
  
  void reset();
  vec3f get_w() {return(w);}
  vec3f get_u() {return(u);}
  vec3f get_v() {return(v);}
  Float get_fov() {return(0);} 
  Float get_aperture() {return(0);} 
  Float get_focal_distance() {return(0);}
  point3f get_origin() {return(origin);}
  vec3f get_up() {return(vup);}
  point3f get_lookat() {return(lookat);}
  point2f get_ortho() {return(point2f(cam_width,cam_height));}
  Float get_iso() {return(iso);}

  point3f origin;
  point3f lower_left_corner;
  point3f start_origin;
  point3f lookat;
  vec3f vup;
  vec3f start_vup;
  vec3f horizontal;
  vec3f vertical;
  vec3f u, v, w;
  Float time0, time1;
  Float cam_width, cam_height;
  Float start_cam_width, start_cam_height;
  point3f start_lookat;
  Float focus_dist;
  Float initial_ratio;
  bool camera_motion_blur;
  bool camera_motion_blur_has_range;
  point3f camera_motion_start_origin;
  point3f camera_motion_start_lookat;
  vec3f camera_motion_start_up;
  Float camera_motion_start_focal;
  point3f camera_motion_end_origin;
  point3f camera_motion_end_lookat;
  vec3f camera_motion_end_up;
  Float camera_motion_end_focal;
	Float iso;
};


class environment_camera : public RayCamera {
  public:
    environment_camera(point3f lookfrom, point3f lookat, vec3f _vup, 
                       Float t0, Float t1, Float _iso);
    Ray get_ray(Float s, Float t, point3f u3, Float u);
    void update_position(vec3f delta, bool update_uvw, bool update_focal = true);
    void update_fov(Float delta_fov);
    void update_aperture(Float delta_aperture);
    void update_focal_distance(Float delta_focus);
    void update_look_direction(vec3f dir);
    void update_lookat(point3f point);
    void update_up(vec3f up);
    void rotate_up(Float angle_degrees);
    void rotate_forward(Float angle_degrees);
    void update_position_absolute(point3f point);
    void update_ortho_absolute(vec2f o_size);
    void update_aperture_absolute(Float aperture);
    void update_focal_absolute(Float focal_length);
    void update_fov_absolute(Float fov_new);
    void set_camera_motion_blur(bool enabled);
    bool get_camera_motion_blur() const {return(camera_motion_blur);}
    void set_camera_motion_blur_range(point3f start_origin,
                                      point3f start_lookat,
                                      vec3f start_up,
                                      Float start_focal,
                                      point3f end_origin,
                                      point3f end_lookat,
                                      vec3f end_up,
                                      Float end_focal);
    
    void reset();
    vec3f get_w();
    vec3f get_u();
    vec3f get_v();
    Float get_fov() {return(360);}
    Float get_aperture() {return(0);}
    Float get_focal_distance() {return(0);}
    point3f get_origin() {return(origin);}
    vec3f get_up() {return(vup);}
    point3f get_lookat() {return(lookat);}
    point2f get_ortho() {return(point2f(1.f,1.f));}
    Float get_iso() {return(iso);}

    point3f origin;
    point3f start_origin;
    vec3f u, v, w;
    Float nx, ny;
    Float time0, time1;
    onb uvw;
    vec3f vup;
    vec3f start_vup;
    point3f lookat;
    point3f start_lookat;
    bool camera_motion_blur;
    bool camera_motion_blur_has_range;
    point3f camera_motion_start_origin;
    point3f camera_motion_start_lookat;
    vec3f camera_motion_start_up;
    Float camera_motion_start_focal;
    point3f camera_motion_end_origin;
    point3f camera_motion_end_lookat;
    vec3f camera_motion_end_up;
    Float camera_motion_end_focal;
	Float iso;
    
};

class PolynomialLens;
class RealisticCamera  : public RayCamera {
  friend void ExportWavefrontCamera(RayCamera &, struct WFCamera &, std::vector<struct WFVector> &);
public:
  // Called at a completed-batch boundary when the scene-time exposure changes.
  std::pair<Float, Float> GetShutterInterval() const { return {shutterOpen, shutterClose}; }
  void SetShutterInterval(Float begin, Float end) { shutterOpen = begin; shutterClose = end; }
  // Updates only the rigid pose, preserving the initialized lens and pupils.
  void SetScenePose(point3f position, point3f target, vec3f up);
  // Initializing the orbit pivot must preserve the exact optical transform.
  void SetOrbitDistance(Float distance) { lookat = get_origin() + unit_vector(get_w()) * distance; }
  // Prepare exact snapshot optics before publishing a new render revision.
  std::unique_ptr<RealisticCamera> WithSceneOptics(Float aperture, Float focus) const;
  friend class PolynomialLens;
  friend class GhostOptics;
  friend class GhostPass;
  // RealisticCamera Public Methods
  RealisticCamera(const AnimatedTransform &CameraToWorld, Float shutterOpen,
                  Float shutterClose, Float apertureDiameter, Float cam_width, Float cam_height,
                  Float focusDistance, bool simpleWeighting,
                  std::vector<Float> &lensData,
                  Float film_size, Float camera_scale, Float _iso,
                  vec3f _camera_up, Transform _CamTransform, 
                  point3f _lookat, std::shared_ptr<const PolynomialLens> polynomial = nullptr,
                  bool preparePupils = true);
  Float GenerateRay(const CameraSample &sample, Ray* ray2) const;
  bool GeneratePickRay(point2f film, Float time, Ray *ray) const;
  void update_position(vec3f delta, bool update_uvw, bool update_focal = true);
  void update_fov(Float delta_fov);
  void update_aperture(Float delta_aperture);
  void update_focal_distance(Float delta_focus);
  void update_look_direction(vec3f dir);
  void update_lookat(point3f point);
  void update_up(vec3f up);
  void rotate_up(Float angle_degrees);
  void rotate_forward(Float angle_degrees);
  void update_position_absolute(point3f point);
  void update_ortho_absolute(vec2f o_size);
  void update_aperture_absolute(Float aperture);
  void update_focal_absolute(Float focal_length);
  void update_fov_absolute(Float fov_new);
  void set_camera_motion_blur(bool enabled);
  bool get_camera_motion_blur() const {return(camera_motion_blur);}
  void set_camera_motion_blur_range(point3f start_origin,
                                    point3f start_lookat,
                                    vec3f start_up,
                                    Float start_focal,
                                    point3f end_origin,
                                    point3f end_lookat,
                                    vec3f end_up,
                                    Float end_focal);
  
  void reset();
  vec3f get_w();
  vec3f get_u();
  vec3f get_v();
  Float get_fov() {return(-1);}
  Float get_aperture() {return(authored_aperture);}
  Float get_focal_distance() {return(focusDistance);}
  point3f get_origin();
  Float get_iso() {return(iso);}
  vec3f get_up() {return(camera_up);}
  point3f get_lookat() {return(lookat);}
  point2f get_ortho() {return(point2f(1.f,1.f));}
  
private:
  // RealisticCamera Private Declarations
  struct LensElementInterface {
    Float curvatureRadius;
    Float thickness;
    Float eta;
    Float apertureRadius;
  };
  
  // RealisticCamera Private Data
  std::vector<LensElementInterface> elementInterfaces;
  std::vector<Bounds2f> exitPupilBounds;
  std::shared_ptr<const PolynomialLens> polynomial;
  // Change in each cylindrical air gap, in prescription mm, objective outward.
  // Independent camera instances can share a fitted profile at different focus.
  std::vector<float> converterTravel;
  void FocusGlass();
  Float polynomialStop = 0, polynomialPupilRadius = 0;
  point3f FilmPoint(point2f xy) const;
  Transform ExposurePose(Float motionTime, Float rayTime) const;
  void PreparePolynomialPupils();
  void PreparePolynomialStop();
  // The polynomial calibration and the production tracer share the same glass.
  struct LensProbe {
    point2f stop{0, 0};
    Float clearance = 1, transmission = 1;
    bool stopOnly = false;
  };
  template<bool measure> bool TraceFilm(const Ray &ray, Ray *out, LensProbe *probe) const;
  // Keep the unmodified descriptor: the legacy constructor adjusts its input
  // aperture stop. Reusing that adjusted input would make reverse seeks depend
  // on the narrowest aperture previously visited.
  struct LensSource {
    std::vector<Float> elements;
    Float film_size;
    Float camera_scale;
  };
  std::shared_ptr<const LensSource> lens_source;
  bool scene_optics_prepared = true;
  
  // RealisticCamera Private Methods
  Float LensRearZ() const { 
    return elementInterfaces.back().thickness; 
  }
  Float LensFrontZ() const {
    Float zSum = 0;
    for (const LensElementInterface &element : elementInterfaces)
      zSum += element.thickness;
    return zSum;
  }
  Float RearElementRadius() const {
    return elementInterfaces.back().apertureRadius;
  }
  
  bool TraceLensesFromFilm(const Ray &r, Ray *rOut) const;
  static bool IntersectSphericalElement(Float radius, Float zCenter,
                                        const Ray &ray, Float *t,
                                        normal3f *n);
  bool TraceLensesFromScene(const Ray &rCamera, Ray* rOut) const;
  static void ComputeCardinalPoints(const Ray &rIn, const Ray &rOut, Float *p,
                                    Float *f);
  void ComputeThickLensApproximation(Float pz[2], Float f[2]) const;
  Float FocusThickLens(Float focusDistance, bool throw_error = true);
  Bounds2f BoundExitPupil(Float pFilmX0, Float pFilmX1, int samples = 1024 * 1024) const;
  point3f SampleExitPupil(const point2f &pFilm, const point2f &lensSample,
                          Float *sampleBoundsArea) const;
  Float FocusBinarySearch(Float focusDistance);
  Float FocusDistance(Float filmDistance);
  Bounds2f GetPhysicalExtent() const;
  
  AnimatedTransform CameraToWorld;
  Transform CameraMovement;
  
  Float shutterOpen;
  Float shutterClose;
  const bool simpleWeighting;
  Float cam_width;
  Float cam_height;
  Float diag;
  Float min_aperture;
  bool init;
  Float iso;
  vec3f camera_up;
  vec3f start_camera_up;
  Transform CamTransform;
  point3f origin;
  Float authored_aperture, start_aperture;
  Float focusDistance;
  Float start_focusDistance;
  point3f start_lookat;
  point3f lookat;
  bool camera_motion_blur;
  bool camera_motion_blur_has_range;
  point3f camera_motion_start_origin;
  point3f camera_motion_start_lookat;
  vec3f camera_motion_start_up;
  Float camera_motion_start_focal;
  point3f camera_motion_end_origin;
  point3f camera_motion_end_lookat;
  vec3f camera_motion_end_up;
  Float camera_motion_end_focal;
};


  
#endif
