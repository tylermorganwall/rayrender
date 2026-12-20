#include "ghost_optics.h"
#include "../core/camera.h"
#include "camera_track.h"
#include "polynomial_lens.h"
#include "low_discrepancy.h"
#include "../math/quaternion.h"
#include <cmath>

Ray RayCamera::get_ray_differential(Float s, Float t, point3f lens, Float time, Float ds, Float dt,
                                    Float scale) {
  Ray ray = get_ray(s, t, lens, time);
  const Ray x = get_ray(s + ds, t, lens, time), y = get_ray(s, t + dt, lens, time);
  ray.rx_origin = x.o;
  ray.ry_origin = y.o;
  ray.rx_direction = x.d;
  ray.ry_direction = y.d;
  ray.has_differentials = true;
  ray.ScaleDifferentials(scale);
  for (int i = 0; i < 3; ++i) {
    if (!std::isfinite(ray.rx_origin[i]) || !std::isfinite(ray.ry_origin[i]) ||
        !std::isfinite(ray.rx_direction[i]) || !std::isfinite(ray.ry_direction[i]))
      ray.has_differentials = false;
  }
  return ray;
}

Float RayCamera::GenerateRayDifferential(const CameraSample &sample, Ray *ray, Float ds, Float dt,
                                         Float scale) const {
  const Float weight = GenerateRay(sample, ray);
  ray->has_differentials = false;
  if (!(weight > 0))
    return weight;
  // Use the same lens/time samples so derivatives describe the pixel footprint,
  // not changes in aperture or shutter position. Retry the opposite offset if
  // an adjacent realistic-camera ray is blocked by the lens system.
  Ray adjacent[2];
  for (int axis = 0; axis < 2; ++axis) {
    bool valid = false;
    for (Float sign : {Float(1), Float(-1)}) {
      auto shifted = sample;
      shifted.pFilm.e[axis] += sign * (axis == 0 ? ds : dt);
      if (!(GenerateRay(shifted, &adjacent[axis]) > 0))
        continue;
      if (sign < 0) {
        adjacent[axis].o = ray->o + (ray->o - adjacent[axis].o);
        adjacent[axis].d = ray->d + (ray->d - adjacent[axis].d);
      }
      valid = true;
      break;
    }
    if (!valid)
      return weight;
  }
  ray->rx_origin = adjacent[0].o;
  ray->ry_origin = adjacent[1].o;
  ray->rx_direction = adjacent[0].d;
  ray->ry_direction = adjacent[1].d;
  ray->has_differentials = true;
  ray->ScaleDifferentials(scale);
  return weight;
}

#ifdef NOT_CRAN
#include <testthat.h>
#endif

namespace {
struct CameraMotionFrame {
  point3f origin;
  vec3f right;
  vec3f up;
  vec3f forward;
  Float focal;
};

inline void BuildPBRTCameraFrame(const vec3f& forward_hint, const vec3f& up_hint,
                                 vec3f& forward, vec3f& right, vec3f& up2) {
  forward = forward_hint.length() > 0 ? unit_vector(forward_hint) : vec3f(0, 0, 1);
  vec3f up = up_hint.length() > 0 ? unit_vector(up_hint) : vec3f(0, 1, 0);
  right = cross(up, forward);
  if (right.squared_length() < static_cast<Float>(1e-12)) {
    // Fallback when up is parallel to the view direction.
    up = std::abs(forward.xyz.y) < static_cast<Float>(0.999) ? vec3f(0, 1, 0) : vec3f(1, 0, 0);
    right = cross(up, forward);
    if (right.squared_length() < static_cast<Float>(1e-12)) {
      up = vec3f(0, 0, 1);
      right = cross(up, forward);
    }
  }
  right = unit_vector(right);
  up2 = unit_vector(cross(forward, right));
}

inline void BuildPBRTCameraFrameFromLookAt(const point3f& lookfrom, const point3f& lookat,
                                           const vec3f& up_hint,
                                           vec3f& forward, vec3f& right, vec3f& up2) {
  BuildPBRTCameraFrame(lookat - lookfrom, up_hint, forward, right, up2);
}

inline void RecomputePerspectiveScreen(camera& cam) {
  cam.lower_left_corner = cam.origin - cam.half_width * cam.focus_dist * cam.u -
    cam.half_height * cam.focus_dist * cam.v + cam.focus_dist * cam.w;
  cam.horizontal = 2.0f * cam.half_width * cam.focus_dist * cam.u;
  cam.vertical = 2.0f * cam.half_height * cam.focus_dist * cam.v;
}

inline void RecomputeOrthoScreen(ortho_camera& cam) {
  cam.lower_left_corner = cam.origin - cam.cam_width / 2 * cam.u - cam.cam_height / 2 * cam.v;
  cam.horizontal = cam.cam_width * cam.u;
  cam.vertical = cam.cam_height * cam.v;
}

inline Matrix4x4 CameraBasisMatrix(const vec3f& right,
                                   const vec3f& up,
                                   const vec3f& forward) {
  return Matrix4x4(right.xyz.x, up.xyz.x, forward.xyz.x, 0,
                   right.xyz.y, up.xyz.y, forward.xyz.y, 0,
                   right.xyz.z, up.xyz.z, forward.xyz.z, 0,
                   0, 0, 0, 1);
}

inline void CameraBasisFromQuaternion(const Quaternion& q,
                                      vec3f& right,
                                      vec3f& up,
                                      vec3f& forward) {
  Transform basis = q.ToTransform();
  right = unit_vector(basis.u());
  up = unit_vector(basis.v());
  forward = unit_vector(basis.w());
}

inline CameraMotionFrame InterpolateCameraMotionFrame(
    Float t,
    const point3f& start_origin,
    const point3f& start_lookat,
    const vec3f& start_up,
    Float start_focal,
    const point3f& end_origin,
    const point3f& end_lookat,
    const vec3f& end_up,
    Float end_focal) {
  t = clamp(t, static_cast<Float>(0), static_cast<Float>(1));
  vec3f start_forward, start_right, start_camera_up;
  vec3f end_forward, end_right, end_camera_up;
  BuildPBRTCameraFrameFromLookAt(start_origin, start_lookat, start_up,
                                 start_forward, start_right, start_camera_up);
  BuildPBRTCameraFrameFromLookAt(end_origin, end_lookat, end_up,
                                 end_forward, end_right, end_camera_up);
  Quaternion start_orientation(CameraBasisMatrix(start_right, start_camera_up,
                                                 start_forward));
  Quaternion end_orientation(CameraBasisMatrix(end_right, end_camera_up,
                                               end_forward));
  if(dot(start_orientation, end_orientation) < 0) {
    end_orientation = -end_orientation;
  }
  Quaternion orientation = Slerp(t, start_orientation, end_orientation);

  CameraMotionFrame frame;
  frame.origin = lerp(t, start_origin, end_origin);
  frame.focal = lerp(t, start_focal, end_focal);
  if(!std::isfinite(frame.focal) || frame.focal <= static_cast<Float>(0)) {
    frame.focal = static_cast<Float>(1);
  }
  CameraBasisFromQuaternion(orientation, frame.right, frame.up, frame.forward);
  return frame;
}
} // namespace

camera::camera(point3f lookfrom, point3f _lookat, vec3f _vup, Float vfov, 
               Float _aspect, Float aperture, Float _focus_dist,
               Float t0, Float t1, Float _iso) {
  time0 = t0;
  time1 = t1;
  aspect = _aspect;
  scene_camera_aspect = _aspect;
  fov = vfov;
  start_fov = fov;
  lens_radius = aperture / 2;
  start_lens_radius = lens_radius;
  Float theta = vfov * static_cast<Float>(M_PI)/180;
  half_height = tan(theta/2);
  half_width = aspect * half_height;
  origin = lookfrom;
  start_origin = origin;
  lookat = _lookat;
  start_lookat = lookat;
  vup = _vup;
  start_vup = vup;
  focus_dist = _focus_dist;
  start_focus_dist = focus_dist;
  BuildPBRTCameraFrameFromLookAt(origin, lookat, vup, w, u, v);
  RecomputePerspectiveScreen(*this);
  camera_motion_blur = false;
  camera_motion_blur_has_range = false;
  iso = _iso;
}

Ray camera::get_ray(Float s, Float t, point3f u3, Float u1) {
  if (scene_camera_track) {
    Float ray_time = sample_ray_time(time0, time1, sample_motion_time(u1));
    double scene_time = scene_camera_time->epoch + (double(ray_time)-double(scene_camera_time->ray_anchor));
    return scene_camera_track->SampleRay(scene_time, ray_time, s, t, u3, aspect, iso, camera_flip_x);
  }
  s = film_x(s);
  Float motion_time = sample_motion_time(u1);
  const Float ray_time = sample_ray_time(time0, time1, motion_time);
  if(camera_motion_blur && camera_motion_blur_has_range) {
    CameraMotionFrame frame = InterpolateCameraMotionFrame(
      motion_time,
      camera_motion_start_origin,
      camera_motion_start_lookat,
      camera_motion_start_up,
      camera_motion_start_focal,
      camera_motion_end_origin,
      camera_motion_end_lookat,
      camera_motion_end_up,
      camera_motion_end_focal
    );
    point3f rd = lens_radius * u3;
    vec3f offset = frame.right * rd.xyz.x + frame.up * rd.xyz.y;
    point3f motion_lower_left = frame.origin -
      half_width * frame.focal * frame.right -
      half_height * frame.focal * frame.up +
      frame.focal * frame.forward;
    vec3f motion_horizontal = 2.0f * half_width * frame.focal * frame.right;
    vec3f motion_vertical = 2.0f * half_height * frame.focal * frame.up;
    return(Ray(frame.origin + offset,
               motion_lower_left + s * motion_horizontal +
                 t * motion_vertical - frame.origin - offset,
               ray_time));
  }
  point3f rd = lens_radius * u3;
  vec3f offset = u * rd.xyz.x + v * rd.xyz.y;
  return(Ray(origin + offset, lower_left_corner + s * horizontal + t * vertical - origin - offset, ray_time));
}

void camera::update_position(vec3f delta, bool update_uvw, bool update_focal) {
  Float orbit_distance = (origin - lookat).length();
  origin += delta;
  if(update_uvw) {
    if(update_focal) {
      vec3f from_lookat = origin - lookat;
      if(from_lookat.length() > 0) {
        origin = lookat + unit_vector(from_lookat) * orbit_distance;
      }
    } else {
      focus_dist = (origin - lookat).length();
    }
    BuildPBRTCameraFrameFromLookAt(origin, lookat, vup, w, u, v);
  }
  RecomputePerspectiveScreen(*this);
  if(w.length() == 0 && u.length() == 0) {
    reset();
  } 
}

void camera::update_fov(Float delta_fov) {
  fov += delta_fov;
  fov = std::fmax(std::fmin(fov,179.9f),0.1f);
  Float theta = fov * static_cast<Float>(M_PI)/180;
  half_height = tan(theta/2);
  half_width = aspect * half_height;
  RecomputePerspectiveScreen(*this);
}

void camera::update_aperture(Float delta_aperture) {
  lens_radius += delta_aperture / 2;
  lens_radius = std::fmax(lens_radius,0);
}

void camera::update_focal_distance(Float delta_focus) {
  focus_dist += delta_focus;
  focus_dist = std::fmax(0.001,focus_dist);
  RecomputePerspectiveScreen(*this);
}

void camera::update_look_direction(vec3f dir) {
  BuildPBRTCameraFrame(dir, vup, w, u, v);
  RecomputePerspectiveScreen(*this);
  if(w.length() == 0 && u.length() == 0) {
    reset();
  } 
}

void camera::update_lookat(point3f point) {
  lookat = point;
  BuildPBRTCameraFrameFromLookAt(origin, lookat, vup, w, u, v);
  RecomputePerspectiveScreen(*this);
  if(w.length() == 0 && u.length() == 0) {
    reset();
  } 
}

void camera::update_up(vec3f up) {
  if(up.length() > 0) {
    vup = up;
  }
  vec3f forward = w;
  lookat = origin + focus_dist * forward;
  BuildPBRTCameraFrame(forward, vup, w, u, v);
  RecomputePerspectiveScreen(*this);
}

void camera::rotate_up(Float angle_degrees) {
  vec3f forward = w;
  vup = unit_vector(Rotate(angle_degrees, forward)(v));
  lookat = origin + focus_dist * forward;
  BuildPBRTCameraFrame(forward, vup, w, u, v);
  RecomputePerspectiveScreen(*this);
}

void camera::rotate_forward(Float angle_degrees) {
  Transform rotate = Rotate(angle_degrees, u);
  vec3f new_forward = unit_vector(rotate(w));
  vup = unit_vector(rotate(v));
  lookat = origin + focus_dist * new_forward;
  BuildPBRTCameraFrameFromLookAt(origin, lookat, vup, w, u, v);
  RecomputePerspectiveScreen(*this);
}

void camera::update_position_absolute(point3f point) {
  origin = point;
  BuildPBRTCameraFrameFromLookAt(origin, lookat, vup, w, u, v);
  RecomputePerspectiveScreen(*this);
  if(w.length() == 0 && u.length() == 0) {
    reset();
  } 
}

void camera::update_ortho_absolute(vec2f o_size) {
}

void camera::update_aperture_absolute(Float aperture) {
  lens_radius = aperture / 2;
}

void camera::update_focal_absolute(Float focal_length) {
  focus_dist = focal_length;
  RecomputePerspectiveScreen(*this);
  if(w.length() == 0 && u.length() == 0) {
    reset();
  } 
}

void camera::update_fov_absolute(Float fov_new) {
  fov = fov_new;
  fov = std::fmax(std::fmin(fov,179.9f),0.1f);
  Float theta = fov * static_cast<Float>(M_PI)/180;
  half_height = tan(theta/2);
  half_width = aspect * half_height;
  RecomputePerspectiveScreen(*this);
}

void camera::set_camera_motion_blur(bool enabled) {
  camera_motion_blur = enabled;
}

void camera::set_camera_motion_blur_range(point3f start_origin,
                                          point3f start_lookat,
                                          vec3f start_up,
                                          Float start_focal,
                                          point3f end_origin,
                                          point3f end_lookat,
                                          vec3f end_up,
                                          Float end_focal) {
  camera_motion_start_origin = start_origin;
  camera_motion_start_lookat = start_lookat;
  camera_motion_start_up = start_up;
  camera_motion_start_focal = start_focal;
  camera_motion_end_origin = end_origin;
  camera_motion_end_lookat = end_lookat;
  camera_motion_end_up = end_up;
  camera_motion_end_focal = end_focal;
  camera_motion_blur_has_range = true;
}



void camera::reset() {
  origin = start_origin;
  lookat = start_lookat;
  focus_dist = start_focus_dist;
  fov = start_fov;
  Float theta = start_fov * static_cast<Float>(M_PI)/180;
  half_height = tan(theta/2);
  half_width = aspect * half_height;
  lens_radius = start_lens_radius;
  vup = start_vup;
  camera_motion_blur_has_range = false;
  BuildPBRTCameraFrameFromLookAt(origin, lookat, vup, w, u, v);
  RecomputePerspectiveScreen(*this);
}


ortho_camera::ortho_camera(point3f lookfrom, point3f _lookat, vec3f _vup, 
             Float _cam_width, Float _cam_height, 
             Float t0, Float t1, Float _iso) {
  time0 = t0;
  time1 = t1;
  origin = lookfrom;
  start_origin = origin;
  cam_width = _cam_width;
  cam_height = _cam_height;
  start_cam_width= cam_width;
  start_cam_height= cam_height;
  lookat = _lookat;
  start_lookat = lookat;
  vup = _vup;
  start_vup = vup;
  focus_dist = (lookfrom-lookat).length();
  BuildPBRTCameraFrameFromLookAt(origin, lookat, vup, w, u, v);
  RecomputeOrthoScreen(*this);
  initial_ratio = cam_width / cam_height;
  camera_motion_blur = false;
  camera_motion_blur_has_range = false;
  iso = _iso;
}

Ray ortho_camera::get_ray(Float s, Float t, point3f u3, Float u) {
  if (scene_camera_track) {
    Float ray_time = sample_ray_time(time0, time1, sample_motion_time(u));
    double scene_time = scene_camera_time->epoch + (double(ray_time)-double(scene_camera_time->ray_anchor));
    return scene_camera_track->SampleRay(scene_time, ray_time, s, t, u3, scene_camera_aspect, iso, camera_flip_x);
  }
  s = film_x(s);
  Float motion_time = sample_motion_time(u);
  const Float ray_time = sample_ray_time(time0, time1, motion_time);
  if(camera_motion_blur && camera_motion_blur_has_range) {
    CameraMotionFrame frame = InterpolateCameraMotionFrame(
      motion_time,
      camera_motion_start_origin,
      camera_motion_start_lookat,
      camera_motion_start_up,
      camera_motion_start_focal,
      camera_motion_end_origin,
      camera_motion_end_lookat,
      camera_motion_end_up,
      camera_motion_end_focal
    );
    point3f motion_lower_left = frame.origin -
      cam_width / 2 * frame.right - cam_height / 2 * frame.up;
    vec3f motion_horizontal = cam_width * frame.right;
    vec3f motion_vertical = cam_height * frame.up;
    return(Ray(motion_lower_left + s * motion_horizontal +
                 t * motion_vertical,
               frame.forward,
               ray_time));
  }
  return(Ray(lower_left_corner + s * horizontal + t * vertical, w, ray_time));
}

void ortho_camera::update_position(vec3f delta, bool update_uvw, bool update_focal) {
  origin += delta;
  if(update_uvw) {
    if(update_focal) {
      vec3f from_lookat = origin - lookat;
      if(from_lookat.length() > 0) {
        origin = lookat + unit_vector(from_lookat) * focus_dist;
      }
    } 
    BuildPBRTCameraFrameFromLookAt(origin, lookat, vup, w, u, v);
  }
  focus_dist = (origin - lookat).length();
  RecomputeOrthoScreen(*this);
  if(w.length() == 0 && u.length() == 0) {
    reset();
  } 
}

void ortho_camera::update_fov(Float delta_fov) {
  cam_width += delta_fov * initial_ratio;
  cam_height += delta_fov;
  cam_width = std::fmax(cam_width,0.001);
  cam_height = std::fmax(cam_height,0.001);
  
  RecomputeOrthoScreen(*this);
}

void ortho_camera::update_aperture(Float delta_aperture) {
  Rprintf("Cannot change aperture while using an orthographic camera.\n");
}

void ortho_camera::update_focal_distance(Float delta_focus) {
  Rprintf("Cannot change focal distance while using an orthographic camera.\n");
}

void ortho_camera::update_look_direction(vec3f dir) {
  BuildPBRTCameraFrame(dir, vup, w, u, v);
  RecomputeOrthoScreen(*this);
  if(w.length() == 0 && u.length() == 0) {
    reset();
  } 
}

void ortho_camera::update_lookat(point3f point) {
  lookat = point;
  focus_dist = (origin-lookat).length();
  BuildPBRTCameraFrameFromLookAt(origin, lookat, vup, w, u, v);
  RecomputeOrthoScreen(*this);
}

void ortho_camera::update_up(vec3f up) {
  if(up.length() > 0) {
    vup = up;
  }
  vec3f forward = w;
  Float dist = focus_dist > 0 ? focus_dist : static_cast<Float>(1);
  lookat = origin + dist * forward;
  BuildPBRTCameraFrame(forward, vup, w, u, v);
  RecomputeOrthoScreen(*this);
}

void ortho_camera::rotate_up(Float angle_degrees) {
  vec3f forward = w;
  vup = unit_vector(Rotate(angle_degrees, forward)(v));
  Float dist = focus_dist > 0 ? focus_dist : static_cast<Float>(1);
  lookat = origin + dist * forward;
  BuildPBRTCameraFrame(forward, vup, w, u, v);
  RecomputeOrthoScreen(*this);
}

void ortho_camera::rotate_forward(Float angle_degrees) {
  Transform rotate = Rotate(angle_degrees, u);
  vec3f new_forward = unit_vector(rotate(w));
  vup = unit_vector(rotate(v));
  Float dist = focus_dist > 0 ? focus_dist : static_cast<Float>(1);
  lookat = origin + dist * new_forward;
  BuildPBRTCameraFrameFromLookAt(origin, lookat, vup, w, u, v);
  RecomputeOrthoScreen(*this);
}

void ortho_camera::update_position_absolute(point3f point) {
  origin = point;
  BuildPBRTCameraFrameFromLookAt(origin, lookat, vup, w, u, v);
  RecomputeOrthoScreen(*this);
  if(w.length() == 0 && u.length() == 0) {
    reset();
  } 
}

void ortho_camera::update_ortho_absolute(vec2f o_size) {
  cam_width = std::fmax(o_size.xy.x,0.001);
  cam_height = std::fmax(o_size.xy.y,0.001);
  
  RecomputeOrthoScreen(*this);
}

void ortho_camera::update_aperture_absolute(Float aperture) {
}

void ortho_camera::update_focal_absolute(Float focal_length) {
  focus_dist = focal_length;
}

void ortho_camera::update_fov_absolute(Float fov_new) {
}

void ortho_camera::set_camera_motion_blur(bool enabled) {
  camera_motion_blur = enabled;
}

void ortho_camera::set_camera_motion_blur_range(point3f start_origin,
                                                point3f start_lookat,
                                                vec3f start_up,
                                                Float start_focal,
                                                point3f end_origin,
                                                point3f end_lookat,
                                                vec3f end_up,
                                                Float end_focal) {
  camera_motion_start_origin = start_origin;
  camera_motion_start_lookat = start_lookat;
  camera_motion_start_up = start_up;
  camera_motion_start_focal = start_focal;
  camera_motion_end_origin = end_origin;
  camera_motion_end_lookat = end_lookat;
  camera_motion_end_up = end_up;
  camera_motion_end_focal = end_focal;
  camera_motion_blur_has_range = true;
}



void ortho_camera::reset() {
  origin = start_origin;
  lookat = start_lookat;
  cam_width = start_cam_width;
  cam_height = start_cam_height;
  vup = start_vup;
  camera_motion_blur_has_range = false;
  BuildPBRTCameraFrameFromLookAt(origin, lookat, vup, w, u, v);
  RecomputeOrthoScreen(*this);
}


environment_camera::environment_camera(point3f lookfrom, point3f lookat, vec3f _vup, 
                   Float t0, Float t1, Float _iso) {
  time0 = t0;
  time1 = t1;
  origin = lookfrom;
  start_origin = lookfrom;
  this->lookat = lookat;
  start_lookat = lookat;
  vup = _vup;
  start_vup = vup;
  BuildPBRTCameraFrameFromLookAt(origin, this->lookat, vup, w, u, v);
  uvw = onb(u, v, w);
  camera_motion_blur = false;
  camera_motion_blur_has_range = false;
  iso = _iso;
}


Ray environment_camera::get_ray(Float s, Float t, point3f u3, Float u1) {
  if (scene_camera_track) {
    Float ray_time = sample_ray_time(time0, time1, sample_motion_time(u1));
    double scene_time = scene_camera_time->epoch + (double(ray_time)-double(scene_camera_time->ray_anchor));
    return scene_camera_track->SampleRay(scene_time, ray_time, s, t, u3, scene_camera_aspect, iso, camera_flip_x);
  }
  s = film_x(s);
  Float motion_time = sample_motion_time(u1);
  const Float ray_time = sample_ray_time(time0, time1, motion_time);
  point3f ray_origin = origin;
  onb ray_uvw = uvw;
  if(camera_motion_blur && camera_motion_blur_has_range) {
    CameraMotionFrame frame = InterpolateCameraMotionFrame(
      motion_time,
      camera_motion_start_origin,
      camera_motion_start_lookat,
      camera_motion_start_up,
      camera_motion_start_focal,
      camera_motion_end_origin,
      camera_motion_end_lookat,
      camera_motion_end_up,
      camera_motion_end_focal
    );
    ray_origin = frame.origin;
    ray_uvw = onb(frame.right, frame.up, frame.forward);
  }
  Float theta = static_cast<Float>(M_PI) * (1 - t);
  Float phi = static_cast<Float>(M_PI) + 2 * static_cast<Float>(M_PI) * s;
  vec3f dir(std::sin(theta) * std::sin(phi), 
            std::cos(theta),
            std::sin(theta) * std::cos(phi));
  dir = ray_uvw.local_to_world(dir);
  return(Ray(ray_origin, dir, ray_time));
}

void environment_camera::update_position(vec3f delta, bool update_uvw, bool update_focal) {
  Float focus_dist = (origin - lookat).length();
  origin += delta;
  if(update_uvw) {
    if(update_focal) {
      vec3f from_lookat = origin - lookat;
      if(from_lookat.length() > 0) {
        origin = lookat + unit_vector(from_lookat) * focus_dist;
      }
    } else {
      focus_dist = (origin - lookat).length();
    }
    BuildPBRTCameraFrameFromLookAt(origin, lookat, vup, w, u, v);
    uvw = onb(u, v, w);
  }
  if(w.length() == 0 && u.length() == 0) {
    reset();
  } 
}

void environment_camera::update_fov(Float delta_fov) {
  Rprintf("Cannot change FOV while using an environment camera.\n");
}

void environment_camera::update_aperture(Float delta_aperture) {
  Rprintf("Cannot change aperture while using an environment camera.\n");
}

void environment_camera::update_focal_distance(Float delta_focus) {
  Rprintf("Cannot change focal distance while using an environment camera.\n");
}

void environment_camera::update_look_direction(vec3f dir) {
  BuildPBRTCameraFrame(dir, vup, w, u, v);
  uvw = onb(u, v, w);
}

void environment_camera::update_lookat(point3f point) {
  lookat = point;
  BuildPBRTCameraFrameFromLookAt(origin, lookat, vup, w, u, v);
  uvw = onb(u, v, w);
}

void environment_camera::update_up(vec3f up) {
  if(up.length() > 0) {
    vup = up;
  }
  vec3f forward = w;
  Float dist = (origin - lookat).length();
  if(dist <= 0) {
    dist = static_cast<Float>(1);
  }
  lookat = origin + dist * forward;
  BuildPBRTCameraFrame(forward, vup, w, u, v);
  uvw = onb(u, v, w);
}

void environment_camera::rotate_up(Float angle_degrees) {
  vec3f forward = w;
  vup = unit_vector(Rotate(angle_degrees, forward)(v));
  Float dist = (origin - lookat).length();
  if(dist <= 0) {
    dist = static_cast<Float>(1);
  }
  lookat = origin + dist * forward;
  BuildPBRTCameraFrame(forward, vup, w, u, v);
  uvw = onb(u, v, w);
}

void environment_camera::rotate_forward(Float angle_degrees) {
  Transform rotate = Rotate(angle_degrees, u);
  vec3f new_forward = unit_vector(rotate(w));
  vup = unit_vector(rotate(v));
  Float dist = (origin - lookat).length();
  if(dist <= 0) {
    dist = static_cast<Float>(1);
  }
  lookat = origin + dist * new_forward;
  BuildPBRTCameraFrameFromLookAt(origin, lookat, vup, w, u, v);
  uvw = onb(u, v, w);
}

void environment_camera::update_position_absolute(point3f point) {
  origin = point;
  BuildPBRTCameraFrameFromLookAt(origin, lookat, vup, w, u, v);
  uvw = onb(u, v, w);
  if(w.length() == 0 && u.length() == 0) {
    reset();
  } 
}

void environment_camera::update_ortho_absolute(vec2f o_size) {
}

void environment_camera::update_aperture_absolute(Float aperture) {
}

void environment_camera::update_focal_absolute(Float focal_length) {
}

void environment_camera::update_fov_absolute(Float fov_new) {
}

void environment_camera::set_camera_motion_blur(bool enabled) {
  camera_motion_blur = enabled;
}

void environment_camera::set_camera_motion_blur_range(point3f start_origin,
                                                      point3f start_lookat,
                                                      vec3f start_up,
                                                      Float start_focal,
                                                      point3f end_origin,
                                                      point3f end_lookat,
                                                      vec3f end_up,
                                                      Float end_focal) {
  camera_motion_start_origin = start_origin;
  camera_motion_start_lookat = start_lookat;
  camera_motion_start_up = start_up;
  camera_motion_start_focal = start_focal;
  camera_motion_end_origin = end_origin;
  camera_motion_end_lookat = end_lookat;
  camera_motion_end_up = end_up;
  camera_motion_end_focal = end_focal;
  camera_motion_blur_has_range = true;
}

vec3f environment_camera::get_w() {return(w);}
vec3f environment_camera::get_u() {return(u);}
vec3f environment_camera::get_v() {return(v);}

void environment_camera::reset() {
  origin = start_origin;
  lookat = start_lookat;
  vup = start_vup;
  camera_motion_blur_has_range = false;
  BuildPBRTCameraFrameFromLookAt(origin, lookat, vup, w, u, v);
  uvw = onb(u, v, w);
}

#ifdef NOT_CRAN
context("Camera basis follows PBRT LookAt convention") {
  test_that("Canonical lookfrom/lookat/up yields +X right and +Z forward") {
    camera cam(point3f(0, 0, -10), point3f(0, 0, 0), vec3f(0, 1, 0),
               60.f, 1.f, 0.f, 10.f, 0.f, 1.f, 1.f);

    vec3f forward = cam.get_w();
    vec3f right = cam.get_u();
    vec3f up = cam.get_v();

    expect_true(forward.xyz.x == Approx(0.f));
    expect_true(forward.xyz.y == Approx(0.f));
    expect_true(forward.xyz.z == Approx(1.f));

    expect_true(right.xyz.x == Approx(1.f));
    expect_true(right.xyz.y == Approx(0.f));
    expect_true(right.xyz.z == Approx(0.f));
    expect_true(right.xyz.x > 0.f);

    expect_true(up.xyz.x == Approx(0.f));
    expect_true(up.xyz.y == Approx(1.f));
    expect_true(up.xyz.z == Approx(0.f));
  }
}
#endif

RealisticCamera::RealisticCamera(const AnimatedTransform &CameraToWorld,
                                 Float shutterOpen, Float shutterClose, 
                                 Float apertureDiameter, 
                                 Float cam_width, Float cam_height,
                                 Float _focusDistance,
                                 bool simpleWeighting,
                                 std::vector<Float> &lensData,
                                 Float film_size, Float camera_scale,
                                 Float _iso,
                                 vec3f _camera_up, Transform _CamTransform, 
                                 point3f _lookat, std::shared_ptr<const PolynomialLens> profile,
                                 bool preparePupils)
  : polynomial(std::move(profile)), CameraToWorld(CameraToWorld),
    shutterOpen(shutterOpen), shutterClose(shutterClose), 
    simpleWeighting(simpleWeighting), cam_width(cam_width), cam_height(cam_height),
    diag(film_size * camera_scale), iso(_iso), camera_up(_camera_up),
    start_camera_up(_camera_up), CamTransform(_CamTransform),
    authored_aperture(apertureDiameter), start_aperture(apertureDiameter), focusDistance(_focusDistance), start_focusDistance(_focusDistance), start_lookat(_lookat),
    lookat(_lookat) {
  lens_source = std::make_shared<const LensSource>(LensSource{lensData, film_size, camera_scale});
  CameraMovement = Transform(Matrix4x4(1,0,0,0,
                                       0,1,0,0,
                                       0,0,1,0,
                                       0,0,0,1));
  camera_motion_blur = false;
  camera_motion_blur_has_range = false;
  
  if(lensData.size() == 0) {
    init = false;
  } else {
    init = true;
  }

  if(init) {
    if (polynomial && polynomial->HasAnalyticPupil()) {
      for (const auto &mount : polynomial->stack)
        if (mount.axis) throw std::runtime_error("An anamorphic converter requires a glass objective.");
      // The single descriptor row carries the focal length and full pupil diameter.
      const Float radius = .0005 * camera_scale * std::min(apertureDiameter, lensData[3]);
      min_aperture = radius;
      elementInterfaces.push_back({0, FocusThickLens(focusDistance), 0, radius});
      return;
    }
    for (int i = 0; i < (int)lensData.size(); i += 4) {
      if (lensData[i] == 0) {
        if (apertureDiameter > lensData[i + 3]) {
          Rcpp::Rcout << "Specified aperture diameter is greater than maximum possible.  Clamping it.\n";
        } else {
          lensData[i + 3] = apertureDiameter;
        }
      }
      elementInterfaces.push_back(LensElementInterface(
      {lensData[i] * (Float).001 * camera_scale, lensData[i + 1] * (Float).001 * camera_scale,
       lensData[i + 2], lensData[i + 3] * Float(.001) / Float(2.) * camera_scale}));
    }
    min_aperture = elementInterfaces[0].apertureRadius;
    for(unsigned int i = 1; i < elementInterfaces.size(); i++) {
      min_aperture = elementInterfaces[i].apertureRadius < min_aperture ? elementInterfaces[i].apertureRadius : min_aperture;
    }
    elementInterfaces.back().thickness = FocusThickLens(focusDistance);
    FocusGlass();
    
// #ifdef REALDEBUG
//     std::ofstream myfile;
//     myfile.open("cam_info_debug.txt", std::ios::app | std::ios::out);
//     
//     for (int i = 0; i < elementInterfaces.size(); i++) {
//       const LensElementInterface &element = elementInterfaces[i];
//       myfile      << element.curvatureRadius << "\t"
//                   << element.thickness <<  "\t" 
//                   << element.eta << "\t"
//                   << element.apertureRadius*2 <<"\n";
//     }
//     myfile.close();
//     
// #endif
    // Compute exit pupil bounds at sampled points on the film
    if (!preparePupils) return;
    if (polynomial) {
      PreparePolynomialStop();
      PreparePolynomialPupils();
      return;
    }
    int nSamples = 64;
    exitPupilBounds.resize(nSamples);
    // ParallelFor([&](int i) {
    for(int i = 0; i < nSamples; i++) {
      Float r0 = (Float)i / nSamples * diag / 2;
      Float r1 = (Float)(i + 1) / nSamples * diag / 2;
      exitPupilBounds[i] = BoundExitPupil(r0, r1);
    }
  }
  // }, nSamples);
  
  // if (simpleWeighting) {
  //   Warning("\"simpleweighting\" option with RealisticCamera no longer "
  //             "necessarily matches regular camera images. Further, pixel "
  //             "values will vary a bit depending on the aperture size. See "
  //             "this discussion for details: "
  //             "https://github.com/mmp/pbrt-v3/issues/162#issuecomment-348625837");
  // }
}

Float RealisticCamera::FocusDistance(Float filmDistance) {
  // Find offset ray from film center through lens
  Bounds2f bounds = BoundExitPupil(0, min_aperture/10);
  
  const std::array<Float, 3> scaleFactors = {0.1f, 0.01f, 0.001f};
  Float lu = 0.0f;
  
  Ray ray2;
  
  // Try some different and decreasing scaling factor to find focus ray
  // more quickly when `aperturediameter` is too small.
  // (e.g. 2 [mm] for `aperturediameter` with wide.22mm.dat),
  bool foundFocusRay = false;
  for (Float scale : scaleFactors) {
    lu = scale * bounds.pMax[0];
    if (TraceLensesFromFilm(Ray(point3f(0, 0, LensRearZ() - filmDistance),
                                vec3f(lu, 0, filmDistance)),
                                &ray2)) {
      foundFocusRay = true;
      break;
    }
  }
  
  if (!foundFocusRay) {
    Rcpp::Rcout << "Focus ray at lens pos(" << lu << ",0) didn't make it through the lenses at distance " <<  filmDistance << "\n";
    return Infinity;
  }
  
  // Compute distance _zFocus_ where ray intersects the principal axis
  Float tFocus = -ray2.origin().xyz.x / ray2.direction().xyz.x;
  Float zFocus = ray2(tFocus).xyz.z;
  if (zFocus < 0) zFocus = Infinity;
  return zFocus;
}

Float RealisticCamera::FocusBinarySearch(Float focusDistance) {
  Float filmDistanceLower, filmDistanceUpper;
  // Find _filmDistanceLower_, _filmDistanceUpper_ that bound focus distance
  filmDistanceLower = filmDistanceUpper = FocusThickLens(focusDistance);
  while (FocusDistance(filmDistanceLower) > focusDistance)
    filmDistanceLower *= 1.005f;
  while (FocusDistance(filmDistanceUpper) < focusDistance)
    filmDistanceUpper /= 1.005f;
  
  // Do binary search on film distances to focus
  for (int i = 0; i < 20; ++i) {
    Float fmid = 0.5f * (filmDistanceLower + filmDistanceUpper);
    Float midFocus = FocusDistance(fmid);
    if (midFocus < focusDistance)
      filmDistanceLower = fmid;
    else
      filmDistanceUpper = fmid;
  }
  return 0.5f * (filmDistanceLower + filmDistanceUpper);
}

inline bool Refract(const vec3f &wi, normal3f &n, Float eta, vec3f *wt) {
  Float cosTheta_i = dot(n, wi);
  // Potentially flip interface orientation for Snell's law
  if (cosTheta_i < 0) {
    eta = 1 / eta;
    cosTheta_i = -cosTheta_i;
    n = -n;
  }
  
  // Compute $\cos\,\theta_\roman{t}$ using Snell's law
  Float sin2Theta_i = std::max<Float>(0, 1 - Sqr(cosTheta_i));
  Float sin2Theta_t = sin2Theta_i / Sqr(eta);
  // Handle total internal reflection case
  if (sin2Theta_t >= 1)
    return false;
  
  Float cosTheta_t = SafeSqrt(1 - sin2Theta_t);
  
  *wt = -wi / eta + (cosTheta_i / eta - cosTheta_t) * vec3f(n.xyz.x,n.xyz.y,n.xyz.z);
  return(true);
}


inline bool Quadratic(Float A, Float B, Float C, Float *t0, Float *t1) {
  if (A == 0) {
    if (B == 0) {
      return false;
    }
    *t0 = *t1 = -C / B;
    return true;
  }
  // Find quadratic discriminant
  Float discrim = DifferenceOfProducts(B, B, 4*A, C);
  if (discrim < 0.) return false;
  Float rootDiscrim = std::sqrt(discrim);
  
  // Compute quadratic _t_ values
  Float q;
  if ((float)B < 0) {
    q = -.5 * (B - rootDiscrim);
  } else {
    q = -.5 * (B + rootDiscrim);
  }
  *t0 = q / A;
  *t1 = C / q;
  if ((float)*t0 > (float)*t1) {
    std::swap(*t0, *t1);
  }
  return true;
}


bool RealisticCamera::IntersectSphericalElement(Float radius,Float zCenter, 
                                                const Ray &ray2, Float *t, normal3f *n) {
  const vec3f& rd = ray2.direction();
  const point3f& ro = ray2.origin();
  
  point3f o = ro - vec3f(0, 0, zCenter);
  Float A = rd.xyz.x*rd.xyz.x + rd.xyz.y*rd.xyz.y + rd.xyz.z*rd.xyz.z;
  Float B = 2 * (rd.xyz.x*o.xyz.x + rd.xyz.y*o.xyz.y + rd.xyz.z*o.xyz.z);
  Float C = o.xyz.x*o.xyz.x + o.xyz.y*o.xyz.y + o.xyz.z*o.xyz.z - radius*radius;
  Float t0, t1;
  if (!Quadratic(A, B, C, &t0, &t1)) {
    return false;
  }
  bool useCloserT = (rd.xyz.z > 0) ^ (radius < 0);
  *t = useCloserT ? std::fmin(t0, t1) : std::fmax(t0, t1);
  if (*t < 0) {
    return false;
  }
  *n = Faceforward(unit_vector(convert_to_normal3(o + *t * rd)), -rd);
  return true;
}

bool RealisticCamera::TraceLensesFromScene(const Ray &rCamera,
                                           Ray* rOut) const {
  Float elementZ = -LensFrontZ();
  // Transform _rCamera_ from camera to lens system space
  
  static const Transform CameraToLens = Scale(1, 1, -1);
  Ray rLens = CameraToLens(rCamera);
  for (size_t i = 0; i < elementInterfaces.size(); ++i) {
    const LensElementInterface &element = elementInterfaces[i];
    // Compute intersection of ray with lens element
    Float t;
    normal3f n;
    bool isStop = (element.curvatureRadius == 0);
    if (isStop) {
      t = (elementZ - rLens.origin().xyz.z) / rLens.direction().xyz.z;
      
      //Debug
    } else {
      Float radius = element.curvatureRadius;
      Float zCenter = elementZ + element.curvatureRadius;

      if (!IntersectSphericalElement(radius, zCenter, rLens, &t, &n)) {
        return false;
      }
    }
    // Test intersection point against element aperture
    point3f pHit = rLens(t);
    Float r2 = pHit.xyz.x * pHit.xyz.x + pHit.xyz.y * pHit.xyz.y;
    if (r2 > element.apertureRadius * element.apertureRadius) {
      return false;
    }

    rLens.o = pHit;
    
    // Update ray path for from-scene element interface interaction
    if (!isStop) {
      vec3f wt;
      Float etaI = (i == 0 || elementInterfaces[i - 1].eta == 0)
        ? 1
      : elementInterfaces[i - 1].eta;
      Float etaT =
        (elementInterfaces[i].eta != 0) ? elementInterfaces[i].eta : 1;
      if (!Refract(unit_vector(-rLens.direction()), n, etaT / etaI, &wt)) {
        return false;
      }
      rLens = rLens.WithDirection(wt);
    }
    elementZ += element.thickness;
  }
  // Transform _rLens_ from lens system space back to camera space
  if (rOut) {
    static const Transform LensToCamera = Scale(1, 1, -1);
    *rOut = LensToCamera(rLens);
  }
  
  return true;
}

bool RealisticCamera::TraceLensesFromFilm(const Ray &rCamera, Ray *rOut) const {
  LensProbe probe;
  return TraceFilm<false>(rCamera, rOut, &probe);
}

template<bool measure>
bool RealisticCamera::TraceFilm(const Ray &rCamera, Ray *rOut, LensProbe *probe) const {
  Float elementZ = 0;
  // Transform _rCamera_ from camera to lens system space
  static const Transform CameraToLens = Scale(1, 1, -1);
  Ray rLens = CameraToLens(rCamera);
  
  for (int i = elementInterfaces.size() - 1; i >= 0; --i) {
    const LensElementInterface &element = elementInterfaces[i];
    // Update ray from film accounting for interaction with _element_
    elementZ -= element.thickness;
    
    // Compute intersection of ray with lens element
    Float t ;
    normal3f n;
    bool isStop = (element.curvatureRadius == 0);
    if (isStop) {
      // The refracted ray computed in the previous lens element
      // interface may be pointed towards film plane(+z) in some
      // extreme situations; in such cases, 't' becomes negative.
      if (rLens.direction().xyz.z >= 0.0) {
        return false;
      }
      t = (elementZ - rLens.origin().xyz.z) / rLens.direction().xyz.z;
    } else {
      Float radius = element.curvatureRadius;
      Float zCenter = elementZ + element.curvatureRadius;
      if (!IntersectSphericalElement(radius, zCenter, rLens, &t, &n)) {
        return false;
      }
    }
    
    // Test intersection point against element aperture
    point3f pHit = rLens(t);
    
    Float r2 = pHit.xyz.x * pHit.xyz.x + pHit.xyz.y * pHit.xyz.y;
    if constexpr (measure) {
      if (isStop) {
        probe->stop = point2f(pHit[0], pHit[1]);
        if (probe->stopOnly) return true;
      }
      if (!probe->stopOnly && element.apertureRadius > 0)
        probe->clearance = std::min(probe->clearance, 1 - r2 / Sqr(element.apertureRadius));
    }
    if ((!measure || !probe->stopOnly) && r2 > element.apertureRadius * element.apertureRadius) {
      return false;
    }
    // Cardinal-point and pupil-bound probes see the unobstructed optics.
    if (!measure && probe && isStop && polynomial && polynomial->iris.Active()) {
      const auto &iris = polynomial->iris;
      Float scale = lens_source->camera_scale;
      probe->transmission *= pupil::glass_iris(iris.model,iris.pixels.data(),
        pHit[0]/scale,pHit[1]/scale,element.apertureRadius/scale,
        -rLens.d[0]/rLens.d[2],-rLens.d[1]/rLens.d[2]);
      if (!(probe->transmission > 0)) return false;
    }

    rLens.o = pHit;
    
    // Update ray path for element interface interaction
    if (!isStop) {
      vec3f w;
      Float etaI = element.eta;
      Float etaT = (i > 0 && elementInterfaces[i - 1].eta != 0)
        ? elementInterfaces[i - 1].eta
        : 1;
      if (!Refract(unit_vector(-rLens.direction()), n, etaT / etaI, &w)) {
        return false;
      }
      rLens = rLens.WithDirection(w);
    }
  }
  // Transform _rLens_ from lens system space back to camera space
  if (rOut) {
    static const Transform LensToCamera = Scale(1, 1, -1);
    *rOut = LensToCamera(rLens);
  }
  return true;
}


// The fitter in polynomial_lens.cpp observes stop crossings and clearances.
template bool RealisticCamera::TraceFilm<true>(const Ray &, Ray *, LensProbe *) const;

void RealisticCamera::ComputeCardinalPoints(const Ray &rIn,
                                            const Ray &rOut, Float *pz, Float *fz) {
  Float tf = -rOut.origin().xyz.x / rOut.direction().xyz.x;
  *fz = -rOut(tf).xyz.z;
  Float tp = (rIn.origin().xyz.x - rOut.origin().xyz.x) / rOut.direction().xyz.x;
  *pz = -rOut(tp).xyz.z;
}

//This is all working correctly (checked with PBRT)
void RealisticCamera::ComputeThickLensApproximation(Float pz[2],
                                                    Float fz[2]) const {
  Float x =  min_aperture/10;// * film->diagonal;
  Ray rScene(point3f(x, 0, LensFrontZ() + 1), vec3f(0, 0, -1));
  Ray rFilm;
  if(!TraceLensesFromScene(rScene, &rFilm)) {
    throw std::runtime_error("Unable to trace ray from scene to film for thick lens approximation. Is aperture stop extremely small?");
  }
  ComputeCardinalPoints(rScene, rFilm, &pz[0], &fz[0]);
  rFilm = Ray(point3f(x, 0, LensRearZ() - 1), vec3f(0, 0, 1));
  if(!TraceFilm<false>(rFilm, &rScene, nullptr)) {
    throw std::runtime_error("Unable to trace ray from film to scene for thick lens approximation. Is aperture stop extremely small?");
  }
  ComputeCardinalPoints(rFilm, rScene, &pz[1], &fz[1]);
}


Float RealisticCamera::FocusThickLens(Float focusDistance, bool throw_error) {
  if (polynomial && polynomial->HasAnalyticPupil()) {
    const Float f = .001 * lens_source->elements[1] * lens_source->camera_scale;
    if (focusDistance < 4*f) {
      if (throw_error) throw std::runtime_error("Thin lens focus distance must be at least four focal lengths from the film.");
      return 0;
    }
    return 2*f / (1 + std::sqrt(1 - 4*f/focusDistance));
  }
  Float pz[2], fz[2];
  ComputeThickLensApproximation(pz, fz);
  // LOG(INFO) << StringPrintf("Cardinal points: p' = %f f' = %f, p = %f f = %f.\n",
      // pz[0], fz[0], pz[1], fz[1]);
  // LOG(INFO) << StringPrintf("Effective focal length %f\n", fz[0] - pz[0]);
  // Compute translation of lens, _delta_, to focus at _focusDistance_
  Float f = fz[0] - pz[0];
  // Rcpp::Rcout << " Effective focal length " << fz[0] - pz[0] << "\n";
  Float z = -focusDistance;
  Float c = (pz[1] - z - pz[0]) * (pz[1] - z - 4 * f - pz[0]);
  if(c < 0) {
    if(throw_error) {
      throw std::runtime_error("Coefficient must be positive. It looks focusDistance is too short for a given lenses configuration");
    } else {
      return(0.f);
    }
  }
  Float delta = 0.5f * (pz[1] - z + pz[0] - std::sqrt(c));
  return elementInterfaces.back().thickness + delta;
}

namespace {
// Coordinates are unscaled mm, with the rear vertex at zero and +z toward
// the film. After a preview pick the camera aims its axis at the hit. Thus
// the selected point is at z = rear - distance, even for a shifted film.
struct FocusSetting {
  double rear, travel;
};

struct FocusSpot {
  std::vector<vec2<double>> hits;
  double square = 0;
};

// Trace the selected point, keeping the geometric aperture fixed. Integrate
// over the actual entrance pupil, including clipping by the converter. The
// same fractional radii are used for the two finite-difference evaluations.
class PointFocus {
public:
  PointFocus(std::vector<LensTrace::Surface> &glass, const LensIris &iris,
             double distance, double squeezeX, double squeezeY)
      : glass(glass), trace{glass, iris}, distance(distance), sx(squeezeX), sy(squeezeY),
        front(glass.front().z), back(glass.front().cylinder ? glass[1].z : 0) {
    bool asymmetric = iris.Active() || iris.film.nx || iris.film.ny;
    // Bare spherical glass needs only a radial integral. The two cylinder
    // orientations have identical quadrature after a quarter turn.
    int sectors = asymmetric ? 64 : glass.front().cylinder ? 16 : 1;
    double span = asymmetric ? 2 * M_PI : M_PI / 2;
    for (int i = 0; i < sectors; ++i) {
      double phi = span * (i + .5) / sectors;
      directions.push_back({std::cos(phi), std::sin(phi)});
    }
  }

  FocusSetting Solve(double rear, bool moveFilm) {
    bool cylinder = glass.front().cylinder != 0;
    // Retain a micron of air between the two flat surfaces.
    double minimum = cylinder ? .001 - (glass[2].z - glass[1].z) : 0;
    FocusSetting best{rear, 0};
    FocusSpot spot;
    if (!Measure(best, spot)) return best;

    // Fit the two physical motions to the desqueezed film hits. The step
    // exceeds the pupil-boundary precision and is small relative to a gap.
    constexpr double step = .01;
    for (int iteration = 0; iteration < 8; ++iteration) {
      FocusSpot film, gap;
      if (moveFilm && !Measure({best.rear + step, best.travel}, film)) break;
      if (cylinder && !Measure({best.rear, best.travel + step}, gap)) break;
      double ff = 0, fg = 0, gg = 0, fe = 0, ge = 0;
      for (size_t i = 0; i < spot.hits.size(); ++i) {
        auto e = spot.hits[i];
        vec2<double> f(0,0), g(0,0);
        if (moveFilm) f = (film.hits[i] - e) / step;
        if (cylinder) g = (gap.hits[i] - e) / step;
        ff += dot(f, f);
        fg += dot(f, g);
        gg += dot(g, g);
        fe += dot(f, e);
        ge += dot(g, e);
      }
      // A bare objective has only film motion. Extra converters adjust
      // their own spacing against the already focused preceding group.
      if (!moveFilm) ff = 1;
      if (!cylinder) gg = 1;
      double determinant = ff*gg - fg*fg;
      if (!(determinant > 1.e-8 * ff*gg)) break;
      double dg = (fg*fe - ff*ge) / determinant;
      if (!std::isfinite(dg)) break;
      dg = std::max(minimum - best.travel, dg);
      double df = -(fe + fg*dg) / ff;
      if (!std::isfinite(df)) break;

      // Aperture boundaries can move. Only accept an actual improvement
      // in the normalized spot, never a drop in transmitted light alone.
      bool improved = false;
      for (double scale = 1; scale >= 1./16; scale *= .5) {
        if (scale * std::max(std::abs(df), std::abs(dg)) < .0001) break;
        FocusSetting candidate{best.rear + scale*df, best.travel + scale*dg};
        FocusSpot next;
        if (Measure(candidate, next) && next.square < spot.square) {
          best = candidate;
          spot = std::move(next);
          improved = true;
          break;
        }
      }
      if (!improved) break;
    }
    SetTravel(best.travel);
    return best;
  }

private:
  void SetTravel(double travel) {
    if (!glass.front().cylinder) return;
    glass[0].z = front - travel;
    glass[1].z = back - travel;
  }

  bool Measure(FocusSetting setting, FocusSpot &spot) {
    SetTravel(setting.travel);
    const auto &face = glass.front();
    const double depth = distance - setting.rear + face.z;
    if (!(depth > 0 && setting.rear > 0)) return false;
    LensTrace::Sensor film{setting.rear, 0, 0};
    double axisX, axisY, t;
    if (!trace.Project({}, film, axisX, axisY, t)) return false;

    // Eight-point Gauss-Legendre integration in squared radius. The
    // effective clear radius is found before applying any shaped mask.
    constexpr double nodes[] = {.01985507,.10166676,.23723380,.40828268,
                                .59171732,.76276620,.89833324,.98014493};
    constexpr double weights[] = {.05061427,.11119052,.15685332,.18134189,
                                  .18134189,.15685332,.11119052,.05061427};
    int rings = trace.opening.Active() ? 24 : 8;
    spot.hits.reserve(directions.size()*rings);
    double total = 0;
    for (auto dir : directions) {
      // Aim each ray from the same finite point at the curved front face.
      // The Jacobian converts projected area to solid angle at the subject.
      double power = face.cylinder ? dir[face.cylinder-1]*dir[face.cylinder-1] : 1;
      LensTrace::Output ray;
      auto shoot = [&](double r, LensTrace::Segment segment) {
        double z = depth, slope = 0;
        if (face.radius) {
          double h2 = power*r*r;
          double disc = face.radius*face.radius - h2;
          if (disc <= 0) return 0.;
          double root = std::copysign(std::sqrt(disc), face.radius);
          z += h2 / (face.radius + root);
          slope = h2 / root;
        }
        if (z <= slope || z <= 0) return 0.;
        double x = r*dir[0], y = r*dir[1];
        if (!trace.Trace({-1,-1}, {x,y,x/z,y/z}, ray, 0, .001, nullptr, segment)) return 0.;
        double length2 = z*z + r*r;
        return ray[6] * (z-slope) / (length2*std::sqrt(length2));
      };

      double lo = 0, hi = face.diameter/2;
      for (int i = 0; i < 24; ++i) {
        double mid = (lo + hi) * .5;
        if (shoot(mid, LensTrace::Segment::clearPupil) > 0) lo = mid;
        else hi = mid;
      }
      for (int i = 0; i < rings; ++i) {
        double r2 = rings == 8 ? nodes[i] : (i+.5)/rings;
        double weight = rings == 8 ? weights[i] : 1./rings;
        weight *= lo*lo * shoot(lo*std::sqrt(r2), LensTrace::Segment::focus);
        double x, y;
        if (weight > 0 && trace.Project(ray, film, x, y, t)) {
          // A common scale (pixel pitch) cancels in minimization. Shifting
          // the film changes the location of the ideal axial image.
          spot.hits.emplace_back((x-axisX)*sx*std::sqrt(weight), (y-axisY)*sy*std::sqrt(weight));
          total += weight;
        } else {
          spot.hits.emplace_back(0,0);
        }
      }
    }
    if (!(total > 0)) return false;
    double normalize = 1/std::sqrt(total);
    for (auto &hit : spot.hits) {
      hit = hit * normalize;
      spot.square += dot(hit, hit);
    }
    return std::isfinite(spot.square);
  }

  std::vector<LensTrace::Surface> &glass;
  LensTrace trace;
  double distance, sx, sy, front, back;
  std::vector<std::array<double, 2>> directions;
};
} // namespace

void RealisticCamera::FocusGlass() {
  if (polynomial && polynomial->HasAnalyticPupil()) return;
  converterTravel.clear();
  const double mm = .001 * lens_source->camera_scale;
  double rear = LensRearZ()/mm;
  const double subject = focusDistance/mm;

  // Use the real stop diameters, including any render-time override. No
  // reflection map, coating or R object is needed to trace primary rays.
  std::vector<LensTrace::Surface> glass(elementInterfaces.size());
  double z = 0;
  for (size_t i = glass.size(); i-- > 0;) {
    const auto &s = elementInterfaces[i];
    if (i+1 < glass.size()) z -= s.thickness/mm;
    double before = i && elementInterfaces[i-1].eta ? elementInterfaces[i-1].eta : 1;
    glass[i] = {s.curvatureRadius/mm, z, 2*s.apertureRadius/mm, before, s.eta, 0, 0};
  }
  const LensIris circular;
  const LensIris &iris = polynomial ? polynomial->iris : circular;
  double sx = 1, sy = 1;
  if (polynomial) {
    // The taking lens and its cylindrical converters focus together.
    // Creative plates such as a split diopter retain their separate powers.
    for (const auto &mount : polynomial->stack) {
      if (!mount.axis) continue;
      float squeeze = mount.squeeze;
      (mount.axis == 1 ? sx : sy) *= squeeze;
      double front = glass.front().z - ghost::adapter_length(squeeze);
      glass.insert(glass.begin(), 4, LensTrace::Surface{});
      for (int i = 0; i < 4; ++i) {
        glass[i] = {ghost::adapter_radius(i,squeeze), front + ghost::adapter_vertex(i,squeeze),
                    ghost::adapter_diameter(i), i%2 ? 1.5 : 1., i%2 ? 1. : 1.5, 0, mount.axis};
      }
      PointFocus focus(glass, iris, subject, sx, sy);
      auto result = focus.Solve(rear, converterTravel.empty());
      rear = result.rear;
      converterTravel.push_back(float(result.travel));
    }
  }
  if (converterTravel.empty()) {
    PointFocus focus(glass, iris, subject, sx, sy);
    rear = focus.Solve(rear, true).rear;
  }
  elementInterfaces.back().thickness = rear * mm;
}

Bounds2f RealisticCamera::BoundExitPupil(Float pFilmX0, Float pFilmX1, int nSamples) const {
  Bounds2f pupilBounds;
  // Sample a collection of points on the rear lens to find exit pupil


  int nExitingRays = 0;
  
  // Compute bounding box of projection of rear element on sampling plane
  Float rearRadius = RearElementRadius();
  Bounds2f projRearBounds(point2f(-1.5f * rearRadius, -1.5f * rearRadius),
                          point2f(1.5f * rearRadius, 1.5f * rearRadius));
  // Rcpp::Rcout << projRearBounds << "\n";
  
  for (int i = 0; i < nSamples; ++i) {
    // Find location of sample points on $x$ segment and rear lens element
    point3f pFilm(lerp(Float(i + 0.5f) / (Float)nSamples, pFilmX0, pFilmX1), 0, 0); 
    Float u[2] = {spacefillr::RadicalInverse(0, i), spacefillr::RadicalInverse(1, i)};
    point3f pRear(lerp(u[0], projRearBounds.pMin.xy.x, projRearBounds.pMax.xy.x),
                  lerp(u[1], projRearBounds.pMin.xy.y, projRearBounds.pMax.xy.y),
                  LensRearZ());
    
    // Expand pupil bounds if ray makes it through the lens system
    if (Inside(point2f(pRear.xyz.x, pRear.xyz.y), pupilBounds) || 
        TraceLensesFromFilm(Ray(pFilm, pRear - pFilm), nullptr)) {
      pupilBounds = UnionB(pupilBounds, point2f(pRear.xyz.x, pRear.xyz.y));
      ++nExitingRays;
    }
  }
  
  // Return entire element bounds if no rays made it through the lens system
  if (nExitingRays == 0) {
    // Rcpp::Rcout << "Unable to find exit pupil in x = [" << pFilmX0 << " , "  <<pFilmX1 <<  "]  on film.\n";
    return projRearBounds;
  }
  
  // Expand bounds to account for sample spacing
  pupilBounds = Expand(pupilBounds, 2 * projRearBounds.Diagonal().length() / std::sqrt(nSamples));
  return pupilBounds;
}

void RealisticCamera::PreparePolynomialStop() {
  // The fit records one adjustable stop. With multiple stops the exact tracer
  // handles transmission; the fast pupil proposal remains available.
  int stops = 0;
  polynomialStop = Infinity;
  for (const auto &surface : elementInterfaces) {
    if (surface.curvatureRadius == 0) {
      ++stops;
      polynomialStop = surface.apertureRadius / lens_source->camera_scale;
    }
  }
  if (stops > 1) polynomialStop = -1;
}

void RealisticCamera::PreparePolynomialPupils() {
  const Float rear = LensRearZ(), radius = RearElementRadius();
  // Project the spherical rear cap onto its vertex plane. Include every film
  // radius and the legacy sampling square. These bounds carry the broad part
  // of the sampling density even when an off-axis chief-ray solve fails.
  polynomialPupilRadius = 1.5 * radius;
  const Float curvature = elementInterfaces.back().curvatureRadius;
  if (curvature != 0) {
    Float cap = std::min(radius, std::abs(curvature));
    Float sag = cap * cap / (std::abs(curvature) + SafeSqrt(curvature * curvature - cap * cap));
    Float edgeZ = rear - std::copysign(sag, curvature);
    if (edgeZ > 0) {
      Float k = rear / edgeZ;
      polynomialPupilRadius = std::max(polynomialPupilRadius, k * radius + std::abs(1 - k) * diag / 2);
    }
  }
  const Float broad = polynomialPupilRadius;
  const Bounds2f all(point2f(-broad, -broad), point2f(broad, broad));
  auto stop = std::find_if(elementInterfaces.rbegin(), elementInterfaces.rend(),
                           [](const auto &s) { return s.curvatureRadius == 0; });
  exitPupilBounds.assign(64, all);
  if (stop == elementInterfaces.rend() || !(stop->apertureRadius > 0)) return;

  Float chief = 0;
  Bounds2f previous = all;
  for (size_t i = 0; i <= exitPupilBounds.size(); ++i) {
    Float field = diag * Float(.5) * i / exitPupilBounds.size();
    auto atStop = [&](Float x, Float y, point2f &hit) {
      LensProbe probe;
      probe.stopOnly = true;
      if (!TraceFilm<true>(Ray(point3f(field, 0, 0), vec3f(x-field, y, rear)), nullptr, &probe))
        return false;
      hit = probe.stop;
      return std::isfinite(hit[0]) && std::isfinite(hit[1]);
    };
    Bounds2f bound = all;
    const Float step = radius * Float(.001);
    for (int iteration = 0; iteration < 12; ++iteration) {
      point2f center, along, across;
      if (!atStop(chief, 0, center) || !atStop(chief + step, 0, along)) break;
      Float dx = (along[0] - center[0]) / step;
      if (std::abs(dx) < Float(1e-6)) break;
      if (std::abs(center[0]) > std::max(stop->apertureRadius * Float(.002), step * Float(.01))) {
        chief -= center[0] / dx;
        if (std::abs(chief) > 2 * broad) { chief = 0; break; }
        continue;
      }
      if (!atStop(chief, step, across)) break;
      Float dy = across[1] / step;
      if (std::abs(dy) < Float(1e-6)) break;
      Float halfX = Float(1.25) * stop->apertureRadius / std::abs(dx);
      Float halfY = std::min(broad, Float(1.25) * stop->apertureRadius / std::abs(dy));
      Float lo = std::max(-broad, chief-halfX), hi = std::min(broad, chief+halfX);
      if (hi > lo && halfY > 0) bound = Bounds2f(point2f(lo, -halfY), point2f(hi, halfY));
      break;
    }
    if (i > 0) exitPupilBounds[i-1] = UnionB(previous, bound);
    previous = bound;
  }
}

namespace {
constexpr Float wideFraction = Float(1) / 32;

// A picked ray and a rendered ray traverse the same mounted glass.
bool traceMounts(const PolynomialLens &lens, const std::vector<float> &converterTravel,
                 Float scale, Float plane, Float ray_time, Ray *ray2) {
  const Float mm = .001f*scale;
  size_t converter = 0;
  for (const auto &mount : lens.stack) {
    if (mount.axis) {
      float travel = converterTravel[converter++];
      plane += ghost::adapter_length(mount.squeeze,travel)*mm;
      auto o = ray2->origin();
      auto d = unit_vector(ray2->direction());
      ghost::AdapterRay a{float(o[0]/mm),float(o[1]/mm),float((plane-o[2])/mm),
                          float(d[0]),float(d[1]),float(-d[2])};
      if (!ghost::reverse_adapter(a,mount.axis,mount.squeeze,travel)) return false;
      *ray2 = Ray(point3f(a.x*mm,a.y*mm,plane-a.z*mm),vec3f(a.dx,a.dy,-a.dz),ray_time);
    } else if (mount.glass.index) {
      const auto &glass = mount.glass;
      plane += (glass.gap+glass.thickness)*mm;
      auto o = ray2->origin();
      auto d = unit_vector(ray2->direction());
      frontglass::GlassRay r{float(o[0]/mm),float(o[1]/mm),float((plane-o[2])/mm),
                             float(d[0]),float(d[1]),float(-d[2])};
      if (!frontglass::reverse_glass(glass,r)) return false;
      *ray2 = Ray(point3f(r.x*mm,r.y*mm,plane-r.z*mm),vec3f(r.dx,r.dy,-r.dz),ray_time);
    } else {
      plane = mount.ideal.PlaneZ(plane,scale);
      mount.ideal.Apply(*ray2,plane);
    }
  }
  return true;
}
}

bool RealisticCamera::GeneratePickRay(point2f film, Float time, Ray *ray) const {
  const bool analytic = polynomial && polynomial->HasAnalyticPupil();
  if (!analytic) {
    // Sampling bounds enclose a whole film annulus. Their midpoint is
    // generally off the chief ray, even at the center of the picture.
    auto gate = GetPhysicalExtent().Lerp(point2f(film_x(film[0]), film[1]));
    point3f p = FilmPoint(point2f(-gate[0], gate[1]));
    const Float motion = sample_motion_time(time);
    const Float shutter = sample_ray_time(shutterOpen, shutterClose, motion);
    const Float field = std::hypot(p[0], p[1]);
    const Float ux = field ? p[0]/field : 1, uy = field ? p[1]/field : 0;
    const Float rear = LensRearZ(), step = RearElementRadius() * .001f;
    if (!(rear > p[2])) return false;
    // The objective is rotationally symmetric up to the stop. Solve in
    // its radial section, then trace the actual mask and all attachments.
    auto atRear = [&](Float r) {
      return Ray(p, unit_vector(point3f(ux*r, uy*r, rear) - p), shutter);
    };
    auto atStop = [&](Float r, Float &height) {
      LensProbe probe;
      probe.stopOnly = true;
      if (!TraceFilm<true>(atRear(r), nullptr, &probe)) return false;
      height = ux*probe.stop[0] + uy*probe.stop[1];
      return std::isfinite(height);
    };
    Float r = 0;
    for (int i = 0; i < 12; ++i) {
      Float h, next;
      if (!atStop(r, h)) break;
      if (std::abs(h) <= step * .001f) {
        LensProbe probe;
        if (!TraceFilm<false>(atRear(r), ray, &probe)) break;
        if (polynomial && !traceMounts(*polynomial, converterTravel, lens_source->camera_scale,
                                       LensFrontZ(), shutter, ray)) break;
        *ray = ExposurePose(motion, shutter)(*ray);
        *ray = ray->WithDirection(unit_vector(ray->d));
        return true;
      }
      if (!atStop(r + step, next) || std::abs(next-h) < step*1.e-6f) break;
      r -= step*h/(next-h);
      if (!std::isfinite(r)) break;
    }
  }

  // An analytic pupil uses u as squared radius. Fitted glass reserves
  // the first 1/32 of u for its broad proposal.
  const Float center = !polynomial ? .5 : analytic ? 0 : (1 + wideFraction) / 2;
  if (GenerateRay(CameraSample(film, point2f(center, .5), time), ray) > 0) return true;
  if (!polynomial) return false;

  // A central obstruction, mask or barrel can block the center. Search
  // outward in a deterministic spiral without advancing the render sampler.
  for (int i = 1; i <= 128; ++i) {
    double radius = std::sqrt((i - .5) / 128);
    double turns = i * .618033988749895;
    point2f sample = analytic
      ? point2f(radius*radius, turns - std::floor(turns))
      : point2f(center + .5*(1-wideFraction)*radius*std::cos(2*M_PI*turns),
                .5 + .5*radius*std::sin(2*M_PI*turns));
    if (GenerateRay(CameraSample(film, sample, time), ray) > 0) return true;
  }
  return false;
}

point3f RealisticCamera::SampleExitPupil(const point2f &pFilm,
                                         const point2f &lensSample,
                                         Float *sampleBoundsArea) const {
  // Find exit pupil bound for sample distance from film center
  Float rFilm = std::sqrt(pFilm.xy.x * pFilm.xy.x + pFilm.xy.y * pFilm.xy.y);
  int rIndex = rFilm / (diag / 2) * exitPupilBounds.size();

  rIndex = std::min((int)exitPupilBounds.size() - 1, rIndex);
  Bounds2f pupilBounds = exitPupilBounds[rIndex];

  if (sampleBoundsArea) {
    *sampleBoundsArea = pupilBounds.Area();
  }
  
  // Generate sample point inside exit pupil bound
  point2f pLens;
  if (polynomial) {
    Float u = lensSample[0], broad = polynomialPupilRadius;
    if (u < wideFraction) {
      pLens = point2f(lerp(u / wideFraction, -broad, broad), lerp(lensSample[1], -broad, broad));
    } else {
      pLens = pupilBounds.Lerp(point2f((u - wideFraction) / (1 - wideFraction), lensSample[1]));
    }
    Float pdf = wideFraction / (4 * broad * broad);
    if (Inside(pLens, pupilBounds)) pdf += (1 - wideFraction) / pupilBounds.Area();
    if (sampleBoundsArea) *sampleBoundsArea = 1 / pdf;
  } else {
    pLens = pupilBounds.Lerp(lensSample);
  }
  
  // Return sample point rotated by angle of _pFilm_ with $+x$ axis
  Float sinTheta = (rFilm != 0) ? pFilm.xy.y / rFilm : 0;
  Float cosTheta = (rFilm != 0) ? pFilm.xy.x / rFilm : 1;
  return point3f(cosTheta * pLens.xy.x - sinTheta * pLens.xy.y,
                 sinTheta * pLens.xy.x + cosTheta * pLens.xy.y, LensRearZ());
}


Bounds2f  RealisticCamera::GetPhysicalExtent() const {
  Float aspect = (Float)cam_height / (Float)cam_width;
  if (polynomial && polynomial->HasAnalyticPupil()) aspect *= polynomial->Pupil().squeeze;
  if (polynomial) {
    for (const auto &m : polynomial->stack) {
      if (m.axis == 1) aspect *= m.squeeze;
      if (m.axis == 2) aspect /= m.squeeze;
    }
  }
  Float x = std::sqrt(diag * diag / (1 + aspect * aspect));
  Float y = aspect * x;
  return Bounds2f(point2f(-x / 2, -y / 2), point2f(x / 2, y / 2));
}


point3f RealisticCamera::FilmPoint(point2f xy) const {
  if (!polynomial || polynomial->HasAnalyticPupil()) return point3f(xy[0],xy[1],0);
  const auto &b = polynomial->iris.film;
  Float mm = .001 * lens_source->camera_scale;
  return point3f(xy[0]*b.ux + xy[1]*b.vx - mm*b.shiftX,
                 xy[1]*b.vy - mm*b.shiftY, xy[0]*b.uz + xy[1]*b.vz);
}

Float RealisticCamera::GenerateRay(const CameraSample &sample, Ray *ray2) const {
  Float motion_time = sample_motion_time(sample.time);
  const Float ray_time = sample_ray_time(shutterOpen, shutterClose, motion_time);
  // Find point on film, _pFilm_, corresponding to _sample.pFilm_
  point2f pFilm2 = GetPhysicalExtent().Lerp(point2f(film_x(sample.pFilm.xy.x), sample.pFilm.xy.y));
  point3f pFilm = FilmPoint(point2f(-pFilm2.xy.x, pFilm2.xy.y));

  Float weight;
  if (polynomial && polynomial->HasAnalyticPupil()) {
    auto model = polynomial->Pupil();
    const Float scale = lens_source->camera_scale;
    model.shiftX *= scale;
    model.shiftY *= scale;
    const Float fullRadius = .0005 * scale * lens_source->elements[3];
    const Float focal = .001 * scale * lens_source->elements[1];
    auto sampled = pupil::sample_camera_pupil(model, pFilm[0], pFilm[1], diag, sample.pLens[0],
      sample.pLens[1], focal, LensRearZ(), RearElementRadius(), fullRadius, polynomial->iris.model, polynomial->iris.pixels.data());
    if (!(sampled.weight > 0)) return 0;
    *ray2 = Ray(point3f(sampled.ox, sampled.oy, sampled.oz),
                vec3f(sampled.dx, sampled.dy, sampled.dz), ray_time);
    weight = sampled.weight;
    if (simpleWeighting)
      weight *= LensRearZ()*LensRearZ() / (M_PI * RearElementRadius()*RearElementRadius());
  } else {
    Float exitPupilBoundsArea;
    point3f pRear = SampleExitPupil(point2f(pFilm.xyz.x, pFilm.xyz.y), sample.pLens,
                                    &exitPupilBoundsArea);

    if (pRear[2] <= pFilm[2]) return 0;
    LensProbe probe;
    Ray rFilm(pFilm, unit_vector(pRear - pFilm), ray_time);
    auto result = polynomial ? polynomial->Evaluate(pFilm, pRear, lens_source->camera_scale,
                                                    polynomialStop, ray_time, ray2, &probe.transmission)
                             : PolynomialLens::Result::fallback;
    if (result == PolynomialLens::Result::blocked ||
        (result == PolynomialLens::Result::fallback && !TraceFilm<false>(rFilm, ray2, &probe))) {
      return 0;
    }
    Float cosine = unit_vector(rFilm.direction()).xyz.z;
    Float cos2 = cosine*cosine;
    Float sensorCos = cosine;
    if (polynomial) {
      const auto &b = polynomial->iris.film;
      sensorCos = rFilm.d[0]*b.nx + rFilm.d[1]*b.ny + rFilm.d[2]*b.nz;
      if (sensorCos <= 0) return 0;
    }
    weight = probe.transmission * cosine*sensorCos*cos2 * exitPupilBoundsArea /
      (simpleWeighting ? exitPupilBounds[0].Area() : Sqr(LensRearZ()-pFilm[2]));
  }
  if (polynomial && !traceMounts(*polynomial, converterTravel, lens_source->camera_scale,
                                 LensFrontZ(), ray_time, ray2)) return 0;
  *ray2 = ExposurePose(motion_time, ray_time)(*ray2);
  *ray2 = ray2->WithDirection(unit_vector(ray2->d));
  return weight * (simpleWeighting || scene_camera_time ? Float(1) : shutterClose-shutterOpen);
}

Transform RealisticCamera::ExposurePose(Float motion_time, Float ray_time) const {
  // Exact authored pose at this ray's scene time; lens data stay immutable.
  if (scene_camera_track && scene_camera_time) {
    const double scene_time = scene_camera_time->epoch +
      (double(ray_time)-double(scene_camera_time->ray_anchor));
    const auto key = scene_camera_track->At(scene_time);
    const auto &v = key.values;
    Transform pose = Inverse(LookAt(point3f(v[0],v[1],v[2]),
                                    point3f(v[3],v[4],v[5]),vec3f(v[11],v[12],v[13])));
    return pose;
  } else if(camera_motion_blur && camera_motion_blur_has_range) {
    CameraMotionFrame frame = InterpolateCameraMotionFrame(
      motion_time,
      camera_motion_start_origin,
      camera_motion_start_lookat,
      camera_motion_start_up,
      camera_motion_start_focal,
      camera_motion_end_origin,
      camera_motion_end_lookat,
      camera_motion_end_up,
      camera_motion_end_focal
    );
    Transform MotionCamTransform = LookAt(frame.origin,
                                          frame.origin + frame.focal * frame.forward,
                                          frame.up).GetInverseMatrix();
    return MotionCamTransform;
  }
  return CamTransform;
}

std::unique_ptr<RealisticCamera> RealisticCamera::WithSceneOptics(Float aperture, Float focus) const {
  if (!std::isfinite(aperture) || aperture < 0 || !std::isfinite(focus) || focus <= 0)
    throw std::runtime_error("Physical-camera aperture must be finite and nonnegative, and focus positive.");
  if (scene_optics_prepared && aperture == authored_aperture && focus == focusDistance)
    return std::make_unique<RealisticCamera>(*this);
  if (!lens_source || lens_source->elements.empty())
    throw std::runtime_error("Physical-camera snapshot requires an initialized lens descriptor.");
  // Reuse the established focusing and pupil-bound algorithms. Preparing all
  // 64 pupil bins is expensive, but no interpolated optics or stale bounds are
  // substituted. This runs only at a completed-batch handoff, never per ray.
  auto elements = lens_source->elements;
  auto next = std::make_unique<RealisticCamera>(CameraToWorld, shutterOpen, shutterClose,
    aperture, cam_width, cam_height, focus, simpleWeighting, elements,
    lens_source->film_size, lens_source->camera_scale, iso, camera_up, CamTransform, lookat, polynomial);
  next->lens_source = lens_source;
  next->scene_camera_time = scene_camera_time;
  next->scene_camera_aspect = scene_camera_aspect;
  next->set_camera_flip_x(get_camera_flip_x());
  next->set_shutter_speed(1);
  return next;
}

void RealisticCamera::SetScenePose(point3f position, point3f target, vec3f up) {
  // Compute and validate before publishing any mutable navigation state.
  Transform pose = Inverse(LookAt(position,target,up));
  for (int row = 0; row < 4; ++row)
    for (int col = 0; col < 4; ++col)
      if (!std::isfinite(pose.GetMatrix().m[row][col]) ||
          !std::isfinite(pose.GetInverseMatrix().m[row][col]))
        throw std::runtime_error("Physical-camera pose exceeds renderer precision.");
  CamTransform = pose;
  lookat = target;
  camera_up = up;
  camera_motion_blur = false;
}

point3f RealisticCamera::get_origin() {
  return(CamTransform(point3f(0.f)));
}

void RealisticCamera::update_position(vec3f delta, bool update_uvw, bool update_focal) {
  if(update_uvw) {
    point3f old_lookfrom =  CamTransform(point3f(0.f));
    try{
      CamTransform = Inverse(LookAt(old_lookfrom + delta, lookat, camera_up));
    } catch (const std::runtime_error& error) {
      Rprintf("Can't move there, singular inverse matrix--moving back to previous position.\n");
      CamTransform = Inverse(LookAt(old_lookfrom, lookat, camera_up));
    }
  } else {
    CamTransform = Translate(delta) * CamTransform;
  }
}

void RealisticCamera::update_fov(Float delta_fov) {
  Rprintf("Cannot adjust FOV using a realistic camera.\n");
}

void RealisticCamera::update_aperture(Float delta_aperture) {
  update_aperture_absolute(authored_aperture + delta_aperture);
}

void RealisticCamera::update_focal_distance(Float delta_focus) {
  Float new_fd = FocusThickLens(focusDistance + delta_focus, false);
  if(new_fd > 0) {
    focusDistance = focusDistance + delta_focus;
    elementInterfaces.back().thickness = new_fd;
    FocusGlass();
    if (polynomial && !polynomial->HasAnalyticPupil()) PreparePolynomialPupils();
    // Legacy navigation changes lens spacing without rebuilding pupil bounds.
    // Authored playback must prepare exact optics even if this focus is saved.
    scene_optics_prepared = false;
  } else {
    Rprintf("Cannot focus to distance %.2f; Maintaining focal distance of %.2f\n",focusDistance + delta_focus,focusDistance);
  }
}

//This actually takes the position of the intersection
void RealisticCamera::update_look_direction(vec3f dir) {
  
  CamTransform = Transform(LookAt(get_origin(), convert_to_point3(dir), camera_up).GetInverseMatrix());
}

void RealisticCamera::update_lookat(point3f point) {
  lookat = point;
  CamTransform = Transform(LookAt(get_origin(), point, camera_up).GetInverseMatrix());
}

void RealisticCamera::update_up(vec3f up) {
  if(up.length() > 0) {
    camera_up = up;
  }
  point3f origin = get_origin();
  Float dist = (lookat - origin).length();
  if(dist <= 0) {
    dist = focusDistance > 0 ? focusDistance : static_cast<Float>(1);
  }
  lookat = origin + dist * get_w();
  CamTransform = Transform(LookAt(origin, lookat, camera_up).GetInverseMatrix());
}

void RealisticCamera::rotate_up(Float angle_degrees) {
  camera_up = unit_vector(Rotate(angle_degrees, get_w())(get_v()));
  point3f origin = get_origin();
  Float dist = (lookat - origin).length();
  if(dist <= 0) {
    dist = focusDistance > 0 ? focusDistance : static_cast<Float>(1);
  }
  lookat = origin + dist * get_w();
  CamTransform = Transform(LookAt(origin, lookat, camera_up).GetInverseMatrix());
}

void RealisticCamera::rotate_forward(Float angle_degrees) {
  point3f origin = get_origin();
  Float dist = (lookat - origin).length();
  if(dist <= 0) {
    dist = focusDistance > 0 ? focusDistance : static_cast<Float>(1);
  }
  Transform rotate = Rotate(angle_degrees, get_u());
  vec3f new_forward = unit_vector(rotate(get_w()));
  camera_up = unit_vector(rotate(get_v()));
  lookat = origin + dist * new_forward;
  CamTransform = Transform(LookAt(origin, lookat, camera_up).GetInverseMatrix());
}

void RealisticCamera::update_position_absolute(point3f point) {
  // Orbit navigation sets the origin first and then aims at its pivot.
  update_position(point - get_origin(), false, false);
}

void RealisticCamera::update_ortho_absolute(vec2f o_size) {
}

void RealisticCamera::update_aperture_absolute(Float aperture) {
  if (!lens_source || !std::isfinite(aperture)) return;
  Float maximum = 0;
  for (size_t i=0; i<lens_source->elements.size(); i+=4)
    if (lens_source->elements[i] == 0) maximum = std::max(maximum,lens_source->elements[i+3]);
  if (!(maximum > 0)) return;
  aperture = std::min(maximum,std::max(Float(.001),aperture));
  if (aperture == authored_aperture) return;
  // Construct first so a failed focus or pupil solve leaves the live view intact.
  try {
    auto next = WithSceneOptics(aperture,focusDistance);
    elementInterfaces.swap(next->elementInterfaces);
    converterTravel.swap(next->converterTravel);
    exitPupilBounds.swap(next->exitPupilBounds);
    polynomialStop = next->polynomialStop;
    polynomialPupilRadius = next->polynomialPupilRadius;
    min_aperture = next->min_aperture;
    authored_aperture = aperture;
    scene_optics_prepared = true;
  } catch (const std::exception &e) {
    Rprintf("Unable to change aperture: %s\n",e.what());
  }
}

void RealisticCamera::update_focal_absolute(Float focal_length) {
  if (focal_length > 0 && std::isfinite(focal_length) && focal_length != focusDistance)
    update_focal_distance(focal_length - focusDistance);
}
void RealisticCamera::update_fov_absolute(Float fov_new) {
}

void RealisticCamera::set_camera_motion_blur(bool enabled) {
  camera_motion_blur = enabled;
}

void RealisticCamera::set_camera_motion_blur_range(point3f start_origin,
                                                   point3f start_lookat,
                                                   vec3f start_up,
                                                   Float start_focal,
                                                   point3f end_origin,
                                                   point3f end_lookat,
                                                   vec3f end_up,
                                                   Float end_focal) {
  camera_motion_start_origin = start_origin;
  camera_motion_start_lookat = start_lookat;
  camera_motion_start_up = start_up;
  camera_motion_start_focal = start_focal;
  camera_motion_end_origin = end_origin;
  camera_motion_end_lookat = end_lookat;
  camera_motion_end_up = end_up;
  camera_motion_end_focal = end_focal;
  camera_motion_blur_has_range = true;
}

void RealisticCamera::reset() {
  update_aperture_absolute(start_aperture);
  CamTransform = (*CameraToWorld.GetStartTransform());
  focusDistance = start_focusDistance;
  lookat = start_lookat;
  camera_up = start_camera_up;
  camera_motion_blur_has_range = false;
  elementInterfaces.back().thickness =  FocusThickLens(focusDistance);
  FocusGlass();
  if (polynomial && !polynomial->HasAnalyticPupil()) PreparePolynomialPupils();
  scene_optics_prepared = false;
}


// Rays leave the glass along local +Z. Navigation and saved views must
// use the same camera-to-world basis as GenerateRay and the Metal camera.
vec3f RealisticCamera::get_w() {return(CamTransform.w());}
vec3f RealisticCamera::get_u() {return(-CamTransform.u());}
vec3f RealisticCamera::get_v() {return(CamTransform.v());}

#ifdef NOT_CRAN
namespace {
void ExpectRayTimeForShutterSpeed(Float shutter_speed,
                                  Float unit_time,
                                  Float expected_time) {
  camera cam(point3f(0, 0, -10), point3f(0, 0, 0), vec3f(0, 1, 0),
             60.f, 1.f, 0.f, 10.f, 0.f, 1.f, 1.f);
  cam.set_shutter_speed(shutter_speed);
  Ray ray = cam.get_ray(0.5f, 0.5f, point3f(0), unit_time);
  expect_true(ray.time() == Approx(expected_time));
}

void ConfigureQuarterMotion(RayCamera& cam) {
  cam.set_camera_motion_blur(true);
  cam.set_shutter_speed(4.f);
  cam.set_camera_motion_blur_range(point3f(0, 0, -10),
                                   point3f(0, 0, 0),
                                   vec3f(0, 1, 0),
                                   10.f,
                                   point3f(10, 0, -10),
                                   point3f(10, 0, 0),
                                   vec3f(0, 1, 0),
                                   10.f);
}
}

context("Camera shutter speed temporal mapping") {
  test_that("absolute ray times preserve normalized camera motion fractions") {
    camera perspective(point3f(0, 0, -10), point3f(0), vec3f(0, 1, 0),
                       60.f, 1.f, 0.f, 10.f, 2.f, 6.f, 1.f);
    ortho_camera orthographic(point3f(0, 0, -10), point3f(0), vec3f(0, 1, 0),
                              2.f, 2.f, 2.f, 6.f, 1.f);
    environment_camera environment(point3f(0, 0, -10), point3f(0), vec3f(0, 1, 0),
                                   2.f, 6.f, 1.f);
    for (RayCamera *cam : {static_cast<RayCamera *>(&perspective),
                          static_cast<RayCamera *>(&orthographic),
                          static_cast<RayCamera *>(&environment)}) {
      ConfigureQuarterMotion(*cam);
      Ray ray = cam->get_ray(.5f, .5f, point3f(0), 1.f);
      expect_true(ray.time() == Approx(3.f));
      expect_true(ray.origin()[0] == Approx(2.5f));
    }
  }
  test_that("shutter speed maps unit samples to motion time") {
    ExpectRayTimeForShutterSpeed(1.f, 1.f, 1.f);
    ExpectRayTimeForShutterSpeed(2.f, 1.f, 0.5f);
    ExpectRayTimeForShutterSpeed(4.f, 1.f, 0.25f);
    ExpectRayTimeForShutterSpeed(Infinity, 1.f, 0.f);
    ExpectRayTimeForShutterSpeed(4.f, 0.f, 0.f);
    ExpectRayTimeForShutterSpeed(4.f, -0.25f, 0.f);
    ExpectRayTimeForShutterSpeed(4.f, 1.25f, 0.25f);
  }

  test_that("perspective camera uses mapped time for ray time and pose") {
    camera cam(point3f(0, 0, -10), point3f(0, 0, 0), vec3f(0, 1, 0),
               60.f, 1.f, 0.f, 10.f, 0.f, 1.f, 1.f);
    ConfigureQuarterMotion(cam);

    Ray ray = cam.get_ray(0.5f, 0.5f, point3f(0), 1.f);

    expect_true(ray.time() == Approx(0.25f));
    expect_true(ray.origin().xyz.x == Approx(2.5f));
  }

  test_that("orthographic camera uses mapped time for ray time and pose") {
    ortho_camera cam(point3f(0, 0, -10), point3f(0, 0, 0), vec3f(0, 1, 0),
                     2.f, 2.f, 0.f, 1.f, 1.f);
    ConfigureQuarterMotion(cam);

    Ray ray = cam.get_ray(0.5f, 0.5f, point3f(0), 1.f);

    expect_true(ray.time() == Approx(0.25f));
    expect_true(ray.origin().xyz.x == Approx(2.5f));
  }

  test_that("environment camera uses mapped time for ray time and pose") {
    environment_camera cam(point3f(0, 0, -10), point3f(0, 0, 0),
                           vec3f(0, 1, 0), 0.f, 1.f, 1.f);
    ConfigureQuarterMotion(cam);

    Ray ray = cam.get_ray(0.5f, 0.5f, point3f(0), 1.f);

    expect_true(ray.time() == Approx(0.25f));
    expect_true(ray.origin().xyz.x == Approx(2.5f));
  }

  test_that("realistic camera uses mapped time without changing exposure weight") {
    Transform cam_transform = LookAt(point3f(0, 0, -10),
                                     point3f(0, 0, 0),
                                     vec3f(0, 1, 0)).GetInverseMatrix();
    AnimatedTransform cam_tr(&cam_transform, 0.f, &cam_transform, 0.f);
    std::vector<Float> lens_data = {
      29.475f, 3.76f, 1.67f, 25.2f,
      84.83f, 0.12f, 1.f, 25.2f,
      19.275f, 4.025f, 1.67f, 23.f,
      40.77f, 3.275f, 1.699f, 23.f,
      12.75f, 5.705f, 1.f, 18.f,
      0.f, 4.5f, 0.f, 17.1f,
      -14.495f, 1.18f, 1.603f, 17.f,
      40.77f, 6.065f, 1.658f, 20.f,
      -20.385f, 0.19f, 1.f, 20.f,
      437.065f, 3.22f, 1.717f, 20.f,
      -39.73f, 0.f, 1.f, 20.f
    };
    RealisticCamera cam(cam_tr, 2.f, 6.f, 10.f, 10.f, 10.f, 10.f,
                        false, lens_data, 0.022f, 1.f, 1.f,
                        vec3f(0, 1, 0), cam_transform, point3f(0, 0, 0));
    ConfigureQuarterMotion(cam);

    Ray ray;
    Float full_weight = cam.GenerateRay(CameraSample(point2f(0.5f, 0.5f),
                                                     point2f(0.5f, 0.5f),
                                                     1.f),
                                        &ray);
    cam.set_shutter_speed(1.f);
    Ray full_ray;
    Float same_exposure_weight = cam.GenerateRay(CameraSample(point2f(0.5f, 0.5f),
                                                              point2f(0.5f, 0.5f),
                                                              1.f),
                                                 &full_ray);

    expect_true(full_weight > 0.f);
    expect_true(ray.time() == Approx(3.f));
    expect_true(ray.origin().xyz.x == Approx(2.5f).epsilon(0.01));
    expect_true(same_exposure_weight == Approx(full_weight));
    Ray footprint;
    const CameraSample sample(point2f(.5,.5),point2f(.5,.5),1);
    const Float differential_weight=cam.GenerateRayDifferential(sample,&footprint,.001,.001);
    expect_true(differential_weight==Approx(same_exposure_weight));
    expect_true(footprint.has_differentials);
    Ray adjacent;
    cam.GenerateRay(CameraSample(point2f(.501, .5), sample.pLens, sample.time), &adjacent);
    expect_true((footprint.rx_direction - adjacent.d).squared_length() < 1e-10);
    expect_true((footprint.rx_origin - adjacent.o).squared_length() < 1e-10);
    Ray expected, flipped;
    Float expected_weight = cam.GenerateRay(
      CameraSample(point2f(.6, .5), sample.pLens, sample.time), &expected);
    cam.set_camera_flip_x(true);
    Float flipped_weight = cam.GenerateRayDifferential(
      CameraSample(point2f(.4, .5), sample.pLens, sample.time), &flipped, .001, .001);
    expect_true(expected_weight > 0);
    expect_true(flipped_weight == Approx(expected_weight));
    expect_true((flipped.o - expected.o).squared_length() < 1e-10);
    expect_true((flipped.d - expected.d).squared_length() < 1e-10);
    expect_true(flipped.has_differentials);

    cam.set_camera_motion_blur(false);
    cam.set_camera_flip_x(false);
    auto clock = std::make_shared<SceneTimeContext>();
    clock->epoch=2; clock->ray_anchor=7;
    cam.scene_camera_time=clock;
    cam.SetShutterInterval(7,7.4);
    animation::CameraKey a{2,{0,0,-10, 0,0,0, 10,-1,10, 4,4, 0,1,0}};
    auto b=a,c=a;
    b.time=2.2; b.values[0]=4; b.values[3]=4;
    c.time=2.4;
    auto track=std::make_shared<const animation::CameraTrack>(std::vector<animation::CameraKey>{a,b,c});
    auto reference=cam;
    cam.scene_camera_track=track;
    for (Float fraction : {1.f,0.f,.5f,.25f,.75f,.5f}) {
      Ray actual, expected;
      CameraSample sample(point2f(.5,.5),point2f(.5,.5),fraction);
      Float weight=cam.GenerateRay(sample,&actual);
      double time=2+(double(actual.time())-7);
      double x=time<=2.2 ? 20*(time-2) : 20*(2.4-time);
      reference.SetScenePose(point3f(x,0,-10),point3f(x,0,0),vec3f(0,1,0));
      Float expected_weight=reference.GenerateRay(sample,&expected);
      expect_true(weight > 0);
      expect_true(weight == expected_weight);
      expect_true((actual.o-expected.o).length()<1e-5);
      expect_true((actual.d-expected.d).length()<1e-6);
      expect_true(actual.time()==expected.time());
      auto replacement=track->MakeCamera(track->At(time),1,1,7,7.4,false,&reference);
      expect_true(std::abs(replacement->get_origin()[0]-x)<1e-5);
    }
    // Invalid replacement never modifies the initialized lens or live pose.
    auto invalid=a; invalid.values[3]=invalid.values[0]; invalid.values[5]=invalid.values[2];
    point3f before=cam.get_origin();
    expect_error(track->Apply(invalid,cam));
    expect_true((cam.get_origin()-before).length()==0);
  }
}
#endif

#ifdef NOT_CRAN
context("Camera ray differentials") {
  test_that("navigation follows reflected film while preserving the camera frame") {
    camera perspective(point3f(0, 0, -10), point3f(0), vec3f(0, 1, 0), 60, 1, 0, 10, 0, 1, 1);
    ortho_camera orthographic(point3f(0, 0, -10), point3f(0), vec3f(0, 1, 0), 2, 2, 0, 1, 1);
    environment_camera environment(point3f(0, 0, -10), point3f(0), vec3f(0, 1, 0), 0, 1, 1);
    for (RayCamera *cam : {static_cast<RayCamera *>(&perspective),
                          static_cast<RayCamera *>(&orthographic),
                          static_cast<RayCamera *>(&environment)}) {
      const vec3f original_u = cam->get_u();
      const vec3f original_w = cam->get_w();
      const vec3f original_v = cam->get_v();
      for (bool reflected : {false, true}) {
        cam->reset();
        cam->set_camera_flip_x(reflected);
        expect_true((cam->get_u() - original_u).squared_length() < 1e-10);
        expect_true((cam->get_w() - original_w).squared_length() < 1e-10);
        expect_true((cam->get_v() - original_v).squared_length() < 1e-10);
        // The displayed raster reverses film x. Moving left must point along
        // the differential from screen center toward its left neighbor.
        Ray center = cam->get_ray(.5, .5, point3f(0), .5);
        Ray left = cam->get_ray(.501, .5, point3f(0), .5);
        vec3f screen_left = (left.o + left.d) - (center.o + center.d);
        expect_true(dot(screen_left, cam->get_navigation_u()) > 0);
        for (bool orbit : {false, true}) {
          cam->reset();
          point3f origin = cam->get_origin();
          cam->update_position(cam->get_navigation_u(), orbit);
          expect_true(dot(cam->get_origin() - origin, screen_left) > 0);
        }
        cam->reset();
        cam->rotate_navigation_up(5);
        // The same roll key tilts up toward the same displayed side under
        // either handedness. Forward movement and pitch need no reflection.
        expect_true(dot(cam->get_v(), screen_left) < 0);
      }
    }
  }
  test_that("film reflection preserves camera pose and reverses the x differential") {
    camera perspective(point3f(0, 0, -10), point3f(0), vec3f(0, 1, 0), 60, 1, .1, 10, 0, 1, 1);
    ortho_camera orthographic(point3f(0, 0, -10), point3f(0), vec3f(0, 1, 0), 2, 2, 0, 1, 1);
    environment_camera environment(point3f(0, 0, -10), point3f(0), vec3f(0, 1, 0), 0, 1, 1);
    for (RayCamera *cam : {static_cast<RayCamera *>(&perspective),
                          static_cast<RayCamera *>(&orthographic),
                          static_cast<RayCamera *>(&environment)}) {
      ConfigureQuarterMotion(*cam);
      const point3f lens(.2, .3, 0);
      Ray expected = cam->get_ray_differential(.6, .5, lens, .7, -.001, .002);
      cam->set_camera_flip_x(true);
      Ray flipped = cam->get_ray_differential(.4, .5, lens, .7, .001, .002);
      expect_true((flipped.o - expected.o).squared_length() < 1e-10);
      expect_true((flipped.d - expected.d).squared_length() < 1e-10);
      expect_true((flipped.rx_origin - expected.rx_origin).squared_length() < 1e-10);
      expect_true((flipped.rx_direction - expected.rx_direction).squared_length() < 1e-10);
      expect_true((flipped.ry_direction - expected.ry_direction).squared_length() < 1e-10);
      expect_true(flipped.time() == expected.time());
    }
  }
  test_that("[all pinhole camera projections use shared lens and time samples]") {
    camera perspective(point3f(0, 0, -10), point3f(0), vec3f(0, 1, 0), 60, 1, .1, 10, 0, 1, 1);
    ortho_camera orthographic(point3f(0, 0, -10), point3f(0), vec3f(0, 1, 0), 2, 2, 0, 1, 1);
    environment_camera environment(point3f(0, 0, -10), point3f(0), vec3f(0, 1, 0), 0, 1, 1);
    for (RayCamera *cam :
         {static_cast<RayCamera *>(&perspective), static_cast<RayCamera *>(&orthographic),
          static_cast<RayCamera *>(&environment)}) {
      ConfigureQuarterMotion(*cam);
      const point3f lens(.2, .3, 0);
      Ray ray = cam->get_ray_differential(.4, .6, lens, .7, .001, .002, .5);
      Ray center = cam->get_ray(.4, .6, lens, .7);
      Ray x = cam->get_ray(.401, .6, lens, .7), y = cam->get_ray(.4, .602, lens, .7);
      expect_true(ray.has_differentials);
      expect_true(ray.time() == center.time());
      expect_true((ray.o - center.o).squared_length() == 0);
      expect_true((ray.d - center.d).squared_length() == 0);
      expect_true((ray.rx_direction - (center.d + (x.d - center.d) * Float(.5))).squared_length() <
                  1e-10);
      expect_true((ray.ry_origin - (center.o + (y.o - center.o) * Float(.5))).squared_length() <
                  1e-10);
    }
  }
}
#endif

#include "wavefront.h"

// Export current camera state at a sample boundary, including interactive focus
// changes. Lens coefficients and pupil bounds stay in a small separate buffer;
// static cameras retain the original compact primary-ray calculation on device.
std::pair<Float, Float> RayCamera::ShutterInterval() const {
  if (auto c = dynamic_cast<const camera *>(this)) return {c->time0, c->time1};
  if (auto c = dynamic_cast<const ortho_camera *>(this)) return {c->time0, c->time1};
  if (auto c = dynamic_cast<const environment_camera *>(this)) return {c->time0, c->time1};
  if (auto c = dynamic_cast<const RealisticCamera *>(this)) return c->GetShutterInterval();
  return {0, 0};
}

void ExportWavefrontCamera(RayCamera &source, WFCamera &out, std::vector<WFVector> &data) {
  auto pack = [](const auto &v) { return WFVector{float(v[0]), float(v[1]), float(v[2]), 0}; };
  out.polynomial = {};
  out.flip_x = source.get_camera_flip_x();
  out.shutter_unit = source.scene_camera_time ? source.scene_camera_time->shutter_unit : -1;
  out.shutter.z = std::isinf(source.get_shutter_speed()) ? 0 : 1 / source.get_shutter_speed();
  auto motion = [&](const auto &cam) {
    out.moving = cam.camera_motion_blur && cam.camera_motion_blur_has_range;
    if (!out.moving)
      return;
    for (int i = 0; i < 2; ++i) {
      auto frame = InterpolateCameraMotionFrame(
          Float(i), cam.camera_motion_start_origin, cam.camera_motion_start_lookat,
          cam.camera_motion_start_up, cam.camera_motion_start_focal, cam.camera_motion_end_origin,
          cam.camera_motion_end_lookat, cam.camera_motion_end_up, cam.camera_motion_end_focal);
      out.motion_origin[i] = pack(frame.origin);
      out.motion_origin[i].w = frame.focal;
      Quaternion q(CameraBasisMatrix(frame.right, frame.up, frame.forward));
      out.motion_rotation[i] = pack(q.v);
      out.motion_rotation[i].w = q.w;
    }
  };
  data.clear();
  if (auto *cam = dynamic_cast<camera *>(&source)) {
    out.orthographic = 0;
    out.origin = pack(cam->origin);
    out.lower_left = pack(cam->lower_left_corner);
    out.horizontal = pack(cam->horizontal);
    out.vertical = pack(cam->vertical);
    out.right = pack(cam->u);
    out.right.w = cam->lens_radius;
    out.up = pack(cam->v);
    out.forward = pack(cam->w);
    out.lens = {float(cam->half_width), float(cam->half_height), 0, 0};
    out.shutter.x = cam->time0;
    out.shutter.y = cam->time1;
    motion(*cam);
  } else if (auto *cam = dynamic_cast<ortho_camera *>(&source)) {
    out.orthographic = 1;
    out.origin = pack(cam->origin);
    out.lower_left = pack(cam->lower_left_corner);
    out.horizontal = pack(cam->horizontal);
    out.vertical = pack(cam->vertical);
    out.right = pack(cam->u);
    out.up = pack(cam->v);
    out.forward = pack(cam->w);
    out.lens = {float(cam->cam_width / 2), float(cam->cam_height / 2), 0, 0};
    out.shutter.x = cam->time0;
    out.shutter.y = cam->time1;
    motion(*cam);
  } else if (auto *cam = dynamic_cast<environment_camera *>(&source)) {
    out.orthographic = 2;
    out.origin = pack(cam->origin);
    out.right = pack(cam->get_u());
    out.up = pack(cam->get_v());
    out.forward = pack(cam->get_w());
    out.shutter.x = cam->time0;
    out.shutter.y = cam->time1;
    motion(*cam);
  } else if (auto *cam = dynamic_cast<RealisticCamera *>(&source)) {
    out.orthographic = 3;
    out.origin = pack(cam->get_origin());
    out.right = pack(cam->CamTransform(vec3f(1, 0, 0)));
    out.up = pack(cam->CamTransform(vec3f(0, 1, 0)));
    out.forward = pack(cam->CamTransform(vec3f(0, 0, 1)));
    auto extent = cam->GetPhysicalExtent();
    out.lens = {float(extent.pMax[0]), float(extent.pMax[1]), float(cam->diag),
                float(cam->LensRearZ())};
    out.shutter.x = cam->shutterOpen;
    out.shutter.y = cam->shutterClose;
    out.elements = cam->elementInterfaces.size();
    out.pupils = cam->exitPupilBounds.size();
    out.simple_weighting = cam->simpleWeighting;
    out.exposure_weight = cam->scene_camera_time ? 1 : cam->shutterClose-cam->shutterOpen;
    for (const auto &e : cam->elementInterfaces)
      data.push_back(
          {float(e.curvatureRadius), float(e.thickness), float(e.eta), float(e.apertureRadius)});
    for (const auto &b : cam->exitPupilBounds)
      data.push_back({float(b.pMin[0]), float(b.pMin[1]), float(b.pMax[0]), float(b.pMax[1])});
    if (cam->polynomial) {
      // Fixed header shared with wavefront_camera.inc, then six records
      // per mounted optic, followed by packed mask texels and coefficients.
      const auto &profile = *cam->polynomial;
      const auto &iris = profile.iris.model;
      const auto &film = profile.iris.film;
      const float scale = cam->lens_source->camera_scale, mm = .001f*scale;
      data.push_back({iris.shape,iris.cs,iris.sn,iris.curve});
      data.push_back({iris.obstruction,iris.apodization,iris.vignette,iris.fullRadius});
      data.push_back({float(iris.width),float(iris.height),float(profile.stack.size()),mm});
      data.push_back({film.ux,film.uz,film.vx,film.vy});
      data.push_back({film.vz,film.nx,film.ny,film.nz});
      data.push_back({film.shiftX*mm,film.shiftY*mm,0,0});
      if (cam->polynomial->HasAnalyticPupil()) {
        const auto &m = cam->polynomial->Pupil();
        // Negative tag selects a directly sampled pupil.
        out.polynomial.x = -1;
        data.push_back({m.squeeze, m.swirl, m.vignette, m.spherical});
        data.push_back({m.curvature, m.apodization, m.obstruction, m.shape});
        data.push_back({m.tiltX, m.tiltY, m.shiftX*scale, m.shiftY*scale});
        data.push_back({float(.001*scale*cam->lens_source->elements[1]), float(cam->RearElementRadius()),
                        float(.0005*scale*cam->lens_source->elements[3]), 0});
      }
      float plane = cam->LensFrontZ();
      size_t converter = 0;
      for (const auto &mount : profile.stack) {
        const auto &filter = mount.ideal;
        const auto &m = filter.model;
        const auto &g = mount.glass;
        float travel = mount.axis ? cam->converterTravel[converter++] : 0;
        if (mount.axis) plane += ghost::adapter_length(mount.squeeze,travel)*mm;
        else if (g.index) plane += (g.gap+g.thickness)*mm;
        else plane = filter.PlaneZ(plane,scale);
        data.push_back({m.nx,m.ny,m.offset,m.power});
        data.push_back({plane,float(mount.axis),mm,mount.squeeze});
        data.push_back({float(m.kind),m.size,m.magnification,m.deviation});
        data.push_back({float(m.facets),g.index,travel,0});
        data.push_back({g.front,g.back,g.thickness,g.gap});
        data.push_back({g.radius,float(g.facets),g.slope,g.angle});
      }
      for (const auto &v : profile.iris.pixels) data.push_back({v[0],v[1],v[2],v[3]});
      if (!profile.HasAnalyticPupil()) {
        out.polynomial = {float(data.size()), float(cam->lens_source->camera_scale),
                          float(cam->polynomialStop), float(cam->polynomialPupilRadius)};
        for (const auto &v : cam->polynomial->Data()) data.push_back({v[0], v[1], v[2], v[3]});
      }
    }
    motion(*cam);
  } else
    throw std::runtime_error("Unsupported Metal camera class");
  out.track_count = out.track_offset = 0;
  if (source.scene_camera_time && source.scene_camera_time->shutter_unit >= 0)
    out.shutter.x = out.shutter.y = source.scene_camera_time->ray_anchor;
  if (source.scene_camera_track) {
    source.scene_camera_track->ValidateExposure(out.shutter.x,out.shutter.y);
    // Five aligned vectors per camera row. Key times are relative to the exact
    // double frame epoch; the ray keeps its existing scene-relative time.
    const auto &clock = *source.scene_camera_time;
    const auto &keys = source.scene_camera_track->Keys();
    if (keys.size() > UINT32_MAX / 5 || data.size() > UINT32_MAX - keys.size()*5)
      throw std::runtime_error("Camera track exceeds Metal buffer indexing limits.");
    out.track_count = uint32_t(keys.size());
    out.track_offset = uint32_t(data.size());
    out.shutter.w = clock.ray_anchor;
    out.moving = 2;
    if (out.orthographic != 3) out.lens.z = source.scene_camera_aspect;
    Float previous = -std::numeric_limits<Float>::infinity();
    for (size_t index = 0; index < keys.size(); ++index) {
      const auto &key = keys[index];
      const double relative = key.time-clock.epoch;
      const Float packed = Float(relative);
      if (!std::isfinite(packed) || std::abs(double(packed)-relative) > 1e-5 || packed <= previous)
        throw std::runtime_error("Camera key times exceed Metal float precision.");
      auto kind = [](double fov) { return fov == 0 ? 0 : fov == 360 ? 2 : 1; };
      if (index && kind(key.values[7]) != kind(keys[index-1].values[7])) {
        double open = double(out.shutter.x)-double(clock.ray_anchor);
        double close = double(out.shutter.y)-double(clock.ray_anchor);
        Float device_open = out.shutter.x-out.shutter.w, device_close = out.shutter.y-out.shutter.w;
        // Outside this exposure, rounding a cut is harmless only if both
        // backends still select the same side. Inside it, require exact time.
        bool interior = (relative >= open && relative <= close) ||
                        (packed >= device_open && packed <= device_close);
        if ((interior && double(packed) != relative) ||
            ((open >= relative) != (device_open >= packed)) ||
            ((close >= relative) != (device_close >= packed)))
          throw std::runtime_error("Projection cut exceeds exact Metal time precision.");
      }
      previous = packed;
      const auto &v = key.values;
      data.push_back({float(packed),0,0,0});
      data.push_back({float(v[0]),float(v[1]),float(v[2]),float(v[6])});
      data.push_back({float(v[3]),float(v[4]),float(v[5]),float(v[8])});
      data.push_back({float(v[11]),float(v[12]),float(v[13]),float(v[7])});
      data.push_back({float(v[9]),float(v[10]),0,0});
    }
  }
}
