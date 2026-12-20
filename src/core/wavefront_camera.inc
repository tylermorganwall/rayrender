"\n#define IRIS_MAP device const float4 *\n"
#define RAY_PUPIL_CODE(...) #__VA_ARGS__
#include "pupil_ray.inc"
#undef RAY_PUPIL_CODE
"\n#undef IRIS_MAP\n"
"\n#define ADAPTER_THREAD thread\n"
#define RAY_ADAPTER_CODE(...) #__VA_ARGS__
#include "ghost_adapter.inc"
#undef RAY_ADAPTER_CODE
"\n#undef ADAPTER_THREAD\n"
"\n#define GLASS_THREAD thread\n"
#define RAY_GLASS_CODE(...) #__VA_ARGS__
#include "front_glass.inc"
#undef RAY_GLASS_CODE
"\n#undef GLASS_THREAD\n"
#define RAY_FRONT_CODE(...) #__VA_ARGS__
#include "front_optic.inc"
#undef RAY_FRONT_CODE
R"MSL(
void apply_front_attachment(device const float4 *records, thread float3 &o, thread float3 &d) {
  float4 optic = records[2];
  if (optic.x == front_none || d.z <= 0) return;
  float t = (records[1].x-o.z)/d.z;
  if (t < 0) return;
  float3 hit = o+t*d;
  float4 filter = records[0];
  FrontModel m = {int(optic.x), filter.x, filter.y, filter.z, filter.w, optic.y, optic.z,
                  optic.w, int(records[3].x)};
  FrontHit out = transfer_front_ray(m, hit.x, hit.y, d.x, d.y, d.z);
  if (out.changed) {
    o = float3(out.x, out.y, hit.z);
    d.xy = float2(out.dx, out.dy);
  }
}
bool apply_mounts(device const float4 *filter, int count, thread float3 &o, thread float3 &d) {
  for (int i=0; i<count; ++i,filter+=6) {
    float4 info = filter[1];
    if (info.y != 0) {
      float mm = info.z, front = info.x;
      d = normalize(d);
      AdapterRay a{o.x/mm,o.y/mm,(front-o.z)/mm,d.x,d.y,-d.z};
      if (!reverse_adapter(a,int(info.y),info.w,filter[3].z)) return false;
      o = float3(a.x*mm,a.y*mm,front-a.z*mm);
      d = float3(a.dx,a.dy,-a.dz);
    }
    if (filter[3].y > 0) {
      float4 a = filter[4], b = filter[5];
      GlassAttachment g{a.x,a.y,a.z,a.w,b.x,filter[3].y,int(b.y),b.z,b.w};
      float apex = info.x, mm = info.z;
      d = normalize(d);
      GlassRay r{o.x/mm,o.y/mm,(apex-o.z)/mm,d.x,d.y,-d.z};
      if (!reverse_glass(g,r)) return false;
      o = float3(r.x*mm,r.y*mm,apex-r.z*mm);
      d = float3(r.dx,r.dy,-r.dz);
    }
    apply_front_attachment(filter, o, d);
  }
  return true;
}
float4 camera_slerp(float t, float4 a, float4 b) {
  float cosine = dot(a, b);
  if (cosine < 0) {
    b = -b;
    cosine = -cosine;
  }
  if (cosine > .9995f)
    return normalize(mix(a, b, t));
  float angle = acos(clamp(cosine, -1.f, 1.f));
  return a * cos(t * angle) + normalize(b - a * cosine) * sin(t * angle);
}
float3 camera_rotate(float4 q, float3 v) { return v + 2 * cross(q.xyz, cross(q.xyz, v) + q.w * v); }
// Version-1 polynomial_lens.h profile. A validated cell stores ten pairs
// of coefficients for exit position/direction and both stop coordinates.
int polynomial_camera_ray(device const float4 *profile, float scale, float stop_radius, IrisModel iris,
                          device const float4 *map, thread float &transmission,
                          float3 film, float3 rear, thread float3 &o, thread float3 &d) {
  if (stop_radius < 0) return -1;
  constexpr int fields=32, columns=12, rows=6;
  float4 meta = profile[0];
  float2 p = rear.xy / scale;
  float2 ref = p + (film.xy - rear.xy) * (meta.x / (rear.z - film.z));
  float radius = length(ref), field = radius * fields / meta.y;
  if (!(field >= 0 && field < fields)) return -1;
  int f = int(field);
  float2 cs = radius > 0 ? ref/radius : float2(1,0);
  float tangent = cs.x*p.y-cs.y*p.x;
  float4 band = profile[1+f];
  float x = (dot(cs,p)-band.x)*columns/(band.y-band.x);
  float y = abs(tangent)*rows/band.z;
  if (!(x >= 0 && x < columns && y >= 0 && y < rows)) return -1;
  float4 cell = profile[1+fields + (f*columns+int(x))*rows+int(y)];
  if (cell.x == 0) return -1;
  float r = 2*(field-f)-1;
  x = 2*fract(x)-1; y = 2*fract(y)-1;
  const float weights[10] = {1,r,x,y,r*r,x*x,y*y,r*x,r*y,x*y};
  float4 origin=0, direction=0;
  for (int k=0; k<10; ++k) {
    origin += weights[k]*profile[int(cell.x)+2*k];
    direction += weights[k]*profile[int(cell.x)+2*k+1];
  }
  float stop = length(float2(origin.w,direction.w));
  if (stop > stop_radius + cell.y) return 0;
  if (stop >= stop_radius - cell.y) return -1;
  if (iris.shape != 0 || iris.width || iris.obstruction != 0 || iris.apodization != 0 || iris.vignette != 0) {
    float mask = fitted_pupil_mask(origin.w, direction.w, tangent, cs.x, cs.y,
                                   stop_radius, iris, map, cell.y);
    if (mask <= 0) return int(mask);
    transmission = mask;
  }
  if (tangent < 0) {origin.y=-origin.y; direction.y=-direction.y;}
  o = scale*float3(cs.x*origin.x-cs.y*origin.y, cs.y*origin.x+cs.x*origin.y, origin.z);
  o.z += rear.z;
  d = float3(cs.x*direction.x-cs.y*direction.y, cs.y*direction.x+cs.x*direction.y,direction.z);
  return 1;
}

// Film-to-scene lens tracing matches RealisticCamera: spherical interfaces,
// aperture rejection, total internal reflection, and pupil-area/cos^4 weights.
// A blocked lens sample is a valid zero contribution, never a discarded ray.
float camera_ray(Camera c, float2 film, float2 lens_sample, float time, device const float4 *data,
                 thread float3 &origin, thread float3 &direction) {
  float3 right = c.right.xyz, up = c.up.xyz, forward = c.forward.xyz, center = c.origin.xyz;
  float focal = 1;
  if (c.moving == 1) {
    float4 q = camera_slerp(time, c.motion_rotation[0], c.motion_rotation[1]);
    right = camera_rotate(q, float3(1, 0, 0));
    up = camera_rotate(q, float3(0, 1, 0));
    forward = camera_rotate(q, float3(0, 0, 1));
    float4 position = mix(c.motion_origin[0], c.motion_origin[1], time);
    center = position.xyz;
    focal = position.w > 0 && isfinite(position.w) ? position.w : 1;
  }
  if (c.moving == 2) {
    float scene_time = mix(c.shutter.x, c.shutter.y, time) - c.shutter.w;
    uint count = c.track_count, offset = c.track_offset;
    uint lo = 0, hi = count;
    while (lo < hi) {
      uint mid = lo + (hi-lo)/2;
      if (data[offset+5*mid].x <= scene_time) lo = mid+1; else hi = mid;
    }
    uint left = lo == 0 ? 0 : lo-1, next = min(left+1, count-1);
    float begin = data[offset+5*left].x, end = data[offset+5*next].x;
    float fraction = left == next ? 0 : clamp((scene_time-begin)/(end-begin),0.f,1.f);
    float left_fov = data[offset+5*left+3].w, next_fov = data[offset+5*next+3].w;
    uint left_kind = left_fov < 0 ? 3 : left_fov == 0 ? 1 : left_fov == 360 ? 2 : 0;
    uint next_kind = next_fov < 0 ? 3 : next_fov == 0 ? 1 : next_fov == 360 ? 2 : 0;
    if (left_kind != next_kind) fraction = 0;
    c.orthographic = left_kind;
    float4 position = mix(data[offset+5*left+1],data[offset+5*next+1],fraction);
    float4 target = mix(data[offset+5*left+2],data[offset+5*next+2],fraction);
    float4 camera_up = mix(data[offset+5*left+3],data[offset+5*next+3],fraction);
    float2 size = mix(data[offset+5*left+4].xy,data[offset+5*next+4].xy,fraction);
    center = position.xyz;
    forward = normalize(target.xyz-center);
    right = normalize(cross(camera_up.xyz,forward));
    up = normalize(cross(forward,right));
    if (c.orthographic == 3) {
      // Preserve the physical camera's historical LookAt basis, including its
      // transverse scale when the authored up is not perpendicular to view.
      right = cross(normalize(camera_up.xyz),forward);
      up = cross(forward,right);
    }
    focal = target.w;
    c.right.w = position.w*.5f;
    if (c.orthographic == 1) c.lens.xy = size*.5f;
    else if (c.orthographic == 0) {
      float aspect = c.lens.z;
      c.lens.y = tan(camera_up.w*pi/360.f);
      c.lens.x = aspect*c.lens.y;
    }
  }
  origin = center;
  direction = forward;
  if (c.orthographic == 2) {
    float theta = pi * (1 - film.y), phi = pi + 2 * pi * film.x;
    direction = sin(theta) * sin(phi) * right + cos(theta) * up + sin(theta) * cos(phi) * forward;
    return 1;
  }
  if (c.orthographic < 2) {
    float3 corner = c.lower_left.xyz, horizontal = c.horizontal.xyz, vertical = c.vertical.xyz;
    if (c.moving) {
      float scale = c.orthographic ? 1 : focal;
      corner = center - c.lens.x * scale * right - c.lens.y * scale * up +
               (c.orthographic ? float3(0) : focal * forward);
      horizontal = 2 * c.lens.x * scale * right;
      vertical = 2 * c.lens.y * scale * up;
    }
    float3 point = corner + film.x * horizontal + film.y * vertical;
    float radius = sqrt(lens_sample.x) * c.right.w, phi = 2 * pi * lens_sample.y;
    origin = c.orthographic ? point : center + radius * (cos(phi) * right + sin(phi) * up);
    direction = normalize(c.orthographic ? forward : point - origin);
    return 1;
  }
  // The native integrator passes (1-u,1-v) to physical lens cameras.
  film = 1 - film;
  float3 point = float3((1 - 2 * film.x) * c.lens.x, (2 * film.y - 1) * c.lens.y, 0);
  device const float4 *header = data+c.elements+c.pupils;
  IrisModel iris = {0,1,0,0,0,0,0,1,0,0};
  int count = 0;
  float3 sensorNormal = float3(0,0,1);
  device const float4 *mounts = header;
  if (c.polynomial.x != 0) {
    float4 q = header[0], v = header[1], info = header[2];
    iris = IrisModel{q.x,q.y,q.z,q.w,v.x,v.y,v.z,v.w,int(info.x),int(info.y)};
    count = int(info.z);
    mounts += c.polynomial.x < 0 ? 10 : 6;
  }
  device const float4 *map = mounts+6*count;
  if (c.polynomial.x < 0) {
    float4 a = header[6], b = header[7], movement = header[8], geometry = header[9];
    PupilModel model = {a.x,a.y,a.z,a.w,b.x,b.y,b.z,b.w,movement.x,movement.y,movement.z,movement.w};
    PupilRay ray = sample_camera_pupil(model, point.x, point.y, c.lens.z, lens_sample.x, lens_sample.y,
                                       geometry.x, c.lens.w, geometry.y, geometry.z, iris, map);
    if (!(ray.weight > 0)) return 0;
    float3 o(ray.ox,ray.oy,ray.oz), d(ray.dx,ray.dy,ray.dz);
    if (!apply_mounts(mounts,count,o,d)) return 0;
    origin = center + right*o.x + up*o.y + forward*o.z;
    direction = normalize(right*d.x + up*d.y + forward*d.z);
    return ray.weight * (c.simple_weighting ? c.lens.w*c.lens.w/(pi*geometry.y*geometry.y) : c.exposure_weight);
  }
  if (c.polynomial.x > 0) {
    float4 basis = header[3], more = header[4];
    sensorNormal = more.yzw;
    point = point.x*float3(basis.x,0,basis.y)+point.y*float3(basis.zw,more.x)-header[5].xyz;
    if (point.z >= c.lens.w) return 0;
  }
  float radius = length(point.xy);
  uint pupil = min(c.pupils - 1, uint(radius / (c.lens.z * .5f) * c.pupils));
  float4 bounds = data[c.elements + pupil];
  float area = (bounds.z-bounds.x)*(bounds.w-bounds.y);
  float2 lens;
  if (c.polynomial.x > 0) {
    constexpr float wide = 1.f/32;
    float broad = c.polynomial.w;
    if (lens_sample.x < wide)
      lens = mix(float2(-broad),float2(broad),float2(lens_sample.x/wide,lens_sample.y));
    else
      lens = mix(bounds.xy,bounds.zw,float2((lens_sample.x-wide)/(1-wide),lens_sample.y));
    float pdf = wide/(4*broad*broad);
    if (all(lens >= bounds.xy) && all(lens <= bounds.zw)) pdf += (1-wide)/area;
    area = 1/pdf;
  } else {
    lens = mix(bounds.xy,bounds.zw,lens_sample);
  }
  float2 angle = radius > 0 ? point.xy / radius : float2(1, 0);
  float3 rear =
      float3(angle.x * lens.x - angle.y * lens.y, angle.y * lens.x + angle.x * lens.y, c.lens.w);
  float3 d = normalize(rear - point);
  float cosine = d.z;
  // Camera and lens coordinates differ by their Z orientation.
  float3 o = point;
  int fit = -1;
  float transmission = 1;
  float sensorCos = dot(d,sensorNormal);
  if (sensorCos <= 0) return 0;
  if (c.polynomial.x > 0) {
    fit = polynomial_camera_ray(data + uint(c.polynomial.x), c.polynomial.y, c.polynomial.z,
                                iris, map, transmission, point,rear,o,d);
  }
  if (fit == 0) return 0;
  if (fit < 0) {
    o.z = -o.z;
    d.z = -d.z;
    float z = 0;
    for (int i = int(c.elements) - 1; i >= 0; --i) {
      float4 element = data[i];
      z -= element.y;
      float t;
      float3 normal = 0;
      if (element.x == 0) {
        if (d.z >= 0)
          return 0;
        t = (z - o.z) / d.z;
      } else {
        float3 offset = o - float3(0, 0, z + element.x);
        float a = dot(d, d), b = 2 * dot(d, offset), cc = dot(offset, offset) - element.x * element.x;
        float discriminant = b * b - 4 * a * cc;
        if (discriminant < 0)
          return 0;
        float q = -.5f * (b + copysign(sqrt(discriminant), b));
        float2 roots = q == 0 ? float2(-b / (2 * a)) : float2(q / a, cc / q);
        bool near = (d.z > 0) != (element.x < 0);
        t = near ? min(roots.x, roots.y) : max(roots.x, roots.y);
        if (t < 0)
          return 0;
        normal = normalize(offset + t * d);
        if (dot(normal, -d) < 0)
          normal = -normal;
      }
      o += t * d;
      if (dot(o.xy, o.xy) > element.w * element.w)
        return 0;
      if (element.x == 0 && c.polynomial.x > 0) {
        transmission *= glass_iris(iris,map,o.x/c.polynomial.y,o.y/c.polynomial.y,
                                    element.w/c.polynomial.y,-d.x/d.z,-d.y/d.z);
        if (transmission <= 0) return 0;
      }
      if (element.x != 0) {
        float eta = (i > 0 && data[i - 1].z != 0 ? data[i - 1].z : 1) / element.z;
        float cos_i = dot(normal, -d);
        if (cos_i < 0) {
          eta = 1 / eta;
          cos_i = -cos_i;
          normal = -normal;
        }
        float sin2 = max(0.f, 1 - cos_i * cos_i) / (eta * eta);
        if (sin2 >= 1)
          return 0;
        d = d / eta + (cos_i / eta - sqrt(1 - sin2)) * normal;
      }
    }
    o.z = -o.z;
    d.z = -d.z;
  }
  if (!apply_mounts(mounts,count,o,d)) return 0;
  origin = center + right * o.x + up * o.y + forward * o.z;
  direction = normalize(right * d.x + up * d.y + forward * d.z);
  float4 first = data[c.elements];
  return transmission * cosine*cosine*cosine*sensorCos * area *
         (c.simple_weighting ? 1 / ((first.z - first.x) * (first.w - first.y))
                             : c.exposure_weight / ((c.lens.w-point.z)*(c.lens.w-point.z)));
}
)MSL"
