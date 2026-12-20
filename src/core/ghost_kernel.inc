R"MSL(
// A lane owns one (incident ray, reflection pair). No atomics or device-order
// dependence. Return ambiguous single-precision intersections for CPU replay.
inline Result exit_ray(float4 ray, float3 power) {
  Result result = {};
  if (!all(isfinite(ray)) || !all(isfinite(power))) {
    result.status = retry;
    return result;
  }
  result = {ray.x,ray.y,ray.z,ray.w,power.x,power.y,power.z,transmitted};
  return result;
}

inline float amplitude(float a, float b) { return (a-b)/(a+b); }

inline float3 film_power(float a, float b, float3 phase) {
  float3 crossTerm = 2*a*b*phase;
  return (a*a+b*b+crossTerm)/(1+a*a*b*b+crossTerm);
}

// The same bare interface or single lossless coating as the CPU. A film
// with evanescent propagation is handled by the complex-valued CPU formula.
inline bool reflection(float ni, float nt, float ci, float ct, float film,
                       thread float3 &power) {
  if (film == 0) {
    float s = amplitude(ni*ci,nt*ct), p = amplitude(nt*ci,ni*ct);
    power = float3(.5f*(s*s+p*p));
    return true;
  }
  constexpr float nc = 1.38f;
  float cc2 = 1-(ni*ni/(nc*nc))*(1-ci*ci);
  if (cc2 < 1.e-4f || film > 10000) return false;
  float cc = sqrt(cc2);
  float3 phase = cos((4*M_PI_F*nc*film*cc)/float3(610,550,460));
  power = .5f*(film_power(amplitude(ni*ci,nc*cc),amplitude(nc*cc,nt*ct),phase) +
               film_power(amplitude(nc*ci,ni*cc),amplitude(nt*cc,nc*ct),phase));
  return true;
}

// Geometric fallback for the circular stop. Surface indices increase from
// the scene to the film. The path turns at the rear and then the front face.
inline Result trace_pair(device const Interface *glass, constant Params &cfg,
                         Pair pair, device const Ray &ray) {
  Result miss = {}, uncertain = {};
  uncertain.status = retry;
  Interface first = glass[0];
  float2 pupil = float2(ray.x,ray.y);
  if (first.cylinder == 1) pupil.y = 0;
  if (first.cylinder == 2) pupil.x = 0;
  float r2 = dot(pupil,pupil), z = 0;
  if (first.radius != 0) {
    float disc = first.radius*first.radius-r2;
    if (disc <= 1.e-5f*first.radius*first.radius) return uncertain;
    z = r2/(first.radius+copysign(sqrt(disc),first.radius));
  }
  float3 o = float3(ray.x,ray.y,z);
  float3 d = normalize(float3(ray.dx,ray.dy,1));
  float3 power = float3(1);
  int step = 1, turns = 0;
  for (int i=0; i>=0 && i<cfg.surfaces; i+=step) {
    Interface s = glass[i];
    float3 n = float3(0,0,-1);
    if (s.radius == 0) {
      if (abs(d.z) < 1.e-5f) return uncertain;
      float t = (s.vertexZ-o.z)/d.z;
      if (t < 0) return t < -.002f ? miss : uncertain;
      o += t*d;
    } else {
      float dz = o.z-s.vertexZ;
      float3 offset = float3(o.xy,dz-s.radius), velocity = d;
      if (s.cylinder) {
        offset[2-s.cylinder] = 0;
        velocity[2-s.cylinder] = 0;
      }
      if (i != 0 || turns != 0) {
        float a = dot(velocity,velocity), b = dot(offset,velocity);
        // Expand the axial term to avoid subtracting two large squared radii.
        float c = dot(offset.xy,offset.xy)+dz*(dz-2*s.radius);
        float disc = b*b-a*c;
        if (abs(disc) < 1.e-5f*(b*b+abs(a*c)+1) || a < 1.e-6f) return uncertain;
        if (disc < 0) return miss;
        float root = copysign(sqrt(disc),d.z*s.radius);
        float t = b*root < 0 && root != b ? c/(root-b) : (-b-root)/a;
        if (!isfinite(t)) return uncertain;
        if (t < 0) return t < -.002f ? miss : uncertain;
        o += t*d;
        offset += t*velocity;
      }
      n = offset/abs(s.radius);
    }
    float clearance = (s.after == 0 ? cfg.iris : s.aperture) - length(o.xy);
    if (abs(clearance) < .002f) return uncertain;
    if (clearance < 0) return miss;
    if (s.after == 0) continue;
    float ci = -dot(d,n);
    if (ci < 0) { n = -n; ci = -ci; }
    if (ci < .001f) return uncertain;
    ci = min(1.f,ci);
    float ni = step > 0 ? s.before : s.after, nt = step > 0 ? s.after : s.before;
    float eta = ni/nt, ct2 = 1-eta*eta*(1-ci*ci);
    bool bounce = (turns == 0 && i == pair.rear) || (turns == 1 && i == pair.front);
    if (abs(ct2) < 1.e-4f) return uncertain;
    if (ct2 < 0 && !bounce) return miss;
    float ct = sqrt(max(0.f,ct2));
    float3 reflectance = float3(1);
    if (ct2 > 0 && !reflection(ni,nt,ci,ct,s.coating,reflectance)) return uncertain;
    power *= bounce ? reflectance : 1-reflectance;
    if (bounce) {
      d += (2*ci)*n;
      step = -step;
      ++turns;
    } else {
      d = eta*d+(eta*ci-ct)*n;
    }
  }
  if (turns != 2 || d.z <= .001f) return uncertain;
  float2 slope = d.xy/d.z;
  return exit_ray(float4(o.xy+(glass[cfg.surfaces-1].vertexZ-o.z)*slope,slope),power);
}

// CPU preparation selects a cell using both field angles and supplies the
// canonical basis. Reproduce the fit's error gates before unfolding symmetry.
kernel void ghost_transfer(device const Interface *glass [[buffer(0)]],
                           device const Pair *pairs [[buffer(1)]],
                           device const int *directory [[buffer(2)]],
                           device const Fit *fits [[buffer(3)]],
                           device const Ray *rays [[buffer(4)]],
                           device Result *out [[buffer(5)]],
                           constant Params &cfg [[buffer(6)]],
                           uint id [[thread_position_in_grid]]) {
  if (id >= cfg.count) return;
  uint p = id % cfg.pairs;
  device const Ray &ray = rays[id/cfg.pairs];
  int index = ray.cell < 0 ? -1 : directory[uint(ray.cell)*cfg.pairs+p];
  if (index >= 0) {
    device const Fit &fit = fits[index];
    float v[9] = {};
    for (int i=0; i<35; ++i)
      for (int j=0; j<9; ++j) v[j] += ray.basis[i]*fit.c[i][j];
    float glassClear = abs(v[4]-1)-(2*fit.glassError+.002f);
    float irisClear = abs(v[5]-cfg.iris)-(2*fit.irisError+.002f);
    if (abs(glassClear)<.00002f || abs(irisClear)<.0002f) {
      out[id].status = retry;
      return;
    }
    if (glassClear>0 && irisClear>0) {
      if (v[4]>1 || v[5]>cfg.iris) {
        out[id].status = blocked;
        return;
      }
      float2 x = float2(v[0],v[2])*ray.flipX, y = float2(v[1],v[3])*ray.flipY;
      float2 a = ray.cosine*x-ray.sine*y, b = ray.sine*x+ray.cosine*y;
      float3 entrance(ray.entrancePower[0],ray.entrancePower[1],ray.entrancePower[2]);
      out[id] = exit_ray(float4(a.x,b.x,a.y,b.y),entrance*float3(v[6],v[7],v[8]));
      return;
    }
  }
  out[id] = trace_pair(glass,cfg,pairs[p],ray);
}
)MSL"
