// Compiled on the host and embedded into the Metal camera source.
// Galilean converter. Vertex positions in mm increase toward the sensor.
RAY_ADAPTER_CODE(
struct AdapterRay { float x,y,z, dx,dy,dz; };
// Radii give focal lengths -2R and +2R*s. The air space plus
// the two reduced glass thicknesses equal their signed sum at infinity.
inline float converter_radius(float squeeze) {
  // Keep the 43 mm rear cylinder within its 6 mm center thickness,
  // and leave a positive air gap as the squeeze approaches unity.
  float radius = squeeze < 1.1f ? 3.f/(squeeze-1) : 30.f;
  return radius*squeeze < 42.f ? 42.f/squeeze : radius;
}
inline float adapter_vertex(int i, float squeeze, float travel = 0.f) {
  // The rear element stays 3 mm ahead of the objective. Moving the front
  // element changes only the air gap between the two flat faces.
  float last = 2*converter_radius(squeeze)*(squeeze-1) + 8.f/3 + travel;
  return i == 0 ? 0.f : i == 1 ? 2.f : i == 2 ? last-6.f : last;
}
inline float adapter_radius(int i, float squeeze) {
  float r = converter_radius(squeeze);
  return i == 0 ? -r : i == 3 ? -r*squeeze : 0.f;
}
inline float adapter_diameter(int i) { return i < 2 ? 32.f : 43.f; }
inline float adapter_length(float squeeze, float travel = 0.f) { return adapter_vertex(3,squeeze,travel) + 3.f; }
inline bool reverse_adapter(ADAPTER_THREAD AdapterRay &ray, int axis, float squeeze, float travel) {
  for (int i = 3; i >= 0; --i) {
    float radius = adapter_radius(i,squeeze), z = adapter_vertex(i,squeeze,travel);
    float t, nx = 0, ny = 0, nz = 1;
    if (ray.dz >= 0) return false;
    if (radius == 0) {
      t = (z - ray.z) / ray.dz;
    } else {
      float u = axis == 1 ? ray.x : ray.y;
      float v = axis == 1 ? ray.dx : ray.dy;
      float offset = ray.z - z - radius;
      float a = v*v + ray.dz*ray.dz, b = u*v + offset*ray.dz;
      float disc = b*b-a*(u*u+offset*offset-radius*radius);
      if (disc < 0) return false;
      t = (-b-sqrt(disc))/a;
      float n = (u+t*v)/fabs(radius);
      nx = axis == 1 ? n : 0; ny = axis == 2 ? n : 0;
      nz = (offset+t*ray.dz)/fabs(radius);
    }
    if (!(t >= 0)) return false;
    ray.x += t*ray.dx; ray.y += t*ray.dy; ray.z += t*ray.dz;
    float diameter = adapter_diameter(i);
    if (4*(ray.x*ray.x+ray.y*ray.y) > diameter*diameter) return false;
    float ci = -(nx*ray.dx+ny*ray.dy+nz*ray.dz);
    if (ci < 0) { nx = -nx; ny = -ny; nz = -nz; ci = -ci; }
    float eta = i % 2 == 0 ? 1.5f : 1.f/1.5f;
    float ct2 = 1-eta*eta*(1-ci*ci);
    if (ct2 <= 0) return false;
    float k = eta*ci-sqrt(ct2);
    ray.dx = eta*ray.dx+k*nx; ray.dy = eta*ray.dy+k*ny; ray.dz = eta*ray.dz+k*nz;
  }
  return true;
}
)
