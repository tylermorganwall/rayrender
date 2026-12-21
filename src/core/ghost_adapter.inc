// Compiled on the host and embedded into the Metal camera source.
// Galilean 1.5x converter. Vertex positions in mm increase toward the sensor.
RAY_ADAPTER_CODE(
struct AdapterRay { float x,y,z, dx,dy,dz; };
inline float adapter_vertex(int i) {
  return i == 0 ? 0.f : i == 1 ? 2.f : i == 2 ? 26.6666667f : 32.6666667f;
}
inline float adapter_radius(int i) { return i == 0 ? -30.f : i == 3 ? -45.f : 0.f; }
inline float adapter_diameter(int i) { return i < 2 ? 32.f : 43.f; }
inline float adapter_length() { return adapter_vertex(3) + 3.f; }
inline bool reverse_adapter(ADAPTER_THREAD AdapterRay &ray, int axis) {
  for (int i = 3; i >= 0; --i) {
    float radius = adapter_radius(i), z = adapter_vertex(i);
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
