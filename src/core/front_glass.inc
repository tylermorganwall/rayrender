// Two-surface attachments. Scene-to-film z increases in mm, front vertex at z=0.
RAY_GLASS_CODE(
struct GlassAttachment {
  float front, back, thickness, gap, radius, index;
  int facets;
  float slope, angle;
};
struct GlassRay { float x, y, z, dx, dy, dz; };
inline float facet_angle(GlassAttachment m, float x, float y) {
  float step = 6.28318530718f / m.facets;
  return m.angle + step * floor((atan2(y,x) - m.angle)/step + .5f);
}
// The pyramid is the intersection of the inward half-spaces of its facets.
// Starting inside, the first exit is the nearest plane that the ray leaves.
inline float exit_facet(GlassAttachment m, GlassRay r, GLASS_THREAD float &gx, GLASS_THREAD float &gy) {
  float hit = 1e30f;
  for (int i=0; i<m.facets; ++i) {
    float a = m.angle + i * (6.28318530718f / m.facets);
    float sx = m.slope*cos(a), sy = m.slope*sin(a);
    float rate = r.dz - sx*r.dx - sy*r.dy;
    if (rate >= 0) continue;
    float t = (sx*r.x + sy*r.y - r.z)/rate;
    if (t < hit) { hit = t; gx = sx; gy = sy; }
  }
  return hit;
}
inline bool reverse_glass(GlassAttachment m, GLASS_THREAD GlassRay &r) {
  for (int i=1; i>=0; --i) {
    if (r.dz >= 0) return false;
    float z = i ? m.thickness : 0.f;
    float radius = i ? m.back : m.front;
    float nx=0, ny=0, nz=-1, t;
    if (!i && m.facets) {
      t = exit_facet(m, r, nx, ny);
      float length = sqrt(1 + nx*nx + ny*ny);
      nx /= length; ny /= length; nz /= length;
    } else if (radius == 0) {
      t = (z-r.z)/r.dz;
    } else {
      // Work in the vertex frame to avoid cancellation for weak diopters.
      float h = r.z - z;
      float b = r.x*r.dx + r.y*r.dy + (h-radius)*r.dz;
      float c = r.x*r.x + r.y*r.y + h*(h-2*radius);
      float disc = b*b-c;
      if (disc < 0) return false;
      float root = copysign(sqrt(disc), r.dz*radius);
      t = b*root < 0 && root != b ? c/(root-b) : -b-root;
      nx = (r.x+t*r.dx)/fabs(radius); ny = (r.y+t*r.dy)/fabs(radius);
      nz = (h-radius+t*r.dz)/fabs(radius);
    }
    if (!(t >= -1e-5f && t < 1e30f)) return false;
    r.x += t*r.dx; r.y += t*r.dy; r.z += t*r.dz;
    if (r.x*r.x+r.y*r.y > m.radius*m.radius) return false;
    float ci = -(nx*r.dx+ny*r.dy+nz*r.dz);
    if (ci < 0) { nx=-nx; ny=-ny; nz=-nz; ci=-ci; }
    float eta = i ? 1/m.index : m.index;
    float ct2 = 1-eta*eta*(1-ci*ci);
    if (ct2 <= 0) return false;
    float k = eta*ci - sqrt(ct2);
    r.dx = eta*r.dx+k*nx; r.dy = eta*r.dy+k*ny; r.dz = eta*r.dz+k*nz;
  }
  return true;
}
)
