// Paraxial front attachments, shared by the CPU and Metal camera kernels.
// Positions are metres at the attachment plane. Directions may be unnormalized.
RAY_FRONT_CODE(
enum FrontKind { front_none, front_split, front_closeup, front_cylinder, front_strip,
                 front_halo, front_afocal, front_prism };
struct FrontModel {
  int kind;
  float nx, ny, offset, power, size, magnification, deviation;
  int facets;
};
struct FrontHit { float x, y, dx, dy; bool changed; };
inline FrontHit transfer_front_ray(FrontModel m, float x, float y, float dx, float dy, float dz) {
  FrontHit out = {x, y, dx, dy, false};
  if (m.kind == front_afocal) {
    if (m.magnification == 1) return out;
    // Reciprocal pupil and slope scaling preserves the paraxial optical invariant.
    out.x *= m.magnification;
    out.y *= m.magnification;
    out.dx /= m.magnification;
    out.dy /= m.magnification;
  } else if (m.kind == front_prism) {
    if (m.deviation == 0) return out;
    float sector = 6.28318530718f / m.facets;
    float azimuth = atan2(y*m.nx - x*m.ny, x*m.nx + y*m.ny);
    float facet = sector * floor(azimuth/sector + .5f);
    float c = cos(facet), s = sin(facet);
    out.dx -= m.deviation * (m.nx*c - m.ny*s) * dz;
    out.dy -= m.deviation * (m.ny*c + m.nx*s) * dz;
  } else {
    if (m.power == 0) return out;
    float u = x*m.nx + y*m.ny - m.offset;
    if ((m.kind == front_split && u < 0) ||
        (m.kind == front_strip && fabs(u) > .5f*m.size) ||
        (m.kind == front_halo && x*x + y*y < .25f*m.size*m.size)) return out;
    float px = x - m.nx*m.offset, py = y - m.ny*m.offset;
    if (m.kind == front_cylinder) { px = u*m.nx; py = u*m.ny; }
    out.dx -= m.power * px * dz;
    out.dy -= m.power * py * dz;
  }
  out.changed = true;
  return out;
}
)
