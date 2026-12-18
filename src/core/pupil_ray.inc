// Compiled as C++ on the host and embedded in the Metal shader source.
// All distances are metres. Tilt components are slopes of the lens normal.
RAY_PUPIL_CODE(
struct PupilModel {
  float squeeze, swirl, vignette, spherical;
  float curvature, apodization, obstruction, shape;
  float tiltX, tiltY, shiftX, shiftY;
};
struct PupilRay {
  float ox, oy, oz, dx, dy, dz, weight;
};
// Coordinates and error are in units of the current stop radius. A negative
// result asks the glass tracer to resolve a hit near an edge of the mask.
inline float pupil_mask_test(float x, float y, float shape, float error) {
  constexpr float pi = 3.14159265359f;
  float r2 = x*x + y*y;
  if (shape == -1) { // Five-point Waterhouse star with alternating vertex radii.
    float a = fabs(fmod(atan2(y,x) + 2.5f*pi, 2*pi/5) - pi/5);
    float normal = sin(pi/5-a) + .45f*sin(a);
    float edge = .45f*sin(pi/5) / normal;
    // The unnormalized edge normal has length less than one.
    if (error > 0 && fabs(edge-sqrt(r2))*normal <= error) return -1.f;
    return r2 <= edge*edge ? 1.f : 0.f;
  }
  if (shape == -2) {
    x *= 1.25f; y = y*1.25f + .1f;
    float q = x*x+y*y-1;
    float value = q*q*q - x*x*y*y*y;
    // On the unit disc the transformed radius is at most 1.35. The
    // gradient norm is bounded by 1.25*(6*1.35 + 5*1.35^4) < 32.
    if (error > 0 && fabs(value) <= 32*error) return -1.f;
    return value <= 0 ? 1.f : 0.f;
  }
  if (shape == -3) { // A central opening surrounded by eight smaller holes.
    if (error > 0 && fabs(r2-.12f) <= 2*error) return -1.f;
    if (r2 < .12f) return 1.f;
    float a = atan2(y,x), sector = 2*pi/8;
    float delta = a-sector*floor(a/sector+.5f);
    float hole = r2+.49f-1.4f*sqrt(r2)*cos(delta);
    if (error > 0 && fabs(hole-.038f) <= 3.4f*error) return -1.f;
    return hole < .038f ? 1.f : 0.f;
  }
  if (shape >= 3) { // Regular polygon inscribed in the circular stop.
    float halfSector = pi/shape;
    float a = fmod(atan2(y,x) + 2.5f*pi, 2*halfSector) - halfSector;
    float clearance = cos(halfSector) - sqrt(r2)*cos(a);
    if (error > 0 && fabs(clearance) <= error) return -1.f;
    return clearance >= 0 ? 1.f : 0.f;
  }
  return 1.f;
}
inline float pupil_mask(float x, float y, float shape) {
  return pupil_mask_test(x, y, shape, 0.f);
}
// The fit folds each field into the positive half of its radial frame.
// Undo the reflection and rotation before testing a camera-fixed opening.
inline float fitted_pupil_mask(float radial, float tangential, float tangent,
                               float cs, float sn, float radius, float shape, float error) {
  if (tangent < 0) tangential = -tangential;
  return pupil_mask_test((cs*radial-sn*tangential)/radius,
                         (sn*radial+cs*tangential)/radius, shape, error/radius);
}
inline PupilRay sample_camera_pupil(PupilModel m, float fx, float fy, float diagonal,
                                    float u, float v, float focal, float spacing,
                                    float radius, float fullRadius) {
  constexpr float pi = 3.14159265359f;
  PupilRay ray = {};
  if (radius <= 0) return ray;
  float r = sqrt(u), a = 2*pi*v;
  float x = r*cos(a), y = r*sin(a);
  float opening = radius/fullRadius;
  float rho2 = u*opening*opening;
  if (rho2 < m.obstruction*m.obstruction || !pupil_mask(x,y,m.shape)) return ray;
  float hx = 2*fx/diagonal, hy = 2*fy/diagonal, field2 = hx*hx + hy*hy;
  // A second circular barrel stop clips the outer part of the off-axis pupil.
  float bx = x*opening + m.vignette*hx, by = y*opening + m.vignette*hy;
  if (m.vignette > 0 && bx*bx+by*by > 1) return ray;
  float k = 1/(1 + m.swirl*field2*opening*opening);
  if (field2 > 0 && m.swirl > 0) {
    float radial = (k-1)*(x*hx+y*hy)/field2;
    x += radial*hx; y += radial*hy;
  }
  // squeeze is the X:Y stretch ratio of the square-pixel output to the gate.
  float stretchX = m.squeeze >= 1 ? m.squeeze : 1.f;
  float stretchY = m.squeeze >= 1 ? 1.f : 1.f/m.squeeze;
  x *= radius/stretchX; y *= radius/stretchY;
  float normalZ = 1/sqrt(1 + m.tiltX*m.tiltX + m.tiltY*m.tiltY);
  float nx = m.tiltX*normalZ, ny = m.tiltY*normalZ;
  float ux = 1/sqrt(1 + m.tiltX*m.tiltX), uz = -m.tiltX*ux;
  float px = ux*x + ny*uz*y, py = (normalZ*ux-nx*uz)*y, pz = uz*x-ny*ux*y;
  float cx = m.shiftX-fx*stretchX, cy = m.shiftY-fy*stretchY;
  float conjugate = nx*cx + ny*cy + normalZ*spacing;
  if (conjugate <= 0) return ray;
  // Gaussian imaging in the tilted lens basis. Differing incident axial
  // distances place the object conjugates on a Scheimpflug plane.
  float power = 1/focal - 1/conjugate;
  power += (m.curvature*field2 - m.spherical*rho2)/focal;
  ray.ox = m.shiftX+px; ray.oy = m.shiftY+py; ray.oz = spacing+pz;
  ray.dx = cx/conjugate-power*px; ray.dy = cy/conjugate-power*py;
  ray.dz = spacing/conjugate-power*pz;
  float cosine2 = conjugate*conjugate/(cx*cx+cy*cy+spacing*spacing);
  ray.weight = pi*radius*radius/(spacing*spacing)*cosine2*cosine2*k/(stretchX*stretchY);
  if (m.apodization > 0) ray.weight *= exp(-m.apodization*rho2);
  return ray;
}
)
