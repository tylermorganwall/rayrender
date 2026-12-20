// Scalar-only ABI shared by the host and Metal. Distances are in millimetres.
GHOST_LAYOUT(
struct Interface {
  float radius, vertexZ, aperture, before, after, coating;
  int cylinder;
};
struct Pair { int front, rear; };
struct Params { int surfaces, pairs; float iris; unsigned int count; };
struct Ray {
  float x, y, dx, dy;
  int cell;
  float cosine, sine, flipX, flipY;
  float entrancePower[3];
  float basis[35];
};
struct Fit { float c[35][9], glassError, irisError; };
struct Result {
  float x, y, dx, dy, red, green, blue;
  int status;
};
enum Status { retry = -1, blocked = 0, transmitted = 1 };
)
