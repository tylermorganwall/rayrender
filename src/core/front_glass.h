#ifndef RAYRENDER_FRONT_GLASS_H
#define RAYRENDER_FRONT_GLASS_H
#include <cmath>
namespace frontglass {
using std::atan2;
using std::copysign;
using std::cos;
using std::fabs;
using std::floor;
using std::sin;
using std::sqrt;
#define GLASS_THREAD
#define RAY_GLASS_CODE(...) __VA_ARGS__
#include "front_glass.inc"
#undef RAY_GLASS_CODE
#undef GLASS_THREAD
}
#endif
