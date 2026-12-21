// Independent double-precision scene-to-sensor tracer. No renderer headers.
// Columns of lens: radius, vertex z, n_before, n_after, diameter, powered axis.
// Signed path visits use a negative surface number at each reflection.
#include <Rcpp.h>
#include <cmath>
#include <algorithm>

// [[Rcpp::export]]
Rcpp::NumericMatrix audit_reference(Rcpp::NumericMatrix lens, Rcpp::NumericMatrix rays,
                                    Rcpp::IntegerVector path, double stop) {
  Rcpp::NumericMatrix out(rays.nrow(),16);
  for (int k=0; k<rays.nrow(); ++k) {
    double x=rays(k,0), y=rays(k,1), u=rays(k,2), v=rays(k,3);
    double dz=1/std::sqrt(1+u*u+v*v), dx=u*dz, dy=v*dz;
    const double front=lens(0,0);
    double r2=(lens(0,5)==2?0:x*x)+(lens(0,5)==1?0:y*y);
    if (front && r2>=front*front) continue;
    double sag=front ? front-std::copysign(std::sqrt(front*front-r2),front) : 0;
    double z=sag-dz;
    x-=dx; y-=dy;
    int step=1;
    double power=1,glass=0,iris=0,ix=0,iy=0;
    bool valid=true;
    for (int visit:path) {
      int i=std::abs(visit)-1, axis=int(lens(i,5));
      double r=lens(i,0), vertex=lens(i,1), nx=0,ny=0,nz=-1;
      out(k,11)=visit; out(k,12)=NA_REAL;
      double t=(vertex-z)/dz;
      if (r) {
        double ox=axis==2?0:x, oy=axis==1?0:y, oz=z-vertex-r;
        double vx=axis==2?0:dx, vy=axis==1?0:dy;
        double a=vx*vx+vy*vy+dz*dz, b=ox*vx+oy*vy+oz*dz;
        double disc=b*b-a*(ox*ox+oy*oy+oz*oz-r*r);
        if (disc<0) {valid=false; break;}
        t=(-b-std::copysign(std::sqrt(disc),dz*r))/a;
        nx=(ox+t*vx)/std::abs(r); ny=(oy+t*vy)/std::abs(r); nz=(oz+t*dz)/std::abs(r);
      }
      x+=t*dx; y+=t*dy; z+=t*dz;
      double rho=std::hypot(x,y), after=lens(i,3);
      if (t < -1e-7 || rho>(after?lens(i,4)*.5:stop)) {valid=false; break;}
      if (!after) {
        if (rho>=iris) {iris=rho; ix=x; iy=y;}
        continue;
      }
      glass=std::max(glass,2*rho/lens(i,4));
      double ci=-(dx*nx+dy*ny+dz*nz);
      if (ci<0) {ci=-ci; nx=-nx; ny=-ny; nz=-nz;}
      double eta=lens(i,2)/after;
      if (step<0) eta=1/eta;
      double ct2=1-eta*eta*(1-ci*ci), ct=std::sqrt(std::max(0.,ct2));
      out(k,12)=ct2;
      double rs=(eta*ci-ct)/(eta*ci+ct), rp=(eta*ct-ci)/(eta*ct+ci);
      double f=ct2<=0?1:(rs*rs+rp*rp)/2;
      if (visit<0) {
        dx+=2*ci*nx; dy+=2*ci*ny; dz+=2*ci*nz; power*=f; step=-step;
      } else {
        if (ct2<=0) {valid=false; break;}
        double h=eta*ci-ct;
        dx=eta*dx+h*nx; dy=eta*dy+h*ny; dz=eta*dz+h*nz; power*=1-f;
      }
    }
    if (!valid || dz<=0) continue;
    double t=(lens(lens.nrow()-1,1)-z)/dz;
    out(k,0)=1; out(k,1)=x+t*dx; out(k,2)=y+t*dy;
    out(k,3)=dx/dz; out(k,4)=dy/dz; out(k,5)=glass; out(k,6)=iris;
    out(k,7)=power; out(k,8)=ix; out(k,9)=iy; out(k,10)=sag;
    out(k,13)=x; out(k,14)=y; out(k,15)=z;
  }
  return out;
}

// Query the production converter in isolation with a supplied base exit.
namespace host_adapter {
using std::fabs;
using std::sqrt;
#define ADAPTER_THREAD
#define RAY_ADAPTER_CODE(...) __VA_ARGS__
#include "../../src/core/ghost_adapter.inc"
#undef RAY_ADAPTER_CODE
#undef ADAPTER_THREAD
}
// [[Rcpp::export]]
Rcpp::NumericVector audit_converter(double x,double y,double z,double u,double v,int axis) {
  double dz=-1/std::sqrt(1+u*u+v*v);
  host_adapter::AdapterRay ray{float(x),float(y),float(z),float(u*dz),float(v*dz),float(dz)};
  bool ok=host_adapter::reverse_adapter(ray,axis);
  return Rcpp::NumericVector::create(double(ok),ray.x,ray.y,ray.z,ray.dx/ray.dz,ray.dy/ray.dz);
}
