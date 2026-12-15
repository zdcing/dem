// GPL-2.0-or-later. Eulerian section volumes, independent of the air mesh.
#ifndef AEOLMP_WIND_BED_H
#define AEOLMP_WIND_BED_H
#include "wind_math.h"
namespace KamathWind {
struct BedReading {
  double h=0.,peak=0.,lo=0.,hi=0.;
  int gaps=0;
  bool valid=false;
};
struct BedSlices {
  double dz,threshold;
  int n;
  std::vector<double> local,total;
  BedSlices(double spacing,double phi,double height):
    dz(spacing),threshold(phi),n(int(std::ceil(height/dz))),local(n),total(n){}
  // Integral of pi*(r^2-z^2) over the part of each layer inside the sphere.
  void deposit(double z,double r){
    int j=std::max(0,int(std::floor((z-r)/dz)));
    const int last=std::min(n,int(std::ceil((z+r)/dz)));
    double a=std::max(-r,j*dz-z);
    for(;j<last;++j){
      const double b=std::min(r,(j+1)*dz-z);
      if(b>a)local[j]+=pi*(b-a)*std::max(0.,r*r-(a*a+a*b+b*b)/3.);
      a=b;
    }
  }
  // First persistent downward crossing attached to the rough substrate.
  // An isolated particle above the bed cannot become a new bed.
  BedReading read(double area,double base,double d) const {return read(area,base,d,threshold);}
  BedReading read(double area,double base,double d,double threshold) const {
    BedReading b;
    const double scale=1./(area*dz);
    const int start=std::max(0,int(base/dz-.5));
    auto phi=[&](int j){return total[j]*scale;};
    for(double v:total){
      if(!std::isfinite(v)||v<0)return b;
      b.peak=std::max(b.peak,v*scale);
    }
    if(start>=n-1||phi(start)<threshold)return b;
    const int confirm=std::max(1,int(std::ceil(.5*d/dz-1.e-10)));
    int begin=-1;
    for(int j=start+1;j<n;++j){
      if(phi(j)>=threshold){
        if(begin>=0)++b.gaps;
        begin=-1;
        continue;
      }
      if(begin<0)begin=j;
      if(j-begin+1<confirm)continue;
      b.lo=phi(begin-1);b.hi=phi(begin);
      b.h=(begin-.5+(b.lo-threshold)/(b.lo-b.hi))*dz;
      // Reject a disconnected thick dense slab instead of exposing a
      // second bed to the flow. Short, dilute airborne layers are allowed.
      int dense=0;
      for(int k=j+1;k<n;++k){
        dense=phi(k)>=std::max(.3,threshold)?dense+1:0;
        if(dense*dz>=d)return b;
      }
      b.valid=std::isfinite(b.h)&&b.h>=base;
      return b;
    }
    return b;
  }
};
}
#endif
