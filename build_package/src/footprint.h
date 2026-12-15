// GPL-2.0-or-later. Weight the incoming air velocity and outgoing
// horizontal impulse by the SAME open projected area. A strip can straddle
// multiple cells, including the partial bottom cell. Rebuild per DEM kick.
#pragma once
#include "wind_upper.h"
#include "wind_shelter.h"
namespace KamathWind {
struct Footprint {
  int start=0;
  std::vector<double> w;
  double U=0.;
  bool prepare(double z,double r,int strips,Shelter &s,const AirColumn &a){
    w.clear();U=0;
    const double floor=std::max(-r,a.bed-z),step=(r-floor)/strips;
    if(step<=0 || z>a.edge.back()-r)return false;
    start=std::max(a.first,a.index(z+floor));
    double sum=0.;
    for(int k=0;k<strips;k++){
      const double h=floor+(k+.5)*step;
      const double half=std::sqrt(std::max(0.,r*r-h*h));
      const double width=std::max(0.,2*half-s.blocked(h,half));
      if(width<=0)continue;
      double lo=std::max(a.bed,z+floor+k*step),hi=std::min(a.edge.back(),z+floor+(k+1)*step);
      for(int j=std::max(start,a.index(lo));j<a.n&&a.edge[j]<hi;j++){
        const double l=std::max(a.edge[j],lo),b=std::min(a.edge[j+1],hi);
        if(b<=l)continue;
        if(int(w.size())<=j-start)w.resize(j-start+1,0.);
        const double q=(b-l)*width;
        w[j-start]+=q;
        sum+=q;U+=q*speed_at(a,.5*(b+l));
      }
    }
    if(!(sum>0))return false;
    for(auto &q:w)q/=sum;
    U/=sum;
    return std::isfinite(U);
  }
  void deposit(std::vector<double> &v,double f)const{
    for(int j=0;j<int(w.size());j++)v[start+j]+=f*w[j];
  }
};
}
