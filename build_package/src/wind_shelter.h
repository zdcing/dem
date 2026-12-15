// GPL-2.0-or-later. V6.1. Flow direction +x. All projected areas normal to x.
#ifndef AEOLMP_WIND_SHELTER_H
#define AEOLMP_WIND_SHELTER_H
#include "wind_bed.h"
namespace KamathWind {
struct BedDiagnostics {
  double bulk=0,half=0,gradient=0,p05=0,p10=0,p15=0;
  bool reliable=false;
  // Use a fixed interior slab tied to the settled bed, not the chosen phi.
  bool measure(const BedSlices &b,double area,double base,double ref,double d) {
    auto get=[&](double threshold){
      auto r=b.read(area,base,d,threshold);
      return r.valid?r.h:0.;
    };
    p05=get(.05);p10=get(.10);p15=get(.15);
    const double lo=base+.25*(ref-base),hi=base+.75*(ref-base);
    if(!(hi>lo && hi<b.n*b.dz))return false;
    bulk=0;
    for(int j=int(lo/b.dz);j<b.n && j*b.dz<hi;++j){
      double length=std::min(hi,(j+1)*b.dz)-std::max(lo,j*b.dz);
      bulk+=length*b.total[j]/(area*b.dz*(hi-lo));
    }
    half=bulk>0 && bulk<=1?get(.5*bulk):0.;
    // Spatial secant over ~0.5d, near the connected surface only. No temporal filtering.
    int k=std::max(1,int(std::round(.25*d/b.dz)));
    double best=0.;gradient=0.;
    if(half>0.)for(int j=k;j+k<b.n;j++){
      const double z=(j+.5)*b.dz;
      if(z<base || std::abs(z-half)>.75*d)continue;
      const double drop=b.total[j-k]-b.total[j+k];
      if(drop>best){best=drop;gradient=z;}
    }
    reliable=hi-lo>=3*d && half>hi+d && gradient>0 && bulk>=.3 && bulk<=.8;
    return p05>0 && p10>0 && p15>0 && half>0 && gradient>0;
  }
};
struct Shelter {
  struct Disk {double y,z,r,w;};
  struct Edge {double y,w;};
  std::vector<Disk> disks;
  std::vector<Edge> edges;
  std::vector<double> active;
  void add(double dx,double dy,double dz,double r,double other,double reach,double floor){
    if(dx<=0 || dx>=reach || dz+other<=floor ||
       dy*dy+dz*dz>=(r+other)*(r+other))return;
    // Full geometric blockage until one sum of radii or 2/3 of the reach.
    // Cubic taper removes a discontinuity as a neighbour leaves the search.
    const double near=std::min(r+other,reach*(2./3.));
    const double s=std::max(0.,(dx-near)/(reach-near));
    const double w=(1.-s)*(1.-s)*(1.+2*s);
    if(w>0)disks.push_back({dy,dz,other,w});
  }
  // Sweep the union at one height. Overlaps use the strongest attenuation once.
  double blocked(double z,double half){
    edges.clear();
    for(const auto &q:disks){
      const double a=q.r*q.r-(z-q.z)*(z-q.z);
      if(a<=0)continue;
      double span=std::sqrt(a);
      const double lo=std::max(-half,q.y-span),hi=std::min(half,q.y+span);
      if(hi>lo){edges.push_back({lo,q.w});edges.push_back({hi,-q.w});}
    }
    if(edges.empty())return 0.;
    if(edges.size()==2)return (edges[1].y-edges[0].y)*edges[0].w;
    std::sort(edges.begin(),edges.end(),[](const Edge&a,const Edge&b){
      return a.y==b.y?a.w>b.w:a.y<b.y;});
    active.clear();double prev=-half,loss=0.;
    for(const auto&e:edges){
      if(!active.empty())loss+=(e.y-prev)*(*std::max_element(active.begin(),active.end()));
      if(e.w>0)active.push_back(e.w);
      else active.erase(std::find(active.begin(),active.end(),-e.w));
      prev=e.y;
    }
    return loss;
  }
  Exposure visible(double z,double r,double air,int strips,Exposure clear){
    if(disks.empty() || clear.fraction<=0)return clear;
    const double floor=std::max(-r,air-z),step=(r-floor)/strips;
    double sum=0,open=0,moment=0,fullMoment=0;
    for(int k=0;k<strips;k++){
      const double h=floor+(k+.5)*step;
      const double half=std::sqrt(std::max(0.,r*r-h*h));
      const double width=std::max(0.,2*half-blocked(h,half));
      sum+=2*half;open+=width;moment+=width*h;fullMoment+=2*half*h;
    }
    if(open<=1.e-13*sum)return {0.,air};
    if(open>=sum)return clear;
    // Apply the quadrature correction relative to the exact unblocked cap.
    const double center=clear.z+moment/open-fullMoment/sum;
    return {clear.fraction*(open/sum),std::max(z+floor+.001*step,std::min(z+r,center))};
  }
};
}
#endif
