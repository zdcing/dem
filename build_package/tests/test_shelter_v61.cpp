// GPL-2.0-or-later. Standalone projection checks.
#include "../src/wind_shelter.h"
#include <cassert>
#include <iostream>
using namespace KamathWind;
int main(){
  Shelter s;
  auto view=[&](double h=-1.,int n=96){return s.visible(0,1,h,n,exposure(0,1,h));};
  assert(view().fraction==1 && view().z==0);
  assert(std::abs(view(0).fraction-.5)<1.e-12);
  assert(std::abs(view(0).z-4/(3*pi))<1.e-12);
  assert(view(1).fraction==0);
  // The centroid tends to 2/5 of the exposed cap height above the plane.
  for(double depth:{1.e-8,1.e-6,3.301e-6,1.e-5}){
    const auto cap=view(1.-depth);
    assert(cap.fraction>0. && std::abs((cap.z-(1.-depth))/depth-.4)<1.e-6);
    const double leading=4.*std::sqrt(2.)*std::pow(depth,1.5)/(3.*pi);
    assert(std::abs(cap.fraction/leading-1.)<2.e-6);
  }
  for(double dx:{-1.,0.,3.,4.})s.add(dx,0,0,1,1,3,-1);
  s.add(1,2,0,1,1,3,-1);
  assert(s.disks.empty());
  s.add(2,0,0,1,1,3,-1);
  assert(view().fraction==0);
  s.disks.clear();s.add(2.5,0,0,1,1,3,-1);
  assert(std::abs(view().fraction-.5)<1.e-12);
  s.add(2.5,0,0,1,1,3,-1);
  assert(std::abs(view().fraction-.5)<1.e-12);
  s.add(2,0,0,1,1,3,-1);
  assert(view().fraction==0);
  s.disks.clear();s.add(2,0,-1,1,1,3,-1);
  const auto v=view();
  const double overlap=2*pi/3-std::sqrt(3.)/2;
  assert(std::abs(v.fraction-(1-overlap/pi))<.0006);
  assert(std::abs(v.z-.5*overlap/(pi-overlap))<.001);
  assert(view(0).fraction==.5);
  s.add(2,0,1,1,1,3,-1);
  assert(std::abs(view().z)<1.e-12);
  assert(std::abs(view().fraction-(1-2*overlap/pi))<.001);
  std::reverse(s.disks.begin(),s.disks.end());
  assert(std::abs(view().z)<1.e-12);
  BedSlices b(.125,.1,14.);
  for(int j=0;j<b.n;j++)b.total[j]=j<80?.6*b.dz:0.;
  BedDiagnostics g;
  assert(g.measure(b,1.,.8,10.,1.) && g.reliable);
  assert(std::abs(g.bulk-.6)<1.e-12 && std::abs(g.half-10)<1.e-12);
  assert(g.p05>g.p10&&g.p10>g.p15&&g.p15>g.half);
  const auto h=g.half;b.threshold=.3;
  assert(g.measure(b,1.,.8,10.,1.) && g.half==h);
  std::cout<<"V6.1 projection and bed checks passed\n";
}
