// GPL-2.0-or-later. Stand-alone tests for conservative sphere sections.
#include "../src/wind_bed.h"
#include <cassert>
#include <cstdio>
#include <numeric>
using namespace KamathWind;
int main(){
  for(double dz:{.5,.25,.125,.0625,.03125}){
    BedSlices a(dz,.1,12);
    for(double z:{.5,1.,2.1234,3.99999,5.82}){
      for(double r:{.1,.2,.5}){
        std::fill(a.local.begin(),a.local.end(),0.);
        a.deposit(z,r);
        assert(std::abs(std::accumulate(a.local.begin(),a.local.end(),0.)-4*pi*r*r*r/3)<1.e-13);
        for(double v:a.local)assert(v>=0);
      }
    }
    std::fill(a.local.begin(),a.local.end(),0.);
    a.deposit(0.,.5); // half the sphere is outside the domain
    assert(std::abs(std::accumulate(a.local.begin(),a.local.end(),0.)-pi/12)<1.e-13);
    a.deposit(12.,.5);
    assert(std::abs(std::accumulate(a.local.begin(),a.local.end(),0.)-pi/6)<1.e-13);
    // A known bracket with a dilute upper layer.
    for(int j=0;j<a.n;j++)a.total[j]=dz*(j*dz<4?.15:.05);
    auto b=a.read(1.,.8,1.);
    assert(b.valid&&std::abs(b.h-4.)<1.e-12&&b.gaps==0);
    a.total[int(8/dz)]=dz*.25;
    assert(a.read(1.,.8,1.).h==b.h);
    if(dz<=.25){
      a.total[int(2/dz)]=0.;
      auto bridged=a.read(1.,.8,1.);
      assert(bridged.valid&&bridged.gaps==1&&bridged.h==b.h);
    }
    for(int j=0;j<a.n;j++)if(j*dz>=7&&j*dz<9)a.total[j]=.5*dz;
    assert(!a.read(1.,.8,1.).valid);
    std::fill(a.total.begin(),a.total.end(),0.);
    assert(!a.read(1.,.8,1.).valid);
    std::fill(a.total.begin(),a.total.end(),.5*dz);
    assert(!a.read(1.,.8,1.).valid);
  }
  std::puts("V6 sphere volume, clipping, bracket, gaps and disconnected-bed checks passed");
}
