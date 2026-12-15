// GPL-2.0-or-later. V6.5 grid, area-weighted sampling and momentum regressions.
#include "../src/footprint.h"
#include <cassert>
#include <iostream>
using namespace KamathWind;
int main(){
  const double rho=1.225,d=.0002,r=d/2,top=.2144344125;
  for(int split:{1,2}){
    const int n=518*split;
    AirColumn a(n,.30/n,rho,1.8702e-5,d/30,.4,split);
    assert(a.edge.front()==0. && a.edge.back()==.30);
    for(int j=0;j<n;j++){
      assert(a.index(a.edge[j])==j && a.edge[j+1]>a.edge[j]);
      if(j%split==0)assert(a.edge[j]==grid518[j/split]);
      if(j>0){
        const double ratio=(a.edge[j+1]-a.edge[j])/(a.edge[j]-a.edge[j-1]);
        assert(ratio>=1.-1.e-10 && ratio<1.02);
      }
    }
    const double h=.00351906;
    assert(a.initialize(h,top));
    assert(std::abs(std::accumulate(a.mass.begin(),a.mass.end(),0.)-rho*(.30-h))<1e-13);
    std::vector<double> bin(n,0.);
    for(int j=a.first;j<n;j++)a.u[j]=1000*(a.center(j)-h);
    Shelter s;
    Footprint f;
    for(double z:{h,h+.5*d,h+5*d,.014,.1,.266,.288}){
      assert(f.prepare(z,r,12,s,a));
      assert(f.start>=a.first && f.start+int(f.w.size())<=n);
      if(z>h)assert(std::abs(f.U-1000*(z-h))<1.e-9);
      if(z==h)assert(f.U>0 && f.U<1000*r);
      if(z==h+5*d)assert(f.w.size()>=size_t(2*split));
      for(double x:f.w)assert(x>=0);
      assert(std::abs(std::accumulate(f.w.begin(),f.w.end(),0.)-1.)<1.e-14);
      std::fill(bin.begin(),bin.end(),0.);
      f.deposit(bin,-.12);
      assert(std::abs(std::accumulate(bin.begin(),bin.end(),0.)+.12)<1.e-14);
    }
    s.add(d,0.,-r,r,r,1.5*d,-10*d);
    assert(f.prepare(h+5*d,r,12,s,a) && f.U>1000*5*d);
    const auto cap=s.visible(h+5*d,r,h,12,exposure(h+5*d,r,h));
    assert(cap.fraction>0. && cap.fraction<1.);
    assert(a.initialize(h,top));
    for(int k=1;k<=800;k++){
      const double t=k*1e-5,bed=h+.45*d*std::sin(2*pi*t/.004);
      const double before=a.momentum();
      const double kick=pressure_kick(t,1e-5,0,.004,.1);
      std::fill(bin.begin(),bin.end(),0.);
      assert(f.prepare(a.bed+d,r,12,s,a));
      f.deposit(bin,.08);
      const auto step=a.advance(1e-5,bed,top,bin.data(),1e-6,40,kick);
      assert(step.converged && step.remap_error<1.e-12);
      const double balance=a.momentum()-before-step.remap_check-
        rho*(.30-bed)*kick-1e-5*(top-a.face[a.first]-.08);
      assert(std::abs(balance)<4e-12);
    }
    std::cout<<"V6.5: "<<n<<" cells, moving interface and area coupling OK\n";
  }
}
