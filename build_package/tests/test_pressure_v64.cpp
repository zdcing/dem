// GPL-2.0-or-later. Pressure forcing and exchange independent of LAMMPS.
#ifdef NDEBUG
#undef NDEBUG
#endif
#include "../src/wind_upper.h"
#include <cassert>
#include <cstdio>
using namespace KamathWind;
int main(){
  const double B=.10,T=.5,start=.00437,rho=1.225,h=.00351906,H=.30,dt=1e-5;
  double sum=0.,maxerr=0.;
  auto primitive=[&](double t){return B*std::sin(2*pi*std::max(0.,t-start)/T);};
  for(int n=1;n<=1000;n++){
    const double t=n*.0005;
    double k=pressure_kick(t,.0005,start,T,B);
    sum+=k;
    maxerr=std::max(maxerr,std::abs(sum-primitive(t)));
  }
  assert(maxerr<1e-13&&pressure_kick(start,dt,start,T,B)==0.);
  assert(pressure_a(start, start,T,B)>0. && pressure_a(start+T/2,start,T,B)<0.);
  assert(std::abs(pressure_kick(start+T,T,start,T,B))<1e-14);
  const double top=rho*(.412*.412+.103*.103/2);
  assert(std::abs(mean_top(start+T,T,start,T,.412,.103,rho)-top)<1e-14);
  AirColumn a(1500,H/1500,rho,1.8702e-5,.0002/30);
  assert(a.initialize(h,top));
  std::vector<double> f(a.n,0.);
  for(double acc:{1.25,-1.25,0.}){
    // Opposing traction exactly cancels body force in every wet cell, including the cut.
    for(int j=a.first;j<a.n;j++)f[j]=rho*((j+1)*a.dz-std::max(j*a.dz,h))*acc;
    auto u=a.u;
    auto s=a.advance(dt,h,top,f.data(),1.e-8,40,acc*dt);
    assert(s.converged&&u==a.u&&std::abs(s.grains-s.pressure)<1.e-16);
    assert(std::abs(s.pressure-rho*(H-h)*acc*dt)<1e-16);
  }
  std::fill(f.begin(),f.end(),0.);
  for(double acc:{1.25,-1.25}){
    double p=a.momentum();
    auto s=a.advance(dt,h,top,f.data(),1.e-9,40,acc*dt);
    assert(s.converged && s.grains==0.);
    assert(std::abs(a.momentum()-p-dt*(top+rho*(H-h)*acc)+s.wall)<1e-13);
  }
  std::printf("Pressure integration max error %.9g m/s; cut cells, signed force and exchange passed\n",maxerr);
}
