// GPL-2.0-or-later. Stand-alone verification, independent of LAMMPS.
#include "../src/wind_unsteady.h"
#include <cassert>
#include <cstdio>
using namespace KamathWind;

void analytic_diffusion(){
  // No turbulence. A sine perturbation vanishes at the wall and has
  // zero gradient at the top. Its discrete backward Euler decay is exact.
  constexpr int n=50;
  const double dz=1./n,dt=.01,mu=.1,k=pi/2;
  AirColumn a(n,dz,1.,mu,.01,0.);
  std::vector<double> g(n,0.);
  assert(a.initialize(0.,mu));
  for(int j=0;j<n;j++)a.u[j]+=.5*std::sin(k*a.center(j));
  for(int m=0;m<100;m++){
    auto s=a.advance(dt,0.,mu,g.data(),1.e-10,40);
    assert(s.converged&&std::abs(s.residual)<1.e-12);
  }
  double exact=std::exp(-mu*k*k),discrete=std::pow(1+4*mu*dt*std::pow(std::sin(k*dz/2)/dz,2),-100.);
  double err=0.;
  for(int j=0;j<n;j++){
    double z=a.center(j),v=.5*std::sin(k*z);
    assert(std::abs(a.u[j]-z-v*discrete)<1.e-11);
    err=std::max(err,std::abs(a.u[j]-z-v*exact));
  }
  assert(err<2.e-4);
  std::printf("laminar diffusion: max error vs continuum %.9g m/s\n",err);
}
void conservation(){
  AirColumn a(100,.0002,1.225,1.8702e-5,.0002/30);
  std::vector<double> g(100,0.);
  assert(a.initialize(.00355,.2));
  auto u=a.u;
  auto s=a.advance(1.e-5,.00355,.2,g.data(),1.e-8,40);
  assert(s.converged&&u==a.u&&std::abs(s.residual)<1.e-14);
  g[17]=.1;g[22]=-.03;
  for(double h:{.00401,.00372,.00371,.0036,.00353}){
    double prev=a.momentum();
    s=a.advance(1.e-5,h,.2,g.data(),1.e-7,40);
    assert(s.converged&&std::abs(s.residual)<1.e-12);
    assert(std::abs(s.grains-7.e-7)<1.e-16);
    assert(std::abs(a.momentum()-prev-s.top+s.wall+s.grains-s.remap)<1.e-12);
    AirColumn ref(100,.0002,1.225,1.8702e-5,.0002/30);
    assert(ref.initialize(h,.2));
    for(int j=a.first;j<a.n;j++)assert(a.quad[j]==ref.quad[j]&&a.linear[j]==ref.linear[j]);
  }
  assert(a.at(a.bed)==0&&a.at(.02)==a.u.back());
  // Force a sign reversal. It must survive in the constitutive relation.
  g[17]=100.;
  s=a.advance(1.e-5,a.bed,.2,g.data(),1.e-7,40);
  assert(s.converged&&s.min_tau<0.&&std::abs(s.residual)<1.e-12);
  assert(!a.advance(0.,a.bed,.2,g.data(),1.e-6,40).converged);
  assert(!a.advance(1.e-5,a.bed,.2,g.data(),1.e-8,1).converged);
  std::puts("steady profile, moving bed, signed shear, impulse closure and error paths passed");
}
struct Response{double amp,lag;};
Response periodic(double period,double dt,bool extended=false){
  const double rho=1.225,dm=.0002,bed=.0035;
  AirColumn a(1000,dm,rho,1.8702e-5,dm/30);
  std::vector<double> g(a.n,0.);
  assert(a.initialize(bed,rho*.412*.412));
  const int n=std::lround(period/dt);
  double x=0,y=0,worst=0,mean=0;
  const int cycles=extended?int(40/period):12;
  // For the extended test, spin up 40 s with a coarser air step,
  // then compare one period from identical states at the two fine steps.
  if(extended){
    const int spin=int(period/.0005);
    for(int i=1;i<=cycles*spin;i++){
      double us=.412+.103*std::sin(2*pi*(i%spin)/spin);
      auto s=a.advance(.0005,bed,rho*us*us,g.data(),1.e-7,40);
      assert(s.converged);
    }
  }
  for(int i=1;i<=(extended?1:cycles)*n;i++){
    double theta=2*pi*(i%n)/n,us=.412+.103*std::sin(theta);
    auto s=a.advance(dt,bed,rho*us*us,g.data(),1.e-7,40);
    assert(s.converged);
    worst=std::max(worst,std::abs(s.residual));
    if(extended||i>11*n){
      double v=a.at(bed+5*dm);
      mean+=v/n;x+=2*v*std::sin(theta)/n;y+=2*v*std::cos(theta)/n;
    }
  }
  Response r{std::hypot(x,y),std::atan2(-y,x)*180/pi};
  std::printf("T=%.2f s dt=%.8f s cycle=%d U5d_mean=%.9f m/s amp=%.9f m/s lag=%.6f deg max_step_budget=%.4g Pa.s\n",
              period,dt,extended?cycles+1:cycles,mean,r.amp,r.lag,worst);
  assert(r.amp>1e-5&&r.amp<mean);
  return r;
}
int main(int argc,char**){
  analytic_diffusion();conservation();
  for(double period:{.5,1.}){
    auto coarse=periodic(period,.0005),fine=periodic(period,.00025);
    if(argc>1){
      auto p=periodic(period,1.e-5,true),q=periodic(period,5.e-6,true);
      assert(std::abs(p.amp/q.amp-1)<.005);
      assert(std::abs(std::remainder(p.lag-q.lag,360.))<.2);
    }
    assert(std::abs(coarse.amp/fine.amp-1)<.02);
    assert(std::abs(std::remainder(coarse.lag-fine.lag,360.))<1.);
  }
}
