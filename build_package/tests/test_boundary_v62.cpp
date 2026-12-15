// GPL-2.0-or-later. Prescribed interface motion, independent old-mesh integration.
#ifdef NDEBUG
#undef NDEBUG
#endif
#include "../src/wind_unsteady.h"
#include <cassert>
#include <cstdio>
using namespace KamathWind;

long double integral(const AirColumn &a,double top){
  long double m=0;
  for(int j=0;j<a.n;++j){
    const double overlap=std::min(top,(j+1)*a.dz)-std::max(a.bed,j*a.dz);
    if(overlap>0)m+=static_cast<long double>(a.rho)*a.u[j]*overlap;
  }
  return m;
}
void cuts(){
  AirColumn a(8,1,2.,.1,.01);
  assert(a.initialize(.5,.1));
  for(int j=0;j<a.n;j++)a.u[j]=j+1.;
  double remap=0.;
  assert(a.geometry(2.25,remap));
  // Cover 0.5*1 + 1*2 + 0.25*3 velocity-length units at density 2.
  assert(remap==-6.5 && a.first==2 && a.u[0]==0 && a.u[1]==0 && a.u[2]==3.);
  const double before=a.momentum();
  assert(a.geometry(.25,remap));
  assert(remap==0 && a.momentum()==before && a.u[2]==2.25 && a.u[0]==0.);
  std::vector<double> load(a.n,0.);
  load[0]=.3;load[1]=-.2;load[4]=.1;
  auto r=a.advance(.01,2.,.1,load.data(),1.e-9,40);
  assert(r.converged&&std::abs(r.grains-.002)<1.e-15&&std::abs(r.folded-.005)<1.e-15);
  assert(std::abs(r.residual)<1.e-12 && a.first==2 && std::abs(r.remap_error)<1.e-12);
  a.u[2]=-2.;
  r=a.advance(.01,2.5,.1,load.data(),1.e-9,40);
  assert(r.converged && r.remap>0 && std::abs(r.remap-2.)<1.e-12);
}
// Periodic wall motion, signed particle exchange, air advance as in production.
// Compact test domain 100d. Manufactured inputs, no DEM evolution.
struct Result { double mean,amp; };
Result cycle(double T,double dt){
  const double d=.0002,rho=1.225,H=100*d;
  AirColumn a(100,d,rho,1.8702e-5,d/30);
  assert(a.initialize(17.95*d,rho*.412*.412));
  const long double start=integral(a,H);
  long double top=0,wall=0,grain=0,moved=0;
  double worst=0,rem_err=0,mean=0,s=0,c=0;
  std::vector<double> g(a.n,0.);
  int N=int(std::lround(T/dt)),crossings=0;
  for(int i=1;i<=N;i++){
    const double angle=2*pi*i/N,h=d*(17.95+.18*std::sin(angle));
    const double ustar=.412+.103*std::sin(angle+.45);
    const double tau=rho*ustar*ustar;
    std::fill(g.begin(),g.end(),0.);
    g[a.first]=.025+.01*std::sin(angle-.25);
    g[22]=-.003;
    const int first=a.first;
    const long double old=integral(a,H),swept=-integral(a,h);
    const auto r=a.advance(dt,h,tau,g.data(),1.e-7,40);
    assert(r.converged);
    const long double J=dt*(g[first]+g[22]);
    const double loss=a.face[a.first]*dt;
    const double error=std::abs(double(integral(a,H)-old-swept+J+loss-dt*tau));
    assert(error<1.e-12+1.01e-7*tau*dt && std::abs(r.grains-J)<1.e-14);
    rem_err=std::max(rem_err,std::abs(double(swept-r.remap)));
    worst=std::max(worst,error);
    top+=dt*tau;wall+=loss;grain+=J;moved+=swept;
    crossings+=first!=a.first;
    const double v=a.at(h+5*d);
    mean+=v/N;s+=2*v*std::sin(angle)/N;c+=2*v*std::cos(angle)/N;
  }
  const double closure=double(integral(a,H)-start-top+wall+grain-moved);
  assert(crossings==2 && rem_err<1.e-12 && std::abs(closure)<1.e-7*top && moved<0);
  std::printf("%.3f,%.9g,%d,%d,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g\n",
              T,dt,N,crossings,double(moved),rem_err,worst,closure,std::abs(closure/double(top)),mean,std::hypot(s,c));
  return {mean,std::hypot(s,c)};
}
int main(){
  cuts();
  std::puts("T_s,dt_s,updates,crossings,J_swept,max_remap_error,max_step_error,cycle_residual,relative_to_top,U5_mean,U5_amplitude");
  for(double T:{.5,1.}){
    Result p=cycle(T,1.e-5),q=cycle(T,5.e-6);
    assert(std::abs(p.mean/q.mean-1)<.001 && std::abs(p.amp/q.amp-1)<.01);
  }
}
