// GPL-2.0-or-later. Standalone forward computation for a frozen air floor.
#include "../src/wind_upper.h"
#include <cstdio>
#include <cstring>
#include <cstdlib>
using namespace KamathWind;
int main(int argc,char**argv){
  int split=0;
  if(argc>15 && (!std::strcmp(argv[argc-1],"518") || !std::strcmp(argv[argc-1],"1036"))){
    split=std::atoi(argv[--argc])/518;
  }
  const bool pressure=argc==16 && !std::strcmp(argv[15],"pressure");
  if(argc!=15 && !pressure)return 2;
  double v[14];
  for(int j=0;j<14;j++){
    char *end=nullptr;v[j]=std::strtod(argv[j+1],&end);
    if(!std::isfinite(v[j])||*end||end==argv[j+1])return 2;
  }
  const double H=v[0],spacing=v[1],h=v[2],z=v[3],d=v[4],rho=v[5],mu=v[6],
               z0=v[7],T=v[8],u0=v[9],amp=v[10],maxdt=v[11],tol=v[12],limit=v[13];
  if(!(H>spacing && spacing>0 && H/spacing<=1.e6 && h>=0 && z>h && d>0 && rho>0 &&
       mu>0 && z0>0 && T>0 && u0>0 && (pressure || u0>amp) && amp>=0 && maxdt>0 && T/maxdt<1.e8 &&
       tol>0 && tol<1 && limit>=2 && limit<=1000))return 2;
  if(split && H!=.30)return 2;
  const int n=split?518*split:int(std::ceil(H/spacing-1.e-10)),N=std::max(100,int(std::ceil(T/maxdt-1.e-10)));
  AirColumn a(n,H/n,rho,mu,z0,.4,split);
  if(std::max(z,h+100*d)>a.center(n-1))return 2;
  if(!a.initialize(h,rho*u0*u0))return 2;
  std::vector<double> zero(n,0.);
  double dt=T/N;
  int repeated=0;
  for(int k=1;k<=500;k++){
    auto old=a.u;
    double m=0,s=0,c=0,ws=0,wc=0,ts=0,tc=0,err=0;
    for(int j=1;j<=N;j++){
      const double t=j*dt,stress=pressure?rho*u0*u0:mean_top(t,dt,0,T,u0,amp,rho);
      const double du=pressure?pressure_kick(t,dt,0,T,amp):0.;
      const auto r=a.advance(dt,h,stress,zero.data(),tol,int(limit),du);
      if(!r.converged||std::abs(r.residual)>1.e-12+1.01*tol*r.top)return 3;
      double sn=std::sin(2*pi*j/N),cs=std::cos(2*pi*j/N),speed=a.at(z);
      m+=speed;s+=speed*sn;c+=speed*cs;
      ws+=r.wall/dt*sn;wc+=r.wall/dt*cs;
      ts+=a.at(h+5*d)*sn;tc+=a.at(h+5*d)*cs;
    }
    for(int j=a.first;j<n;j++)err=std::max(err,std::abs(a.u[j]-old[j]));
    repeated=err<1.e-7?repeated+1:0;
    if(repeated>=2){
      std::printf("%.16g %.16g %.16g %.16g %.16g %.16g %d %.16g\n",
        m/N,2*std::hypot(s,c)/N,std::atan2(-c,s)*180/pi,2*std::hypot(ws,wc)/N,
        2*std::hypot(ts,tc)/N,dt,k,err);
      return 0;
    }
  }
  std::fprintf(stderr,"No periodic convergence within 500 cycles.\n");return 4;
}
