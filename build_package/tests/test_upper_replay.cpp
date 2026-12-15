// Replay the v6.3 mono200 paper reference protocol. Args: T, base, amp, initial_floor.
#include "../src/wind_upper.h"
#include <cstdlib>
#include <cstdio>
using namespace KamathWind;
int main(int argc,char**argv){
  if(argc!=5)return 2;
  double T=std::atof(argv[1]),u=std::atof(argv[2]),A=std::atof(argv[3]),h=std::atof(argv[4]);
  const double dt=1e-5,d=.0002,rho=1.225;
  if(!(T>=.001 && T<=15 && u>A && A>0 && h>=0 && h+.01<.1999))return 2;
  int N=std::lround(T/dt);
  if(std::abs(N*dt-T)>1e-12)return 2;
  AirColumn air(1000,d,rho,1.8702e-5,d/30);
  if(!air.initialize(h,rho*u*u))return 3;
  std::vector<double> zero(1000);
  std::puts("period_s,cycle,end_time_s,clean_U_ref_A1_mps,clean_U_5d_A1_mps,clean_tau_wall_A1_Pa");
  for(int k=1;k<=int(15/T);k++){
    double s[3]={},c[3]={};
    for(int i=1;i<=N;i++){
      double t=((k-1)*N+i)*dt;
      auto r=air.advance(dt,h,mean_top(t,dt,0,T,u,A,rho),zero.data(),1e-6,40);
      if(!r.converged || std::abs(r.residual)>1e-12+1.01e-6*r.top)return 4;
      double v[]={air.at(h+.01),air.at(h+5*d),r.wall/dt};
      for(int j=0;j<3;j++){s[j]+=v[j]*std::sin(2*pi*i/N);c[j]+=v[j]*std::cos(2*pi*i/N);}
    }
    std::printf("%g,%d,%g",T,k,k*T);
    for(int j=0;j<3;j++)std::printf(",%.12g",2*std::hypot(s[j],c[j])/N);
    std::puts("");
  }
}
