#include "../src/wind_math.h"
#include <cassert>
#include <iostream>
int main(){
 using namespace KamathWind;
 assert(exposure(-1.,1.,0.).fraction==0.);
 assert(exposure(1.,1.,0.).fraction==1.);
 const auto half=exposure(0.,1.,0.);
 assert(std::abs(half.fraction-.5)<1e-14 && std::abs(half.z-4./(3*pi))<1e-14);
 double last=0;
 for(int k=-999;k<=999;++k){
   double z=k/1000.;
   auto cap=exposure(z,1.,0.);
   assert(cap.fraction>last && cap.z>0 && cap.z<=z+1.);
   assert(std::abs(cap.fraction+exposure(-z,1.,0.).fraction-1.)<1e-12);
   last=cap.fraction;
 }
 auto thin=exposure(-1.+1e-12,1.,0.);
 assert(thin.fraction>0 && thin.z>0 && thin.z<=1.01e-12);
 assert(std::abs(threshold_height(2,1.,.2,0.)-3.)<1e-14);
 assert(threshold_height(2,1.,.4,.3)==3.);
 assert(threshold_height(2,1.,.1,.05)==2.5);
 Profile p(100,2e-4,3e-4,2e-4/30,.4,1.225,.3);
 std::vector<double> tau(100,0);p.rebuild(tau);
 for(double z:{.00031,.0007,.004,.013})assert(std::abs(p.at(z)-.3/.4*std::log((z-p.h0+p.z0)/p.z0))<1e-12);
 assert(p.at(p.h0)==0);
 double d=2e-4,rho=1.225,mu=1.8702e-5;
 for(double v:{1e-12,.1,1.,10.}){
   double re=rho*d*v/mu,cd=std::pow(std::pow(32/re,2./3)+1,1.5);
   double direct=pi*d*d*rho/8*cd*v;
   assert(std::abs(direct/drag_prefactor(d,v,rho,mu)-1)<1e-12);
 }
 assert(std::isfinite(drag_prefactor(d,0,rho,mu)));
 assert(std::abs(drag_prefactor(d,0,rho,mu)-4*pi*mu*d)<1e-18);
 auto stress=stress_above({2,4,6},2);assert(stress[0]==5.5&&stress[1]==4&&stress[2]==1.5);
 double original=p.at(.01);std::fill(tau.begin(),tau.end(),.75*rho*.3*.3);p.rebuild(tau);
 assert(std::abs(p.at(.01)/original-.5)<1e-12);
 std::fill(tau.begin(),tau.end(),2*rho*.3*.3);p.rebuild(tau);assert(p.at(.01)==0);
 std::cout<<"PASS: Cheng drag incl. zero slip, no-load log law, cumulative stress, feedback, clipping\n";
}
