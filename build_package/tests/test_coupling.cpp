// GPL-2.0-or-later
#include "../src/wind_coupling.h"
#include <cassert>
#include <iostream>
#include <iomanip>
using namespace KamathWind;
static void serial(double *a,double *b,int n){std::copy(a,a+n,b);}
int main(){
 constexpr double d=.0002,mu=1.8702e-5,rho=1.225,area=.04*.0016;
 Coupling solver;
 Profile p(100,d,.00345,d/30,.4,rho,.45);
 solver.begin(p);
 std::vector<double> tau(100,.02);
 auto info=solver.solve(p,tau,1e-9,20,serial);
 assert(info.converged && info.evaluations==2);
 double v[]={0.,0.,0.};
 solver.add(p,exposure(.0036,d/2,p.h0),d,v,mu,area);
 assert(!solver.solve(p,tau,1e-9,1,serial).converged);
 assert(solver.solve(p,tau,1e-9,20,serial).converged);
 assert(tau[18]>0 && tau[19]==0);
 assert(std::abs(.5*drag_prefactor(d,p.at(.0036),rho,mu)*p.at(.0036)/area-tau[18])<1e-10);
 std::cout<<"PASS: unloaded profile, iteration cap, single-particle drag\n";
 double h,u;int ng,nb;
 while(std::cin>>h>>u>>nb>>ng){
   Profile w(nb,d,h,d/30,.4,rho,u);
   std::vector<double> saved(nb);
   for(auto &val:saved)std::cin>>val;
   solver.begin(w);
   std::vector<double> z(ng),vx(ng),cross(ng);
   for(int i=0;i<ng;i++){
     std::cin>>z[i]>>v[0]>>v[1]>>v[2];
     vx[i]=v[0];cross[i]=v[1]*v[1]+v[2]*v[2];
     solver.add(w,exposure(z[i],d/2,h),d,v,mu,area);
   }
   assert(std::cin);
   for(int cold=0;cold<=1;cold++){
     tau=cold?std::vector<double>(nb):saved;
     auto r=solver.solve(w,tau,1e-7,40,serial);
     std::vector<double> force(nb);
     for(int i=0;i<ng;i++){
       auto cap=exposure(z[i],d/2,h);
       double x=w.at(cap.z)-vx[i];
       force[int(cap.z/d)]+=cap.fraction*drag_prefactor(d,std::sqrt(x*x+cross[i]),rho,mu)*x;
     }
     auto target=stress_above(force,area);
     double err=0;
     for(int j=0;j<nb;j++)err=std::max(err,std::abs(target[j]-tau[j])/(rho*u*u));
     std::cout<<ng<<" grains cold="<<cold<<" evaluations="<<r.evaluations<<" error="<<err
              <<" lowest_air_ratio="<<1-tau[int(h/d)]/(rho*u*u)<<std::endl;
     assert(r.converged && err<=1.001e-7);
   }
   // A controlled forcing sweep with a fixed particle cloud. This is a
   // numerical regression only, not a dynamically equilibrated DEM cycle.
   if(ng==413)for(int updates:{50000,100000}){
     tau=saved;
     double worst=0;int clipped=0,evals=0;
     for(int t=0;t<updates;t++){
       w.ustar=.412+.103*std::sin(2*pi*t/updates);
       auto r=solver.solve(w,tau,1e-6,40,serial);
       if(!r.converged){std::cerr<<"failed at "<<t<<" residual "<<r.residual<<std::endl;return 2;}
       evals+=r.evaluations;
       worst=std::max(worst,r.residual);
       if(*std::max_element(tau.begin()+int(h/d),tau.end())>rho*w.ustar*w.ustar)++clipped;
     }
     std::cout<<updates<<" updates, worst="<<worst<<" clipped="<<clipped
              <<" mean evaluations="<<double(evals)/updates<<std::endl;
   }
 }
}
