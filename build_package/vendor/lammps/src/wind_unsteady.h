// GPL-2.0-or-later. 1D finite-volume air column. SI units, stresses positive
// when the air above a face pulls the air below it in the +x direction.
#ifndef AEOLMP_UNSTEADY_AIR_H
#define AEOLMP_UNSTEADY_AIR_H
#include "wind_math.h"
#include <limits>
#include <numeric>
#include "grid518.h"
#include <stdexcept>
namespace KamathWind {
struct AirStep {
  bool converged=false;
  int evaluations=0,backtracks=0;
  double remap_error=0,remap_check=0,folded=0;
  double pressure=0,pressure_error=0;
  double norm=0,top=0,wall=0,grains=0,remap=0,change=0,min_tau=0,residual=0;
};
struct AirColumn {
  int n,first=0;
  double drive_accel=0.;
  double dz,rho,mu,z0,kappa,bed=-1;
  std::vector<double> u,face; // cell centers; n+1 interface stresses
  std::vector<double> mass,linear,quad,old,src,diag,right,du,jac,trial;
  AirColumn(int cells,double spacing,double density,double visc,double rough,double kap=.4,int split=0):
    n(cells),dz(spacing),rho(density),mu(visc),z0(rough),kappa(kap),
    u(n),face(n+1),mass(n),linear(n),quad(n),old(n),src(n),diag(n),right(n),du(n),jac(n+1),trial(n),edge(n+1) {
    if(split && (split<1||n!=518*split||std::abs(n*dz-.30)>1.e-12))throw std::invalid_argument("grid mismatch");
    for(int i=0;i<=n;i++){
      if(!split)edge[i]=i*dz;
      else{
        int j=i/split;
        edge[i]=grid518[j]+(i%split?(grid518[j+1]-grid518[j])*(i%split)/split:0.);
      }
    }
  }
  std::vector<double> edge;
  // Grid-aligned samples belong to the cell above the face.
  int index(double z)const{
    return std::clamp(int(std::upper_bound(edge.begin(),edge.end(),z)-edge.begin())-1,0,n-1);
  }
  double center(int j)const{return .5*((j==first?bed:edge[j])+edge[j+1]);}
  double momentum()const{
    return std::inner_product(u.begin()+first,u.end(),mass.begin()+first,0.);
  }
  // Fixed Eulerian cells. A rising bed removes the momentum in the buried
  // fraction. Newly exposed volume starts at rest. Count this exchange once.
  bool geometry(double h,double &exchange){
    exchange=0;
    if(!(h>=0 && h<edge[n-1] && rho>0 && z0>0 && mu>0))return false;
    // A mathematically coincident interface can differ by one ULP (e.g.
    // 0.0036 vs 18*0.0002). Avoid a cut cell with an unrepresentable center.
    int k=index(h);const double grid=h-edge[k]<edge[k+1]-h?edge[k]:edge[k+1];
    if(std::abs(h-grid)<=64*std::numeric_limits<double>::epsilon()*std::max(h,dz))h=grid;
    if(h==bed)return true;
    int f=index(h);if(f>=n-1)return false;
    // The mixing length changes at ALL heights when the bed moves.
    const int from=bed<0?0:std::min(f,first);
    bed=h;first=f;
    for(int j=from;j<n;j++){
      const double m=j<f?0:rho*(edge[j+1]-(j==f?bed:edge[j]));
      if(j>=f && !(m>0))return false;
      const double kept=std::min(m,mass[j]);
      exchange+=(kept-mass[j])*u[j];
      if(m==0)u[j]=0.;else if(m>mass[j])u[j]*=kept/m;
      mass[j]=m;
      if(j>=f){
        const double lo=j==f?bed:center(j-1),hi=center(j);
        linear[j]=mu/(hi-lo);
        // Mixing length kappa*(z-bed+z0) evaluated by logarithmic mean.
        const double a=kappa/std::log1p((hi-lo)/(lo-bed+z0));
        quad[j]=rho*a*a;
      }
    }
    return true;
  }
  bool initialize(double h,double stress){
    double dummy;
    if(!geometry(h,dummy)||!std::isfinite(stress))return false;
    std::fill(u.begin(),u.end(),0.);
    std::fill(face.begin(),face.begin()+first,0.);
    std::fill(face.begin()+first,face.end(),stress);
    double speed=0;
    for(int j=first;j<n;j++){
      // Exact discrete steady state without particles for the chosen closure.
      speed+=2*stress/(linear[j]+std::sqrt(linear[j]*linear[j]+4*quad[j]*std::abs(stress)));
      u[j]=speed;
    }
    return true;
  }
  double at(double z)const{
    if(z<=bed)return 0.;
    if(z>=center(n-1))return u[n-1];
    if(z<=center(first))return u[first]*(z-bed)/(center(first)-bed);
    int j=index(z);
    if(z<center(j))--j;
    j=std::clamp(j,first,n-2);
    return u[j]+(u[j+1]-u[j])*(z-center(j))/(center(j+1)-center(j));
  }
  // Reconstruct the stress divergence and its tridiagonal Jacobian.
  double evaluate(const std::vector<double>&v,double dt,double top){
    face[n]=top;jac[n]=0;
    for(int j=first;j<n;j++){
      const double diff=v[j]-(j==first?0.:v[j-1]);
      const double a=quad[j]*std::abs(diff);
      face[j]=(linear[j]+a)*diff;jac[j]=linear[j]+2*a;
    }
    double norm=0,net=0;
    for(int j=first;j<n;j++){
      right[j]=face[j+1]-face[j]-src[j]-mass[j]*(v[j]-old[j])/dt;
      // Body force applied to the actual post-remap air mass. src is grain-only.
      if(drive_accel!=0.)right[j]+=mass[j]*drive_accel;
      if(!std::isfinite(right[j]))return std::numeric_limits<double>::infinity();
      norm=std::max(norm,std::abs(right[j]));net+=right[j];
    }
    return std::max(norm,std::abs(net));
  }
  // Mean grain traction per cell, positive for air momentum lost to grains.
  // Backward Euler for diffusion; grain impulse is prescribed by the DEM kicks.
  AirStep advance(double dt,double h,double top,const double *grain,double tol,int limit,double pressure_dU=0.){
    AirStep r;r.top=top*dt;
    if(!(dt>0 && top>0 && tol>0 && std::isfinite(top) && bed>=0))return r;
    drive_accel=pressure_dU/dt;
    if(!std::isfinite(drive_accel))return r;
    const double before=momentum();
    // Independent swept-volume integral using the OLD mesh and velocity.
    // A newly uncovered slice carries zero initial horizontal momentum.
    if(h>bed)for(int j=first;j<n && edge[j]<h;j++){
      double thickness=std::min(h,edge[j+1])-std::max(bed,edge[j]);
      if(thickness>0.)r.remap_check-=rho*thickness*u[j];
    }
    if(!geometry(h,r.remap))return r;
    r.remap_error=std::max(std::abs(r.remap-r.remap_check),
                            std::abs(momentum()-before-r.remap));
    if(!std::isfinite(r.remap_error))return r;
    std::fill(face.begin(),face.begin()+first,0.);
    old=u;
    for(int j=first;j<n;j++)src[j]=grain[j];
    // Old sampling heights submerged by a moving interface map to the first
    // active cell, preserving the reaction to the actual particle impulse.
    for(int j=0;j<first;j++){src[first]+=grain[j];r.folded+=std::abs(grain[j])*dt;}
    r.grains=dt*std::accumulate(src.begin()+first,src.end(),0.);
    if(pressure_dU!=0.){
      double applied=0.;
      for(int j=first;j<n;j++)applied+=mass[j]*drive_accel;
      r.pressure=dt*applied;
      r.pressure_error=std::abs(r.pressure-rho*(edge.back()-bed)*pressure_dU);
      if(!(r.pressure_error<=1.e-13+1.e-10*std::abs(r.pressure)))return r;
    }
    r.norm=evaluate(u,dt,top)/top;r.evaluations=1;
    while(r.norm>tol && r.evaluations<limit){
      if(!std::isfinite(r.norm))return r;
      for(int j=first;j<n;j++){
        diag[j]=mass[j]/dt+jac[j]+jac[j+1];
        if(j>first){
          const double a=jac[j]/diag[j-1];
          diag[j]-=a*jac[j];right[j]+=a*right[j-1];
        }
        if(!(diag[j]>0))return r;
      }
      double next=0;
      for(int j=n-1;j>=first;j--)du[j]=next=(right[j]+jac[j+1]*next)/diag[j];
      double scale=1.;
      while(true){
        for(int j=first;j<n;j++)trial[j]=u[j]+scale*du[j];
        const double norm=evaluate(trial,dt,top)/top;++r.evaluations;
        if(norm<r.norm){
          std::copy(trial.begin()+first,trial.end(),u.begin()+first);
          r.norm=norm;break;
        }
        if(r.evaluations>=limit)return r;
        scale*=.5;++r.backtracks;
      }
    }
    r.wall=face[first]*dt;
    r.min_tau=*std::min_element(face.begin()+first,face.end());
    r.change=momentum()-before;
    r.residual=r.change-r.remap-r.top-r.pressure+r.wall+r.grains;
    r.converged=r.norm<=tol && std::isfinite(r.residual);
    return r;
  }
};
}
#endif
