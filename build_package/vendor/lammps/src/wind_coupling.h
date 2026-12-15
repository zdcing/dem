// GPL-2.0-or-later. Instantaneous quasi-steady feedback, SI.
#ifndef AEOLMP_WIND_COUPLING_H
#define AEOLMP_WIND_COUPLING_H
#include "wind_math.h"
#include <limits>
namespace KamathWind {
struct SolveInfo {
  int evaluations=0, backtracks=0;
  double residual=std::numeric_limits<double>::infinity();
  bool converged=false;
};

// Freeze particles for one wind solve. Each grain samples a linear combination
// of edge velocities in the logarithmic vertical coordinate.
class Coupling {
  struct Grain { int j; double w,vx,cross2,visc,scale; };
  std::vector<Grain> grains;
  std::vector<double> length,local,global,residual,base,delta,coef,constant;
  int n;
 public:
  void begin(const Profile &p) {
    n=int(p.shear.size());
    grains.clear();length.resize(n);local.resize(3*n);global.resize(3*n);
    residual.resize(n);base.resize(n);delta.resize(n);coef.resize(n);constant.resize(n);
    for(int i=0;i<n;i++){
      const double bottom=std::max(i*p.dz,p.h0),top=(i+1)*p.dz;
      length[i]=top>bottom?std::log((top-p.h0+p.z0)/(bottom-p.h0+p.z0))/p.kappa:0.;
    }
  }
  void add(const Profile &p,Exposure cap,double d,const double *v,double mu,double area) {
    if(cap.fraction<=0 || cap.z<=p.h0)return;
    const int i=std::min(n-1,int(cap.z/p.dz));
    const double bottom=std::max(i*p.dz,p.h0);
    const double w=std::log((cap.z-p.h0+p.z0)/(bottom-p.h0+p.z0))/(p.kappa*length[i]);
    grains.push_back({i,w,v[0],v[1]*v[1]+v[2]*v[2],std::pow(32*mu/(p.rho*d),2./3),
                      cap.fraction*pi*d*d*p.rho/(8*area)});
  }

  // sum() must aggregate F and both derivatives across all ranks on every trial.
  // No force is applied here. The final profile is used once by post_force.
  template<class Sum>
  SolveInfo solve(Profile &p,std::vector<double> &tau,double tol,int limit,Sum sum) {
    const double scale=p.rho*p.ustar*p.ustar;
    SolveInfo info;
    double best=std::numeric_limits<double>::infinity(),step=1;
    for(int it=0;it<limit;it++){
      ++info.evaluations;
      p.rebuild(tau);
      std::fill(local.begin(),local.end(),0.);
      for(const auto &g:grains){
        const double x=p.u[g.j]+g.w*(p.u[g.j+1]-p.u[g.j])-g.vx;
        const double r2=x*x+g.cross2,r23=std::cbrt(r2);
        const double a=g.visc+r23,b=g.scale*std::sqrt(a);
        const double slope=b*(a+(r2>0?r23*(x*x/r2):0.));
        local[g.j]+=b*a*x;
        local[n+g.j]+=slope*(1-g.w);
        local[2*n+g.j]+=slope*g.w;
      }
      sum(local.data(),global.data(),3*n);
      double above=0,err=0;
      for(int i=n-1;i>=0;i--){
        residual[i]=above+.5*global[i]-tau[i];
        if(!std::isfinite(residual[i]))return info;
        err=std::max(err,std::abs(residual[i]));
        above+=global[i];
      }
      info.residual=err/scale;
      if(info.residual<=tol){info.converged=true;return info;}
      if(it+1==limit)return info;
      if(info.residual>=best){
        step*=.5;
        ++info.backtracks;
        if(step<1.e-8)return info;
      }else{
        base=tau;best=info.residual;step=1.;
        // Newton correction. In a cell, dF=a*dU_low+b*dU_high and
        // dU_high=dU_low-g*dTau. Eliminate the bins above from top to
        // bottom: their force correction is m*dU_high+c. O(n), no dense matrix.
        double m=0,c=0;
        for(int i=n-1;i>=0;i--){
          const double a=global[n+i],b=global[2*n+i];
          const double g=p.shear[i]>0?length[i]/(2*p.rho*p.shear[i]):0.;
          const double divisor=1+g*(m+.5*b);
          if(!std::isfinite(divisor)||divisor<=0)return info;
          coef[i]=(m+.5*(a+b))/divisor;
          constant[i]=(c+residual[i])/divisor;
          c-=(m+b)*g*constant[i];
          m=a+(m+b)*(1-g*coef[i]);
        }
        double du=0;
        for(int i=0;i<n;i++){
          delta[i]=coef[i]*du+constant[i];
          if(p.shear[i]>0)du-=length[i]*delta[i]/(2*p.rho*p.shear[i]);
        }
      }
      for(int i=0;i<n;i++)tau[i]=base[i]+step*delta[i];
    }
    return info;
  }
};
}
#endif
