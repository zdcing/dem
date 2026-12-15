// Reconstruction utilities; SI units. GPL-2.0-or-later.
#ifndef KAMATH_WIND_MATH_H
#define KAMATH_WIND_MATH_H
#include <algorithm>
#include <cmath>
#include <vector>
namespace KamathWind {
constexpr double pi=3.14159265358979323846;
// Algebraically equivalent to Cheng Cd*|slip|, finite at zero slip.
inline double drag_prefactor(double d,double speed,double rho,double mu) {
  double a=32.0*mu/(rho*d);
  return pi*d*d*rho/8.0*std::pow(std::pow(a,2.0/3.0)+std::pow(speed,2.0/3.0),1.5);
}
inline std::vector<double> stress_above(const std::vector<double>& bin_force,double area) {
  std::vector<double> tau(bin_force.size()); double sum=0;
  // Midpoint estimate: half of own bin, all bins above.
  for(int j=int(tau.size())-1;j>=0;--j) {tau[j]=(sum+0.5*bin_force[j])/area;sum+=bin_force[j];}
  return tau;
}
// A plane cuts the wind-facing circular projection. Use the area centroid
// as the sampling height. This is a one-point approximation, not local sheltering.
struct Exposure { double fraction,z; };
inline Exposure exposure(double z,double radius,double bed) {
  if(z+radius<=bed)return {0.,bed};
  if(z-radius>=bed)return {1.,z};
  const double x=std::max(-1.,std::min(1.,(bed-z)/radius));
  // A nearly buried grain has x close to one. Factor the chord before
  // computing the centroid so roundoff is not amplified by the tiny area.
  const double b=std::sqrt((1.-x)*(1.+x));
  const double theta=std::acos(x);
  // Area / r^2, using the series for a thin cap to avoid cancellation.
  const double t2=theta*theta;
  const double a=theta<.02 ? (2./3)*theta*t2*(1.-t2/5.+2.*t2*t2/105.) : theta-x*b;
  if(a<=0.)return {0.,bed};
  return {a/pi,std::min(z+radius,std::max(bed,z+radius*(2./3)*b*b*b/a))};
}
inline double threshold_height(int j,double dz,double phi,double next) {
  // Both volume fractions live at bin centers. Interpolate only a bracketed crossing.
  if(phi>=.1 && next<.1)return (j+.5+(phi-.1)/(phi-next))*dz;
  return (j+1)*dz;
}
struct Profile {
  double dz,h0,z0,kappa,rho,ustar;
  std::vector<double> shear,u;
  Profile(int n,double spacing,double bed,double rough,double kap,double air,double us):
    dz(spacing),h0(bed),z0(rough),kappa(kap),rho(air),ustar(us),shear(n,us),u(n+1,0) {}
  void rebuild(const std::vector<double>& tau) {
    u[0]=0;
    for(int j=0;j<int(shear.size());++j) {
      shear[j]=std::sqrt(std::max(0.0,ustar*ustar-tau[j]/rho));
      double lo=std::max(j*dz,h0),hi=(j+1)*dz;
      u[j+1]=u[j]+(hi>lo ? shear[j]/kappa*std::log((hi-h0+z0)/(lo-h0+z0)):0.0);
    }
  }
  double at(double z) const {
    if(z<=h0)return 0;
    int j=std::max(0,std::min(int(shear.size())-1,int(z/dz)));
    double lo=std::max(j*dz,h0);
    return u[j]+shear[j]/kappa*std::log((z-h0+z0)/(lo-h0+z0));
  }
};
}
#endif
