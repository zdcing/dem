// GPL-2.0-or-later. Prescribed top traction, analytic time integration.
#ifndef AEOLMP_UPPER_H
#define AEOLMP_UPPER_H
#include "wind_unsteady.h"
namespace KamathWind {
inline double sinc63(double x) {
  return std::abs(x)<1.e-5 ? 1-x*x/6 : std::sin(x)/x;
}
// Average of rho*(u0+A*sin(w*t))^2, including a step straddling onset.
// Taking midpoint and sinc factors avoids cancellation for dt << T.
inline double mean_top(double end,double dt,double onset,double period,double base,double amp,double rho){
  const double span=std::min(dt,std::max(0.,end-onset));
  if(span==0||amp==0)return rho*base*base;
  const double x=pi*span/period, mid=2*pi*std::fmod(end-onset,period)/period-x;
  return rho*(base*base+(span/dt)*(2*base*amp*std::sin(mid)*sinc63(x)
              +.5*amp*amp*(1-std::cos(2*mid)*sinc63(2*x))));
}
// The external velocity perturbation B sin(omega*t) is a phase reference,
// not a prescribed horizontal air speed. Its derivative is -dp/dx / rho.
inline double pressure_U(double t,double start,double period,double B){
  return t<=start?0.:B*std::sin(2*pi*std::fmod(t-start,period)/period);
}
inline double pressure_a(double t,double start,double period,double B){
  return t<start?0.:2*pi*B/period*std::cos(2*pi*std::fmod(t-start,period)/period);
}
inline double pressure_kick(double end,double dt,double start,double period,double B){
  const double span=std::min(dt,std::max(0.,end-start));
  if(span==0. || B==0.)return 0.;
  const double x=pi*span/period;
  return 2*B*std::sin(x)*std::cos(2*pi*std::fmod(end-start,period)/period-x);
}
// Complete the last half cell with the same stress/gradient closure as the interior.
inline double speed_at(const AirColumn& a,double z) {
  const double lo=a.center(a.n-1);
  if(z<=lo)return a.at(z);
  const double dz=z-lo, lin=a.mu/dz;
  const double t=a.face[a.n], coeff=a.kappa/std::log1p(dz/(lo-a.bed+a.z0));
  return a.u.back()+2*t/(lin+std::sqrt(lin*lin+4*a.rho*coeff*coeff*std::abs(t)));
}
// Stress lives on faces. Use the true cut-cell thickness next to the wall.
inline double face_at(const AirColumn& a,double z) {
  if(z<=a.bed)return a.face[a.first];
  if(z>=a.edge.back())return a.face[a.n];
  int j=std::min(a.n-1,std::max(a.first,a.index(z)));
  double l=j==a.first?a.bed:a.edge[j];
  return a.face[j]+(a.face[j+1]-a.face[j])*(z-l)/(a.edge[j+1]-l);
}
}
#endif
