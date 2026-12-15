// GPL-2.0-or-later. Passive measurements, independent of the force solver.
#ifndef AEOLMP_DIAGNOSTICS_H
#define AEOLMP_DIAGNOSTICS_H
#include <algorithm>
#include <array>
#include <cmath>
#include "motion_creep.h"
namespace MotionV3 {
// h stores the original window fields. gap and occupancy are per grain.
struct Criteria {
  double min_cos=.15, on=.05, off=.02, occupancy=.9, gap_s=.0001, gap_d=.1;
  bool accepts(double load,bool prior) const {
    return load>0 && load>=(prior?off:on);
  }
};
enum History {MISSED, RATIO, GAP_STEPS, BEFORE_GAP_Z, LAST_Z, HISTORY_SIZE};
inline void clear(double *h,double *x){
  AeolianMotion::reset_creep(h);
  for(int k=0;k<HISTORY_SIZE;k++)x[k]=0;
}
// Keep raw loss/recovery transitions. Bridge only small excursions with a
// supported starting point. A decision cannot be issued during a gap.
inline bool advance(double *h,double *x,const Criteria &c,bool supported,bool near,
                    double step,double dt,double px,double py,double z,double d,
                    double duration,double net,double coherence) {
  using namespace AeolianMotion;
  if(!near){clear(h,x);return false;}
  if(!supported){
    if(h[START_STEP]<0)return false;
    if(x[GAP_STEPS]==0)x[BEFORE_GAP_Z]=x[LAST_Z];
    x[GAP_STEPS]++;x[MISSED]++;
    if(x[GAP_STEPS]*dt>=c.gap_s-dt*1.e-6 ||
       std::abs(z-x[BEFORE_GAP_Z])>c.gap_d*d){
      clear(h,x);return false;
    }
    h[PATH]+=std::hypot(px-h[LAST_X],py-h[LAST_Y]);h[LAST_X]=px;h[LAST_Y]=py;
    return true;
  }
  if(x[GAP_STEPS] && std::abs(z-x[BEFORE_GAP_Z])>c.gap_d*d)clear(h,x);
  x[GAP_STEPS]=0;x[LAST_Z]=z;
  const double start=h[START_STEP];
  advance_creep(h,step,dt,px,py,d,duration,net,coherence);
  if(start>=0 && h[START_STEP]!=start){
    x[RATIO]=1.-x[MISSED]/(step-start);
    if(x[RATIO]<c.occupancy)h[QUALIFIED]=0;
    x[MISSED]=0;
  }
  return false;
}
// Tangential contact slip divided by translation + spin on the two spheres.
// Undefined (no relative motion) is kept separate from low slip.
inline double slip(const double *v,const double *vj,const double *w,const double *wj,
                   const double *normal,double ri,double rj){
  double t[3],rot[3],projection=0;
  for(int k=0;k<3;k++){
    t[k]=v[k]-vj[k];projection+=t[k]*normal[k];rot[k]=ri*w[k]+rj*wj[k];
  }
  double a=0,b=0,s=0;
  for(int k=0;k<3;k++){
    const int l=(k+1)%3,m=(k+2)%3;
    const double spin=rot[l]*normal[m]-rot[m]*normal[l],u=t[k]-projection*normal[k];
    a+=u*u;b+=spin*spin;s+=(u-spin)*(u-spin);
  }
  const double den=std::sqrt(a)+std::sqrt(b);
  return den>1.e-12 ? std::min(1.,std::sqrt(s)/den) : -1.;
}
// Bins (lo,hi] measured in nominal diameters from the settled P99.
// Equality at +0.5d belongs below the original strict fixed-plane cutoff.
constexpr std::array<double,13> edges={{-1.5,-1,0,.5,1,2,3,5,10,20,40,60,100}};
constexpr int bins=edges.size()+1;
enum Field {N,MASS,Q,POSITIVE,UP,DOWN,MVZ,KE,ROT,STATES,
            ROLL=STATES+6,SLIDE,MIXED,UNDEFINED,PENDING,SUPPORTED,GEOMETRIC,
            PROVISIONAL_GAP,WINDOW_READY,COUNT};
using Profile=std::array<double,bins*COUNT>;
inline int bin(double z,const std::array<double,bins-1>&bounds){
  if(z<=bounds[0])return 0;
  return int(std::lower_bound(bounds.begin(),bounds.end(),z)-bounds.begin());
}
inline int slip_class(double ratio){
  return ratio<0?UNDEFINED:(ratio<=.2?ROLL:(ratio>=.8?SLIDE:MIXED));
}
}
#endif
