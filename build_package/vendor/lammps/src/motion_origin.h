// GPL-2.0-or-later. Passive launch evidence, no feedback into the integrator.
#ifndef AEOLMP_MOTION_ORIGIN_H
#define AEOLMP_MOTION_ORIGIN_H
#include <algorithm>
#include <cmath>
namespace Launch {
enum Kind {UNKNOWN,DIRECT,REBOUND,WIND,INJECTED,INDIRECT,MIXED};
enum Flag {BOUNCE=1,HIT=2,RELAY=4,AIR=8};
enum Reason {INITIAL,SEED,SLOW,INSUFFICIENT,WEAK,OVERLAP,RETURN,DIRECT_HIT,CHAIN,DRAG,BOTH};
enum Grade {UNRESOLVED,PARTIAL,CANDIDATE,OBSERVED};
struct Choice {int origin,reason,grade;};
inline Choice decide(bool initial,bool injected,bool eligible,int mask,bool enough){
  if(initial)return injected?Choice{INJECTED,SEED,OBSERVED}:Choice{UNKNOWN,INITIAL,UNRESOLVED};
  if(!eligible)return {UNKNOWN,SLOW,UNRESOLVED};
  if((mask&BOUNCE) && (mask&(HIT|RELAY)))return {UNKNOWN,OVERLAP,UNRESOLVED};
  if((mask&AIR) && (mask&(BOUNCE|HIT|RELAY)))return {MIXED,BOTH,PARTIAL};
  if(mask&BOUNCE)return {REBOUND,RETURN,CANDIDATE};
  if(mask&HIT)return {DIRECT,DIRECT_HIT,CANDIDATE};
  if(mask&RELAY)return {INDIRECT,CHAIN,PARTIAL};
  if((mask&AIR) && enough)return {WIND,DRAG,CANDIDATE};
  return {UNKNOWN,enough?WEAK:INSUFFICIENT,UNRESOLVED};
}
inline bool compressing(double force,double approach,double toward,double speed){
  return force>0 && approach>=speed && toward>=speed;
}
inline bool relay(double now,double seed,double max_steps,double root,double receiver){
  return seed>0 && now>seed && now-seed<=max_steps && root>0 && receiver!=root;
}
// Most recent contact, breaking ties by normal load then tag. Each route keeps
// a separate witness, so a relay cannot overwrite the direct-impact flag.
enum Witness {STAMP,PARTNER,FORCE,APPROACH,ROOT,ROOT_STEP,WIDTH};
inline void hit(double *w,double now,double id,double force,double approach,double root,double seed){
  if(w[STAMP]<now || (w[STAMP]==now && (force>w[FORCE] || (force==w[FORCE] && id<w[PARTNER])))){
    w[STAMP]=now;w[PARTNER]=id;w[FORCE]=force;w[APPROACH]=approach;w[ROOT]=root;w[ROOT_STEP]=seed;
  }
}
enum Term {JDX,JDY,JDZ,JCX,JCY,JCZ,WD,WC,WG,RX,RY,RZ,RE,BED,TERMS};
// Eight short blocks bound memory independently of dt. Only actual samples
// since the first supported step (or most recent confirmed loss) are used.
constexpr int blocks=8;
enum Book {LENGTH,BUCKETS,BOOK_SIZE=BUCKETS+blocks*TERMS};
inline int block_size(int steps){return std::max(1,steps/blocks);}
inline int slots(int steps){return std::min(blocks,steps);}
inline double *next(double *h,int steps){
  const int b=block_size(steps),n=int(h[LENGTH]++);
  double *p=h+BUCKETS+TERMS*((n/b)%slots(steps));
  if(n%b==0)std::fill_n(p,TERMS,0.);
  return p;
}
inline int sum(const double *h,int steps,double *out){
  std::fill_n(out,TERMS,0.);
  const int b=block_size(steps),n=int(h[LENGTH]),used=std::min(slots(steps),(n+b-1)/b);
  for(int j=0;j<used;++j)
    for(int k=0;k<TERMS;++k)out[k]+=h[BUCKETS+j*TERMS+k];
  return n? (used-1)*b+1+(n-1)%b : 0;
}
// One velocity-Verlet kick. Net contact is the force remaining after removing
// the applied drag and gravity in the supplied input. Work is translational.
inline void kick(double *a,double m,double half,const double *v0,const double *v1,
                 const double *drag,const double *total){
  for(int k=0;k<3;++k){
    const double u=.5*(v0[k]+v1[k]),g=k==2?-9.81*m:0.;
    const double jd=half*drag[k],jc=half*(total[k]-drag[k]-g),jg=half*g;
    a[JDX+k]+=jd;a[JCX+k]+=jc;a[WD]+=u*jd;a[WC]+=u*jc;a[WG]+=u*jg;
    const double r=m*(v1[k]-v0[k])-jd-jc-jg;
    a[RX+k]+=r;a[RE]+=u*r;
  }
}
enum Snapshot {FLAGS,WHY,GRADE,NSAMPLES,NBED,DEPTH,SOURCE,FIRST_STEP,PARENT,LAST_STEP,
               NORMAL,CLOSING,BOUNCE_VZ,LEDGER,FIELDS=LEDGER+BED};
constexpr const char *header=",origin_flags,reason_code,grade_code,pre_steps,pre_supported_steps,chain_depth,root_id,root_step,parent_id,transfer_step,normal_N,approach_m_s,arrival_vz_m_s,pre_J_drag_x,pre_J_drag_y,pre_J_drag_z,pre_J_contact_x,pre_J_contact_y,pre_J_contact_z,pre_W_drag_J,pre_W_contact_J,pre_W_gravity_J,pre_R_px,pre_R_py,pre_R_pz,pre_R_energy_J";
}
#endif
