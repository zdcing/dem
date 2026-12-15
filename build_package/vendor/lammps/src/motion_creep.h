// GPL-2.0-or-later. Constant-memory supported-motion window, independent of LAMMPS.
#ifndef AEOLIAN_MOTION_CREEP_H
#define AEOLIAN_MOTION_CREEP_H
#include <algorithm>
#include <cmath>
namespace AeolianMotion {
// Persist all fields with the particle across sorting, migration and restart.
enum CreepField {START_STEP,START_X,START_Y,LAST_X,LAST_Y,PATH,
                 NET_DM,COHERENCE,DURATION,QUALIFIED,CREEP_SIZE};
inline void reset_creep(double *h) {
  std::fill(h,h+CREEP_SIZE,0.0);h[START_STEP]=-1;
}
inline void advance_creep(double *h,double step,double dt,double x,double y,
                          double diameter,double window_s,double min_net_dm,double min_coherence) {
  if(h[START_STEP]<0){
    h[START_STEP]=step;h[START_X]=h[LAST_X]=x;h[START_Y]=h[LAST_Y]=y;return;
  }
  h[PATH]+=std::hypot(x-h[LAST_X],y-h[LAST_Y]);h[LAST_X]=x;h[LAST_Y]=y;
  const double elapsed=(step-h[START_STEP])*dt;
  if(elapsed+dt*1e-6<window_s)return;
  const double net=std::hypot(x-h[START_X],y-h[START_Y]);
  h[NET_DM]=net/diameter;h[COHERENCE]=h[PATH]>0?std::min(1.0,net/h[PATH]):0;
  h[DURATION]=elapsed;
  h[QUALIFIED]=(h[NET_DM]>=min_net_dm && h[COHERENCE]>=min_coherence)?1:0;
  // Consecutive non-overlapping windows. The last completed decision is held
  // while the next window fills, subject to current support/depth/speed gates.
  h[START_STEP]=step;h[START_X]=x;h[START_Y]=y;h[PATH]=0;
}
inline int supported_state(double speed,double horizontal_speed,double speed_min,
                            bool near_bed,bool qualified) {
  if(speed<speed_min)return 0;
  if(near_bed && qualified && horizontal_speed>=speed_min)return 1;
  return 5;
}
}
#endif
