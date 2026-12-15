// GPL-2.0-or-later. Passive particle-motion diagnostic; no forces are changed.
#ifdef FIX_CLASS
FixStyle(aeolian/motion,FixAeolianMotion);
#else
#ifndef LMP_FIX_AEOLIAN_MOTION_H
#define LMP_FIX_AEOLIAN_MOTION_H
#include "fix.h"
#include "motion_branch.h"
#include "motion_diagnostics.h"
#include "motion_origin.h"
#include <cstdio>
#include <string>
namespace LAMMPS_NS {
class FixAeolianMotion : public Fix {
 public:
  FixAeolianMotion(class LAMMPS *, int, char **);
  ~FixAeolianMotion() override;
  int setmask() override;
  void init() override;
  void init_list(int, class NeighList *) override;
  void setup(int) override;
  void post_force(int) override;
  void end_of_step() override;
  void post_run() override;
  void grow_arrays(int) override;
  void copy_arrays(int,int,int) override;
  void set_arrays(int) override;
  int pack_exchange(int,double *) override;
  int unpack_exchange(int,double *) override;
  int pack_restart(int,double *) override;
  void unpack_restart(int,int) override;
  int size_restart(int) override;
  int maxsize_restart() override;
  void write_restart(FILE *) override;
  void restart(char *) override;
  int pack_forward_comm(int,int *,double *,int,int *) override;
  void unpack_forward_comm(int,int,double *) override;
  double memory_usage() override;
  // At post_integrate the last completed motion observation is still intact.
  bool flight_at_lid(const class FixKamathWind *source,int i,double &start,int &origin,bool &left) const {
    if(source!=wind || !array_atom || i>=nmax)return false;
    const auto *s=array_atom[i];
    if(!s[INITIALIZED] || !s[ACTIVE])return false;
    start=s[TAKEOFF];origin=int(s[ORIGIN]);left=s[LEFT_CENSORED]!=0.;
    return true;
  }
 private:
  // First 13 columns retain their positions; schema 2 adds five diagnostics.
  enum Col {STATE,ORIGIN,CONTACTS,SUPPORT,TAKEOFF,RISE,IMPACT_STEP,PARTNER,
            DRAG_X,DRAG_Z,CONTACT_X,CONTACT_Z,AIR_STEPS,
            CREEP_NET_DM,CREEP_COHERENCE,CREEP_WINDOW_S,CREEP_READY,CREEP_NEAR_BED,
            INITIALIZED,ACTIVE,START_Z,START_X,START_Y,LAUNCH_VZ,MAX_Z,
            GROUND_STEPS,DRAG_WORK,LAST_LANDING,LANDING_VALID,IMPACT_VALID,
            IMPACT_WAS_BED,PREV_SUPPORT,LEFT_CENSORED,CREEP_HISTORY,BASE_COLS=CREEP_HISTORY+10,
            LAUNCH_VX=BASE_COLS,LAUNCH_VY,LAUNCH_WORK,SOURCE_IMPACT,SOURCE_PARTNER,PRIOR_LANDING,
            HIT_STEP,HIT_ID,HIT_VX,HIT_VY,HIT_VZ,
            OLD_ABOVE,OLD_PX,HALF_PX,OLD_DRAG,OLD_CONTACT,CARRY_PSUM,
            V2_COLS,GEOM=V2_COLS,LOAD,SLIP_RATIO,SLIP_WEIGHT,GAP_OK,BED_STEPS,
            BED_WORK,EXTRA,V3_COLS=EXTRA+MotionV3::HISTORY_SIZE,
            SEED_STEP=V3_COLS,SEED_ID,HIT_DIRECT,HIT_CHAIN=HIT_DIRECT+Launch::WIDTH,
            INCOMING=HIT_CHAIN+Launch::WIDTH,PRE_V,PRE_F=PRE_V+3,PRE_D=PRE_F+3,MID_V=PRE_D+3,
            TRACK=MID_V+3,BOOK,SNAPSHOT=BOOK+Launch::BOOK_SIZE,N_COLS=SNAPSHOT+Launch::FIELDS};
  enum State {FIXED=-1,REST=0,CREEP=1,SHORT_FLIGHT=2,SALTATION=3,UNKNOWN_AIR=4,BED_ACTIVITY=5};
  enum Origin {UNKNOWN=0,SPLASH_CANDIDATE=1,REBOUND=2,AERO_CANDIDATE=3,INJECTED=4};
  int outstep,nmax=0;
  double surface,hop_dm,speed_min,vz_min,memory_s,min_flight_s,bed_band;
  double creep_window_s,creep_net_dm,creep_coherence,creep_depth_dm;
  std::string wind_id,prefix;
  class FixKamathWind *wind=nullptr;
  class NeighList *list=nullptr;
  FILE *events=nullptr,*counts=nullptr;
  enum EventMode {FULL,COMPACT,OFF};
  EventMode event_mode=FULL;
  bool extended=false,restored=false;
  int branch_every=0,window_steps=0;
  double cutoff=0,min_flight_steps=0;
  AeolianBranch::Window window{};
  FILE *layer=nullptr,*carry=nullptr;
  bool v3=false,evidence=false;
  int history_steps=0;
  double chain_s=0,chain_steps=0,approach_min=0,work_factor=0;
  int window_size() const {return evidence?AeolianBranch::SIZE:AeolianBranch::SIZE-2;}
  void attribute(int,bool);
  void budget_begin(int,bool);
  void budget_end(int);
  void impact_link(int,int,const double *,double,double,double);
  MotionV3::Criteria criteria;
  MotionV3::Profile profile{};
  std::array<double,MotionV3::bins-1> bounds{};
  FILE *profile_file=nullptr;
  class PairGranular *granular=nullptr;
  int restart_cols() const {return evidence?N_COLS:v3?V3_COLS:(extended?V2_COLS:BASE_COLS);}
  void record_profile(int);
  void write_profile();
  void open_profile();
  void record_layer(int);
  void write_layer();
  void flush_carry(int);
  bool flight_ready(double) const;
  void observe(bool);
  void emit(int,const char *);
  void start_flight(int,bool);
  void reset_creep(int);
  void update_creep(int);
};
}
#endif
#endif
