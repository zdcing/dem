// GPL-2.0-or-later. Contact geometry + Lagrangian flight history, sampled every step.
#include "fix_aeolian_motion.h"
#include "fix_kamath_wind.h"
#include "force.h"
#include "pair_granular.h"
#include "motion_creep.h"
#include "atom.h"
#include "comm.h"
#include "domain.h"
#include "error.h"
#include "memory.h"
#include "modify.h"
#include "neigh_list.h"
#include "neighbor.h"
#include "update.h"
#include "utils.h"
#include <algorithm>
#include <cmath>
#include <cstring>
#include <fstream>
using namespace LAMMPS_NS;
using namespace FixConst;

FixAeolianMotion::FixAeolianMotion(LAMMPS *lmp,int narg,char **arg):Fix(lmp,narg,arg) {
  // fix motion mobile aeolian/motion wind surface hop_dm speed vz memory min_flight out dm prefix
  if(narg==32 && !std::strcmp(arg[28],"evidence_v4")){
    evidence=true;
    chain_s=utils::numeric(FLERR,arg[29],false,lmp);
    approach_min=utils::numeric(FLERR,arg[30],false,lmp);
    work_factor=utils::numeric(FLERR,arg[31],false,lmp);
    narg=28;
  }
  if(narg==28 && !std::strcmp(arg[21],"motion_v3")){
    v3=true;
    criteria.min_cos=utils::numeric(FLERR,arg[22],false,lmp);
    criteria.on=utils::numeric(FLERR,arg[23],false,lmp);
    criteria.off=utils::numeric(FLERR,arg[24],false,lmp);
    criteria.occupancy=utils::numeric(FLERR,arg[25],false,lmp);
    criteria.gap_s=utils::numeric(FLERR,arg[26],false,lmp);
    criteria.gap_d=utils::numeric(FLERR,arg[27],false,lmp);
    if(!(criteria.min_cos>=0 && criteria.min_cos<=1 && criteria.off>=0 &&
         criteria.on>=criteria.off && std::isfinite(criteria.on) &&
         criteria.occupancy>0 && criteria.occupancy<=1 && criteria.gap_s>=0 &&
         criteria.gap_d>=0 && std::isfinite(criteria.gap_d)))
      error->all(FLERR,"Invalid motion_v3 support or gap parameters");
    narg=21;
  }
  if(evidence && !v3)error->all(FLERR,"Launch evidence requires motion_v3");
  if(narg!=17 && narg!=21)error->all(FLERR,"aeolian/motion expects creep thresholds and optional branch zcut window_steps full|compact|off");
  wind_id=arg[3];surface=utils::numeric(FLERR,arg[4],false,lmp);
  hop_dm=utils::numeric(FLERR,arg[5],false,lmp);
  speed_min=utils::numeric(FLERR,arg[6],false,lmp);
  vz_min=utils::numeric(FLERR,arg[7],false,lmp);
  memory_s=utils::numeric(FLERR,arg[8],false,lmp);
  min_flight_s=utils::numeric(FLERR,arg[9],false,lmp);
  outstep=utils::inumeric(FLERR,arg[10],false,lmp);
  // arg[11] is the nominal diameter, kept separate from each grain's diameter.
  // It fixes the bed-band width across the polydisperse population.
  const double dm=utils::numeric(FLERR,arg[11],false,lmp);
  prefix=arg[12];
  creep_window_s=utils::numeric(FLERR,arg[13],false,lmp);
  creep_net_dm=utils::numeric(FLERR,arg[14],false,lmp);
  creep_coherence=utils::numeric(FLERR,arg[15],false,lmp);
  creep_depth_dm=utils::numeric(FLERR,arg[16],false,lmp);
  extended=narg==21;
  if(extended){
    if(std::strcmp(arg[17],"branch"))error->all(FLERR,"Expected branch zcut window_steps full|compact|off");
    cutoff=utils::numeric(FLERR,arg[18],false,lmp);
    branch_every=utils::inumeric(FLERR,arg[19],false,lmp);
    if(!std::isfinite(cutoff)||cutoff<0||branch_every<1)error->all(FLERR,"Invalid branch cutoff or window");
    if(!std::strcmp(arg[20],"compact"))event_mode=COMPACT;
    else if(!std::strcmp(arg[20],"off"))event_mode=OFF;
    else if(std::strcmp(arg[20],"full"))error->all(FLERR,"Unknown motion event mode");
  }
  if(!std::isfinite(surface)||surface<0||!std::isfinite(hop_dm)||hop_dm<=0||
     !std::isfinite(speed_min)||speed_min<=0||!std::isfinite(vz_min)||vz_min<=0||
     !std::isfinite(memory_s)||memory_s<=0||!std::isfinite(min_flight_s)||
     min_flight_s<=0||outstep<1||!std::isfinite(dm)||dm<=0||
     !std::isfinite(creep_window_s)||creep_window_s<update->dt||
     !std::isfinite(creep_net_dm)||creep_net_dm<=0||
     !std::isfinite(creep_coherence)||creep_coherence<=0||creep_coherence>1||
     !std::isfinite(creep_depth_dm)||creep_depth_dm<=0)
    error->all(FLERR,"Invalid aeolian/motion thresholds");
  // Store a reproducible surface band as a private member via the constructor.
  bed_band=2*dm;
  if(v3){
    if(!(criteria.gap_s<=min_flight_s && criteria.gap_s<creep_window_s) ||
       std::abs(cutoff-surface-.5*dm)>dm*1e-8)
      error->all(FLERR,"motion_v3 requires gap <= min flight, gap < window, zcut = P99 + 0.5d");
    for(size_t k=0;k<bounds.size();k++)bounds[k]=surface+MotionV3::edges[k]*dm;
    bounds[3]=cutoff;
  }
  peratom_flag=1;size_peratom_cols=N_COLS;peratom_freq=1;nevery=1;
  restart_peratom=1;restart_global=1;create_attribute=1;comm_forward=evidence?3:1;stores_ids=1;
  array_atom=nullptr;grow_arrays(atom->nmax);
  for(int i=0;i<atom->nlocal;++i)set_arrays(i);
  atom->add_callback(Atom::GROW);atom->add_callback(Atom::RESTART);
}
FixAeolianMotion::~FixAeolianMotion(){
  atom->delete_callback(id,Atom::GROW);atom->delete_callback(id,Atom::RESTART);
  memory->destroy(array_atom);
  if(events)std::fclose(events);if(counts)std::fclose(counts);
  if(layer)std::fclose(layer);
  if(carry)std::fclose(carry);
  if(profile_file)std::fclose(profile_file);
}
int FixAeolianMotion::setmask(){return POST_FORCE|END_OF_STEP;}
void FixAeolianMotion::init(){
  // The input may set timestep AFTER declaring this fix. Convert seconds only now.
  if(evidence){
    if(!(chain_s>=0 && chain_s<=memory_s && approach_min>0 && std::isfinite(approach_min)
       && work_factor>0 && std::isfinite(work_factor) && memory_s/update->dt>=1 && memory_s/update->dt<1.e9))
      error->all(FLERR,"Invalid origin evidence controls");
    history_steps=int(std::floor(memory_s/update->dt+1.e-8));
    chain_steps=std::floor(chain_s/update->dt+1.e-8);
  }
  min_flight_steps=std::ceil(std::nextafter(min_flight_s/update->dt,0.0));
  if(!atom->radius_flag||!atom->rmass_flag||!atom->tag_enable)
    error->all(FLERR,"aeolian/motion requires tagged spheres");
  if(domain->triclinic||std::strcmp(update->integrate_style,"verlet")||!comm->ghost_velocity)
    error->all(FLERR,"aeolian/motion requires orthogonal Verlet and comm_modify vel yes");
  wind=dynamic_cast<FixKamathWind *>(modify->get_fix_by_id(wind_id));
  if(!wind)error->all(FLERR,"aeolian/motion needs the kamath/wind fix ID");
  // Observer must follow wind (and precede any additional force-changing fix).
  bool seen=false;
  for(int k=0;k<modify->nfix;++k){
    if(modify->fix[k]==wind)seen=true;
    if(modify->fix[k]==this&&!seen)error->all(FLERR,"Define aeolian/motion after kamath/wind");
  }
  if(v3){
    granular=dynamic_cast<PairGranular *>(force->pair);
    if(!granular || force->newton_pair)
      error->all(FLERR,"motion_v3 requires pair_style granular and newton off");
    granular->record_contacts=true;
    if(comm->me==0 && !profile_file)open_profile();
  }
  neighbor->add_request(this,NeighConst::REQ_FULL|NeighConst::REQ_SIZE);
  if(!events && event_mode!=OFF){
    char suffix[64];std::snprintf(suffix,sizeof(suffix),"_events.rank%06d.csv",comm->me);
    events=std::fopen((prefix+suffix).c_str(),"a+");
    if(!events)error->one(FLERR,"Cannot open motion event file");
    std::fseek(events,0,SEEK_END);
    const std::string header=std::string("step,time,event,id,type,takeoff_step,origin,launch_vz,flight_s,rise_m,dx_m,dy_m,impact_step,partner_id,drag_work_J")+
      (extended?",launch_vx,launch_vy,launch_z,left_censored,prior_landing_step,bed_hit_step,bed_hit_id,prehit_vx,prehit_vy,prehit_vz,end_vx,end_vy,end_vz":"")+(evidence?Launch::header:"");
    if(std::ftell(events)==0)std::fprintf(events,"%s\n",header.c_str());
    else {
      std::ifstream old(prefix+suffix);std::string line;std::getline(old,line);
      if(line!=header)error->one(FLERR,"Motion event header differs from checkpoint settings");
    }
  }
  if(extended && comm->me==0 && !layer){
    const std::string path=prefix+"_layer.csv";
    const std::string header=std::string("step,time,window_s,")+AeolianBranch::header+(evidence?",Q_origin_indirect_candidate,Q_origin_mixed_candidate":"")+",momentum_residual,exchange_residual,mpi_ranks";
    std::ifstream old(path);std::string line;
    if(old.good()){
      if(!restored)error->one(FLERR,"Layer output exists; select a fresh case");
      std::getline(old,line);
      if(line!=header)error->one(FLERR,"Incompatible layer output header");
      long long last=0,next;
      while(std::getline(old,line)){
        if(std::sscanf(line.c_str(),"%lld,",&next)!=1||next<=last)error->one(FLERR,"Invalid layer output step");
        last=next;
      }
      if(last!=update->ntimestep-window_steps)error->one(FLERR,"Layer output must end at the checkpoint window boundary");
    }
    const bool exists=old.is_open();old.close();
    layer=std::fopen(path.c_str(),exists?"a":"w");
    if(!layer)error->one(FLERR,"Cannot open fixed-plane diagnostic output");
    if(!exists)std::fprintf(layer,"%s\n",header.c_str());
  }
  if(extended && event_mode!=OFF && !carry){
    char suffix[64];std::snprintf(suffix,sizeof(suffix),"_carry.rank%06d.csv",comm->me);
    carry=std::fopen((prefix+suffix).c_str(),"a+");
    if(!carry)error->one(FLERR,"Cannot open per-flight fixed-layer transport");
    std::fseek(carry,0,SEEK_END);
    if(std::ftell(carry)==0)std::fprintf(carry,"window_end_step,id,takeoff_step,Q_time,record_step\n");
  }
  if(comm->me==0&&!counts){
    counts=std::fopen((prefix+"_counts.csv").c_str(),"a+");
    if(!counts)error->one(FLERR,"Cannot open motion count file");
    std::fseek(counts,0,SEEK_END);
    if(std::ftell(counts)==0)std::fprintf(counts,
      "step,time,N_rest,N_creep,N_short_flight,N_saltation,N_unknown_air,N_bed_activity,Q_rest,Q_creep,Q_short_flight,Q_saltation,Q_unknown_air,Q_bed_activity\n");
  }
}
void FixAeolianMotion::init_list(int,NeighList *ptr){list=ptr;}
void FixAeolianMotion::setup(int){observe(true);}
void FixAeolianMotion::post_force(int){observe(false);}

bool FixAeolianMotion::flight_ready(double steps) const {
  return extended?steps>=min_flight_steps:steps*update->dt>=min_flight_s;
}

void FixAeolianMotion::observe(bool setup){
  // Transfer only the previous step's airborne duration to neighbors. This identifies
  // incoming grains without duplicating event ownership across MPI boundaries.
  if(evidence)for(int i=0;i<atom->nlocal;i++){
    double *s=array_atom[i];
    s[SEED_STEP]=s[HIT_DIRECT+Launch::STAMP];s[SEED_ID]=s[HIT_DIRECT+Launch::ROOT];
  }
  comm->forward_comm(this);
  for(int i=0;i<atom->nlocal;++i){
    double *s=array_atom[i];s[CONTACTS]=s[SUPPORT]=0;
    if(!(atom->mask[i]&groupbit))continue;
    double fd[3];wind->applied_drag(i,fd);
    if(evidence){
      budget_begin(i,setup);
      std::copy_n(fd,3,s+PRE_D);std::copy_n(atom->f[i],3,s+PRE_F);
    }
    s[DRAG_X]=fd[0];s[DRAG_Z]=fd[2];
    s[CONTACT_X]=atom->f[i][0]-fd[0];
    s[CONTACT_Z]=atom->f[i][2]-fd[2]+9.81*atom->rmass[i];
    if(extended)s[HALF_PX]=atom->rmass[i]*atom->v[i][0];
    if(v3)s[GEOM]=s[LOAD]=s[SLIP_RATIO]=s[SLIP_WEIGHT]=0;
  }
  auto contact=[&](int i,int j,double fz,double fx,double fy){
      if(!(atom->mask[i]&groupbit))return;
      double *s=array_atom[i];
      const double r=atom->radius[i]+atom->radius[j];
      double n[3],rsq=0;
      for(int k=0;k<3;++k){n[k]=atom->x[i][k]-atom->x[j][k];rsq+=n[k]*n[k];}
      if(rsq>r*r)return;
      s[CONTACTS]++;
      if(evidence && !setup && s[BED_STEPS]>=min_flight_steps &&
         atom->x[i][2]<=surface+bed_band && rsq>0)
        impact_link(i,j,n,fx,fy,fz);
      // Bed support starts with an overlapping lower neighbor in a
      // fixed near-bed band. Upper incoming grains alone never count as support.
      if(atom->x[i][2]<=surface+bed_band && atom->x[j][2]<atom->x[i][2] &&
         atom->x[j][2]<=surface+0.5*bed_band && !flight_ready(array_atom[j][AIR_STEPS])){
        if(v3){
          ++s[GEOM];
          const double mag=std::sqrt(rsq);
          if(fz<=0 || mag<=0 || n[2]<criteria.min_cos*mag)return;
          s[LOAD]+=fz/(9.81*atom->rmass[i]);
          if(atom->x[i][2]>=surface-creep_depth_dm*2*atom->radius[i]){
            for(auto &x:n)x/=mag;
            const double ratio=MotionV3::slip(atom->v[i],atom->v[j],atom->omega[i],atom->omega[j],
                                              n,atom->radius[i],atom->radius[j]);
            if(ratio>=0){s[SLIP_RATIO]+=fz*ratio;s[SLIP_WEIGHT]+=fz;}
          }
        }
        s[SUPPORT]++;
        if(extended && !setup && s[ACTIVE] && atom->v[i][2]<0 &&
           (s[HIT_STEP]<0 || (s[HIT_STEP]==update->ntimestep && atom->tag[j]<s[HIT_ID]))){
          s[HIT_STEP]=double(update->ntimestep);s[HIT_ID]=double(atom->tag[j]);
          s[HIT_VX]=atom->v[i][0];s[HIT_VY]=atom->v[i][1];s[HIT_VZ]=atom->v[i][2];
        }
      }
      if(!setup && flight_ready(s[GROUND_STEPS]) && flight_ready(array_atom[j][AIR_STEPS]) &&
         atom->v[j][2]<-vz_min && atom->x[j][2]>atom->x[i][2]){
        // Keep a deterministic partner when several incoming grains touch together.
        if(s[IMPACT_STEP]!=double(update->ntimestep)||!s[IMPACT_VALID]||
           double(atom->tag[j])<s[PARTNER])s[PARTNER]=double(atom->tag[j]);
        s[IMPACT_STEP]=double(update->ntimestep);s[IMPACT_VALID]=1;s[IMPACT_WAS_BED]=1;
      }
  };
  if(v3){
    // Newton off: both local endpoints on a local pair, only the owned endpoint
    // on a cross-rank pair. Contact forces are already scaled by special_lj.
    for(const auto &p:granular->contacts){
      contact(p.i,p.j,p.fz,p.fx,p.fy);
      if(p.j<atom->nlocal)contact(p.j,p.i,-p.fz,-p.fx,-p.fy);
    }
    for(int i=0;i<atom->nlocal;++i)if(atom->mask[i]&groupbit){
      double *s=array_atom[i];
      s[SLIP_RATIO]=s[SLIP_WEIGHT]>0?s[SLIP_RATIO]/s[SLIP_WEIGHT]:-1.;
      if(!criteria.accepts(s[LOAD],s[PREV_SUPPORT]>0)){
        s[SUPPORT]=0;
        if(!setup && s[ACTIVE] && s[HIT_STEP]==double(update->ntimestep)){
          s[HIT_STEP]=-1;s[HIT_ID]=s[HIT_VX]=s[HIT_VY]=s[HIT_VZ]=0;
        }
      }
    }
  }else for(int ii=0;ii<list->inum;++ii){
    int i=list->ilist[ii];
    for(int jj=0;jj<list->numneigh[i];++jj)contact(i,list->firstneigh[i][jj]&NEIGHMASK,0.,0.,0.);
  }
  if(!setup)for(int i=0;i<atom->nlocal;++i){
    double *s=array_atom[i];if(!(atom->mask[i]&groupbit)||s[SUPPORT]<=0)continue;
    double fd[3];wind->applied_drag(i,fd);
    for(int k=0;k<3;++k){
      const double work=fd[k]*atom->v[i][k]*update->dt;
      s[DRAG_WORK]+=work;
      if(v3)s[BED_WORK]+=work;
    }
  }
  if(setup){
    for(int i=0;i<atom->nlocal;++i){
      double *s=array_atom[i];
      if(!(atom->mask[i]&groupbit)){s[STATE]=FIXED;continue;}
      if(extended){
        s[OLD_ABOVE]=atom->x[i][2]>cutoff;s[OLD_PX]=s[HALF_PX];
        s[OLD_DRAG]=s[DRAG_X];s[OLD_CONTACT]=s[CONTACT_X];
      }
      if(!s[INITIALIZED]){
        s[INITIALIZED]=1;s[PREV_SUPPORT]=s[SUPPORT];
        if(s[SUPPORT]>0){s[STATE]=REST;s[GROUND_STEPS]=0;}
        else start_flight(i,true);
      }
    }
  }
}
void FixAeolianMotion::budget_begin(int i,bool setup){
  double *s=array_atom[i];
  const double *v=atom->v[i];
  if(setup){std::copy_n(v,3,s+PRE_V);return;}
  const double z=atom->x[i][2];
  s[TRACK]=s[BED_STEPS]>0 || (z>=surface-2*creep_depth_dm*atom->radius[i] && z<=surface+bed_band);
  if(!s[TRACK])return;
  double *a=Launch::next(s+BOOK,history_steps);
  Launch::kick(a,atom->rmass[i],.5*update->dt,s+PRE_V,v,s+PRE_D,s+PRE_F);
  std::copy_n(v,3,s+MID_V);
}
void FixAeolianMotion::budget_end(int i){
  double *s=array_atom[i];
  const double *v=atom->v[i];
  if(s[TRACK]){
    const int n=int(s[BOOK+Launch::LENGTH])-1;
    double *a=s+BOOK+Launch::BUCKETS+Launch::TERMS*((n/Launch::block_size(history_steps))%Launch::slots(history_steps));
    Launch::kick(a,atom->rmass[i],.5*update->dt,s+MID_V,v,s+PRE_D,s+PRE_F);
    if(s[SUPPORT]>0)a[Launch::BED]+=1;
  }
  std::copy_n(v,3,s+PRE_V);
}
void FixAeolianMotion::impact_link(int i,int j,const double *n,double fx,double fy,double fz){
  double *s=array_atom[i],*p=array_atom[j];
  const double now=double(update->ntimestep),id=double(atom->tag[j]);
  const bool direct=flight_ready(p[AIR_STEPS]) && atom->v[j][2]<=-vz_min && n[2]<0;
  const bool via=!flight_ready(p[AIR_STEPS]) &&
    Launch::relay(now,p[SEED_STEP],chain_steps,p[SEED_ID],double(atom->tag[i]));
  if(!direct && !via)return;
  const double mag=std::sqrt(n[0]*n[0]+n[1]*n[1]+n[2]*n[2]);
  const double fn=(fx*n[0]+fy*n[1]+fz*n[2])/mag;
  double approaching=0,toward=0;
  for(int k=0;k<3;k++){
    approaching+=(atom->v[j][k]-atom->v[i][k])*n[k]/mag;
    toward+=atom->v[j][k]*n[k]/mag;
  }
  if(!Launch::compressing(fn,approaching,toward,approach_min))return;
  if(direct)Launch::hit(s+HIT_DIRECT,now,id,fn,approaching,id,now);
  if(via)Launch::hit(s+HIT_CHAIN,now,id,fn,approaching,p[SEED_ID],p[SEED_STEP]);
}
void FixAeolianMotion::attribute(int i,bool initial){
  double *s=array_atom[i],*q=s+SNAPSHOT;
  std::fill_n(q,Launch::FIELDS,0.);
  const double now=double(update->ntimestep);
  double a[Launch::TERMS];
  const int count=Launch::sum(s+BOOK,history_steps,a);
  std::copy_n(a,Launch::BED,q+Launch::LEDGER);
  q[Launch::NSAMPLES]=count;q[Launch::NBED]=a[Launch::BED];
  int mask=0;
  const bool enough=s[BED_STEPS]>=history_steps && count>0 &&
    a[Launch::BED]>=criteria.occupancy*(count-1);
  if(!initial){
    if(s[LANDING_VALID] && now-s[LAST_LANDING]<=history_steps){
      q[Launch::BOUNCE_VZ]=s[INCOMING];
      if(s[INCOMING]<=-vz_min)mask|=Launch::BOUNCE;
    }
    double *d=s+HIT_DIRECT,*c=s+HIT_CHAIN;
    if(d[Launch::STAMP]>0 && now-d[Launch::STAMP]<=history_steps)mask|=Launch::HIT;
    if(c[Launch::STAMP]>0 && now-c[Launch::ROOT_STEP]<=history_steps)mask|=Launch::RELAY;
    if(mask&(Launch::HIT|Launch::RELAY)){
      const double *w=(mask&Launch::HIT)?d:c;
      q[Launch::DEPTH]=(w==d?1:2);q[Launch::SOURCE]=w[Launch::ROOT];q[Launch::FIRST_STEP]=w[Launch::ROOT_STEP];
      q[Launch::PARENT]=w[Launch::PARTNER];q[Launch::LAST_STEP]=w[Launch::STAMP];
      q[Launch::NORMAL]=w[Launch::FORCE];q[Launch::CLOSING]=w[Launch::APPROACH];
    }
    if(a[Launch::BED]>=min_flight_steps && a[Launch::WD]>.5*work_factor*atom->rmass[i]*speed_min*speed_min &&
       a[Launch::JDX]>0)mask|=Launch::AIR;
  }
  const auto choice=Launch::decide(initial,atom->type[i]==3,s[LAUNCH_VZ]>=vz_min,mask,enough);
  s[ORIGIN]=choice.origin;
  q[Launch::FLAGS]=mask;q[Launch::WHY]=choice.reason;q[Launch::GRADE]=choice.grade;
}

void FixAeolianMotion::start_flight(int i,bool initial){
  double *s=array_atom[i];s[ACTIVE]=1;s[TAKEOFF]=double(update->ntimestep);
  s[LEFT_CENSORED]=initial?1:0;
  s[START_Z]=s[MAX_Z]=atom->x[i][2];s[RISE]=0;s[AIR_STEPS]=0;
  double unwrapped[3];domain->unmap(atom->x[i],atom->image[i],unwrapped);
  s[START_X]=unwrapped[0];s[START_Y]=unwrapped[1];s[LAUNCH_VZ]=atom->v[i][2];
  if(extended){
    s[LAUNCH_VX]=atom->v[i][0];s[LAUNCH_VY]=atom->v[i][1];s[LAUNCH_WORK]=v3?s[BED_WORK]:s[DRAG_WORK];
    s[SOURCE_IMPACT]=s[IMPACT_VALID]?s[IMPACT_STEP]:-1;
    s[SOURCE_PARTNER]=s[IMPACT_VALID]?s[PARTNER]:0;
    s[PRIOR_LANDING]=s[LANDING_VALID]?s[LAST_LANDING]:-1;
    s[HIT_STEP]=-1;s[HIT_ID]=0;s[HIT_VX]=s[HIT_VY]=s[HIT_VZ]=0;
    if(!initial)++window[AeolianBranch::TAKEOFFS];
  }
  s[ORIGIN]=UNKNOWN;
  const double now=double(update->ntimestep),dt=update->dt;
  if(initial){s[ORIGIN]=atom->type[i]==3?INJECTED:UNKNOWN;}
  else if(s[LAUNCH_VZ]>=vz_min){
    if(s[LANDING_VALID]&&(now-s[LAST_LANDING])*dt<=memory_s)s[ORIGIN]=REBOUND;
    else if(s[IMPACT_VALID]&&s[IMPACT_WAS_BED]&&(now-s[IMPACT_STEP])*dt<=memory_s)
      s[ORIGIN]=SPLASH_CANDIDATE;
    else if((v3?s[BED_STEPS]:s[GROUND_STEPS])*dt>=memory_s && (v3?s[BED_WORK]:s[DRAG_WORK])>
            0.5*atom->rmass[i]*speed_min*speed_min)s[ORIGIN]=AERO_CANDIDATE;
  }
  if(evidence)attribute(i,initial);
  s[STATE]=(initial||s[LAUNCH_VZ]<vz_min)?UNKNOWN_AIR:SHORT_FLIGHT;
  if(event_mode==FULL)emit(i,initial?"initial_airborne":"takeoff");
  s[GROUND_STEPS]=0;
}
void FixAeolianMotion::emit(int i,const char *kind){
  double *s=array_atom[i],unwrapped[3];domain->unmap(atom->x[i],atom->image[i],unwrapped);
  std::fprintf(events,"%lld,%.12g,%s,%lld,%d,%.0f,%.0f,%.12g,%.12g,%.12g,%.12g,%.12g,%.0f,%.0f,%.12g",
    (long long)update->ntimestep,update->ntimestep*update->dt,kind,(long long)atom->tag[i],atom->type[i],
    s[TAKEOFF],s[ORIGIN],s[LAUNCH_VZ],(double(update->ntimestep)-s[TAKEOFF])*update->dt,
    s[RISE],unwrapped[0]-s[START_X],unwrapped[1]-s[START_Y],
    extended?s[SOURCE_IMPACT]:(s[IMPACT_VALID]?s[IMPACT_STEP]:-1),
    extended?s[SOURCE_PARTNER]:(s[IMPACT_VALID]?s[PARTNER]:0),extended?s[LAUNCH_WORK]:s[DRAG_WORK]);
  if(extended)std::fprintf(events,",%.12g,%.12g,%.12g,%.0f,%.0f,%.0f,%.0f,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g",
    s[LAUNCH_VX],s[LAUNCH_VY],s[START_Z],s[LEFT_CENSORED],s[PRIOR_LANDING],s[HIT_STEP],s[HIT_ID],
    s[HIT_VX],s[HIT_VY],s[HIT_VZ],atom->v[i][0],atom->v[i][1],atom->v[i][2]);
  if(evidence)for(int k=0;k<Launch::FIELDS;k++)
    std::fprintf(events,",%.12g",s[SNAPSHOT+k]);
  std::fputc('\n',events);
}
void FixAeolianMotion::end_of_step(){
  for(int i=0;i<atom->nlocal;++i){
    if(!(atom->mask[i]&groupbit))continue;
    double *s=array_atom[i];
    if(evidence)budget_end(i);
    if(s[SUPPORT]>0){
      if(s[ACTIVE]){
        if(carry)flush_carry(i);
        s[MAX_Z]=std::max(s[MAX_Z],atom->x[i][2]);s[RISE]=s[MAX_Z]-s[START_Z];
        const bool micro=!flight_ready(double(update->ntimestep)-s[TAKEOFF]);
        if(extended){++window[AeolianBranch::LANDINGS];if(micro)++window[AeolianBranch::MICRO];}
        if(event_mode==FULL)emit(i,"landing");
        if(event_mode==COMPACT && (!micro || s[LEFT_CENSORED]))emit(i,"complete_flight");
        if(!micro){
          if(evidence)s[INCOMING]=(s[HIT_STEP]>=0?s[HIT_VZ]:0.);
          s[LAST_LANDING]=double(update->ntimestep);s[LANDING_VALID]=1;
        }
        s[ACTIVE]=0;s[DRAG_WORK]=0;
      }
      s[AIR_STEPS]=0;s[GROUND_STEPS]++;
      update_creep(i);
      s[ORIGIN]=UNKNOWN;
    }else{
      if(!v3)reset_creep(i);
      if(!s[ACTIVE])start_flight(i,false);
      if(v3)update_creep(i);
      s[AIR_STEPS]=double(update->ntimestep)-s[TAKEOFF];
      s[MAX_Z]=std::max(s[MAX_Z],atom->x[i][2]);s[RISE]=s[MAX_Z]-s[START_Z];
      if(!s[LEFT_CENSORED] && s[LAUNCH_VZ]>=vz_min &&
         s[RISE]>=hop_dm*2*atom->radius[i] && flight_ready(s[AIR_STEPS]))
        s[STATE]=SALTATION;
      s[GROUND_STEPS]=0;
    }
    s[PREV_SUPPORT]=s[SUPPORT];
    if(extended)record_layer(i);
    if(v3)record_profile(i);
  }
  if(extended && ++window_steps==branch_every)write_layer();
  if(update->ntimestep%outstep)return;
  double a[12]={},b[12];
  for(int i=0;i<atom->nlocal;++i)if(atom->mask[i]&groupbit){
    int state=int(array_atom[i][STATE]);if(state<0||state>5)continue;
    a[state]++;a[6+state]+=atom->rmass[i]*atom->v[i][0]/(domain->xprd*domain->yprd);
    if(event_mode==FULL && array_atom[i][ACTIVE])emit(i,"flight_sample");
  }
  MPI_Allreduce(a,b,12,MPI_DOUBLE,MPI_SUM,world);
  if(comm->me==0){
    std::fprintf(counts,"%lld,%.12g",(long long)update->ntimestep,update->ntimestep*update->dt);
    for(double v:b)std::fprintf(counts,",%.12g",v);
    std::fprintf(counts,"\n");std::fflush(counts);
  }
  if(events)std::fflush(events);
}
void FixAeolianMotion::open_profile(){
  const std::string path=prefix+"_profile.csv";
  const std::string header="step,time,bin,z_lo_m,z_hi_m,N,M,Q,Q_pos,Q_up,Q_down,MVZ,E_trans,E_rot,"
    "Q_rest,Q_creep,Q_short_flight,Q_saltation,Q_unknown_air,Q_bed_activity,Q_low_slip,Q_high_slip,"
    "Q_mixed_slip,Q_no_slip_data,Q_pending,N_supported,N_geometric,N_gap_candidate,N_window_ready";
  std::ifstream old(path);std::string line;const bool exists=old.good();
  if(exists){
    if(!restored)error->one(FLERR,"Profile exists; use a fresh folder");
    std::getline(old,line);
    if(line!=header)error->one(FLERR,"Incompatible motion profile header");
    long long last=0,next;int bin=0,found;
    while(std::getline(old,line)){
      if(std::sscanf(line.c_str(),"%lld,%*f,%d,",&next,&found)!=2 || found!=bin ||
         next!=last+branch_every)error->one(FLERR,"Invalid motion profile row");
      if(++bin==MotionV3::bins){bin=0;last=next;}
    }
    if(bin || last!=update->ntimestep-window_steps)error->one(FLERR,"Profile does not match checkpoint");
    old.close();
  }else if(restored && update->ntimestep>window_steps)
    error->one(FLERR,"Missing motion profile for continuation");
  profile_file=std::fopen(path.c_str(),exists?"a":"w");
  if(!profile_file)error->one(FLERR,"Cannot write motion_profile.csv");
  if(!exists)std::fprintf(profile_file,"%s\n",header.c_str());
}
void FixAeolianMotion::record_profile(int i){
  using namespace MotionV3;
  const double *s=array_atom[i],*v=atom->v[i],*w=atom->omega[i];
  const double m=atom->rmass[i],px=m*v[0],r=atom->radius[i];
  double *a=profile.data()+COUNT*bin(atom->x[i][2],bounds);
  a[N]++;a[MASS]+=m;a[Q]+=px;a[POSITIVE]+=std::max(0.,px);
  a[v[2]>0?UP:DOWN]+=px;a[MVZ]+=m*v[2];
  a[KE]+=.5*m*(v[0]*v[0]+v[1]*v[1]+v[2]*v[2]);
  a[ROT]+=.2*m*r*r*(w[0]*w[0]+w[1]*w[1]+w[2]*w[2]);
  a[STATES+int(s[STATE])]+=px;
  if(s[STATE]==CREEP)a[slip_class(s[SLIP_RATIO])]+=px;
  if(s[ACTIVE] && !s[LEFT_CENSORED] && !flight_ready(s[AIR_STEPS]))a[PENDING]+=px;
  a[SUPPORTED]+=s[SUPPORT]>0;
  a[GEOMETRIC]+=s[GEOM]>0;
  a[PROVISIONAL_GAP]+=s[GAP_OK];
  a[WINDOW_READY]+=s[CREEP_WINDOW_S]>0;
}
void FixAeolianMotion::write_profile(){
  using namespace MotionV3;
  Profile sum{};
  MPI_Reduce(profile.data(),sum.data(),int(sum.size()),MPI_DOUBLE,MPI_SUM,0,world);
  if(comm->me==0){
    const double area=domain->xprd*domain->yprd;
    for(int i=0;i<bins;i++){
      const double lo=i?std::max(domain->boxlo[2],bounds[i-1]):domain->boxlo[2];
      const double hi=i==bins-1?domain->boxhi[2]:std::min(domain->boxhi[2],bounds[i]);
      std::fprintf(profile_file,"%lld,%.12g,%d,%.17g,%.17g",(long long)update->ntimestep,
                   update->ntimestep*update->dt,i,std::min(lo,domain->boxhi[2]),std::max(hi,domain->boxlo[2]));
      for(int k=0;k<COUNT;k++){
        const double divisor=(k==N||k>=SUPPORTED)?1.:area;
        std::fprintf(profile_file,",%.16g",sum[i*COUNT+k]/(window_steps*divisor));
      }
      std::fputc('\n',profile_file);
    }
    if(std::fflush(profile_file)||std::ferror(profile_file))error->one(FLERR,"Motion profile write failed");
  }
  profile.fill(0);
}
void FixAeolianMotion::record_layer(int i){
  using namespace AeolianBranch;
  double *s=array_atom[i];const double m=atom->rmass[i],px=m*atom->v[i][0];
  const double height=atom->x[i][2]-cutoff;
  const bool above=height>0;
  budget(window,s[OLD_ABOVE]!=0,above,s[OLD_PX],s[HALF_PX],px,s[OLD_DRAG],s[DRAG_X],
         s[OLD_CONTACT],s[CONTACT_X],0.5*update->dt,window_steps==0,window_steps+1==branch_every);
  if(above){
    ++window[N];window[MASS]+=m;window[Q]+=px;
    window[atom->v[i][2]>0?UP:DOWN]+=px;
    window[height<0.002?LOW:(height<0.012?MID:HIGH)]+=px;
    if(atom->type[i]==3)window[INJECTED_TYPE]+=px;
    window[STATES+int(s[STATE])]+=px;
    const int origin=int(s[ORIGIN]);
    window[s[ACTIVE]?(origin<5?ORIGINS+origin:INDIRECT+origin-5):SUPPORTED]+=px;
    if(carry && s[ACTIVE])s[CARRY_PSUM]+=px;
  }
  if(carry && window_steps+1==branch_every)flush_carry(i);
  s[OLD_ABOVE]=above;s[OLD_PX]=px;s[OLD_DRAG]=s[DRAG_X];s[OLD_CONTACT]=s[CONTACT_X];
}
void FixAeolianMotion::flush_carry(int i){
  double *s=array_atom[i];
  if(s[CARRY_PSUM]==0)return;
  const auto end=update->ntimestep+branch_every-window_steps-1;
  const double scale=update->dt/(domain->xprd*domain->yprd);
  std::fprintf(carry,"%lld,%lld,%.0f,%.16g,%lld\n",(long long)end,(long long)atom->tag[i],
               s[TAKEOFF],scale*s[CARRY_PSUM],(long long)update->ntimestep);
  s[CARRY_PSUM]=0;
}
void FixAeolianMotion::write_layer(){
  using namespace AeolianBranch;
  Window total{};MPI_Reduce(window.data(),total.data(),SIZE,MPI_DOUBLE,MPI_SUM,0,world);
  if(comm->me==0){
    const double area=domain->xprd*domain->yprd;
    for(int k=0;k<window_size();++k){
      if(k>=N)total[k]/=window_steps;
      if(k<N_IN || k>=MASS)total[k]/=area;
    }
    const double change=total[P_END]-total[P_START];
    std::fprintf(layer,"%lld,%.12g,%.12g",(long long)update->ntimestep,update->ntimestep*update->dt,window_steps*update->dt);
    for(double value:total)std::fprintf(layer,",%.16g",value);
    std::fprintf(layer,",%.16g,%.16g,%d\n",change-total[J_DRAG]-total[J_CONTACT]-total[P_IN]+total[P_OUT],
                 change-total[STAY]-total[ENTER]-total[LEAVE],comm->nprocs);
    std::fflush(layer);
  }
  if(v3)write_profile();
  window.fill(0);window_steps=0;
  if(carry)std::fflush(carry);
}
void FixAeolianMotion::reset_creep(int i){
  double *s=array_atom[i];AeolianMotion::reset_creep(s+CREEP_HISTORY);
  s[CREEP_NET_DM]=s[CREEP_COHERENCE]=s[CREEP_WINDOW_S]=s[CREEP_READY]=s[CREEP_NEAR_BED]=0;
}
void FixAeolianMotion::update_creep(int i){
  double *s=array_atom[i];
  const double diameter=2*atom->radius[i];
  // Conservative settled-plane proxy, not a reconstructed local bed surface.
  const bool near_bed=atom->x[i][2]>=surface-creep_depth_dm*diameter &&
                      atom->x[i][2]<=surface+bed_band;
  if(v3){
    double x[3];domain->unmap(atom->x[i],atom->image[i],x);
    double *h=s+CREEP_HISTORY;
    const bool supported=s[SUPPORT]>0;
    const bool had_gap=s[EXTRA+MotionV3::GAP_STEPS]>0;
    s[GAP_OK]=MotionV3::advance(h,s+EXTRA,criteria,supported,near_bed,
         double(update->ntimestep),update->dt,x[0],x[1],x[2],diameter,creep_window_s,
         creep_net_dm,creep_coherence);
    if(!near_bed || (!supported && !s[GAP_OK]) ||
       (supported && had_gap && h[AeolianMotion::DURATION]==0 &&
        h[AeolianMotion::START_STEP]==double(update->ntimestep))){
      s[BED_STEPS]=0;s[BED_WORK]=0;
      if(evidence){s[BOOK+Launch::LENGTH]=0;s[HIT_DIRECT]=s[HIT_CHAIN]=0;}
    }
    if(supported && near_bed)++s[BED_STEPS];
    s[CREEP_NET_DM]=h[AeolianMotion::NET_DM];s[CREEP_COHERENCE]=h[AeolianMotion::COHERENCE];
    s[CREEP_WINDOW_S]=h[AeolianMotion::DURATION];s[CREEP_READY]=h[AeolianMotion::QUALIFIED];
    s[CREEP_NEAR_BED]=near_bed?1:0;
    if(!supported)return;
  }else if(!near_bed)reset_creep(i);
  else {
    double x[3];domain->unmap(atom->x[i],atom->image[i],x);
    double *h=s+CREEP_HISTORY;
    AeolianMotion::advance_creep(h,double(update->ntimestep),update->dt,x[0],x[1],diameter,
                                 creep_window_s,creep_net_dm,creep_coherence);
    s[CREEP_NET_DM]=h[AeolianMotion::NET_DM];s[CREEP_COHERENCE]=h[AeolianMotion::COHERENCE];
    s[CREEP_WINDOW_S]=h[AeolianMotion::DURATION];s[CREEP_READY]=h[AeolianMotion::QUALIFIED];
  }
  s[CREEP_NEAR_BED]=near_bed?1:0;
  const double *v=atom->v[i];
  s[STATE]=AeolianMotion::supported_state(std::sqrt(v[0]*v[0]+v[1]*v[1]+v[2]*v[2]),
            std::hypot(v[0],v[1]),speed_min,near_bed,s[CREEP_READY]>0);
}
void FixAeolianMotion::grow_arrays(int n){memory->grow(array_atom,n,N_COLS,"motion:state");nmax=n;}
void FixAeolianMotion::set_arrays(int i){
  std::fill(array_atom[i],array_atom[i]+N_COLS,0.0);
  array_atom[i][IMPACT_STEP]=array_atom[i][TAKEOFF]=array_atom[i][LAST_LANDING]=-1;
  reset_creep(i);
}
void FixAeolianMotion::copy_arrays(int i,int j,int){std::copy(array_atom[i],array_atom[i]+N_COLS,array_atom[j]);}
int FixAeolianMotion::pack_exchange(int i,double *b){std::copy(array_atom[i],array_atom[i]+N_COLS,b);return N_COLS;}
int FixAeolianMotion::unpack_exchange(int i,double *b){std::copy(b,b+N_COLS,array_atom[i]);return N_COLS;}
int FixAeolianMotion::pack_restart(int i,double *b){
  const int n=restart_cols();b[0]=n+1;
  std::copy_n(array_atom[i],n,b+1);return n+1;
}
void FixAeolianMotion::unpack_restart(int i,int nth){
  int m=0;for(int k=0;k<nth;++k)m+=int(atom->extra[i][m]);
  const int n=restart_cols();
  if(int(atom->extra[i][m])!=n+1)error->one(FLERR,"Motion restart schema differs; use the same diagnostic version or a settled bed");
  std::copy_n(atom->extra[i]+m+1,n,array_atom[i]);
}
int FixAeolianMotion::size_restart(int){return restart_cols()+1;}
int FixAeolianMotion::maxsize_restart(){return size_restart(0);}
void FixAeolianMotion::write_restart(FILE *fp){
  std::vector<double> s={evidence?5.0:v3?4.0:(extended?3.0:2.0),surface,hop_dm,speed_min,vz_min,memory_s,min_flight_s,bed_band,update->dt,
                    creep_window_s,creep_net_dm,creep_coherence,creep_depth_dm};
  if(extended){
    AeolianBranch::Window total{};MPI_Reduce(window.data(),total.data(),AeolianBranch::SIZE,MPI_DOUBLE,MPI_SUM,0,world);
    s.insert(s.end(),{cutoff,double(branch_every),double(event_mode),double(window_steps)});
    s.insert(s.end(),total.begin(),total.begin()+window_size());
    if(v3){
      MotionV3::Profile sum{};
      MPI_Reduce(profile.data(),sum.data(),int(sum.size()),MPI_DOUBLE,MPI_SUM,0,world);
      s.insert(s.end(),{criteria.min_cos,criteria.on,criteria.off,criteria.occupancy,criteria.gap_s,criteria.gap_d});
      s.insert(s.end(),sum.begin(),sum.end());
      if(evidence)s.insert(s.end(),{chain_s,approach_min,work_factor});
    }
  }
  if(comm->me==0){int n=s.size()*sizeof(double);std::fwrite(&n,sizeof(int),1,fp);std::fwrite(s.data(),sizeof(double),s.size(),fp);}
}
void FixAeolianMotion::restart(char *buf){
  const double *s=(double *)buf;
  if(s[0]!=(evidence?5:v3?4:(extended?3:2)))error->all(FLERR,"Motion restart schema differs; restore matching input or start from a settled bed");
  if(s[1]!=surface||s[2]!=hop_dm||s[3]!=speed_min||s[4]!=vz_min||
     s[5]!=memory_s||s[6]!=min_flight_s||s[7]!=bed_band||s[8]!=update->dt||
     s[9]!=creep_window_s||s[10]!=creep_net_dm||s[11]!=creep_coherence||s[12]!=creep_depth_dm)
    error->all(FLERR,"Motion restart thresholds or timestep differ");
  restored=true;
  if(extended){
    if(s[13]!=cutoff||s[14]!=branch_every||s[15]!=event_mode)error->all(FLERR,"Fixed-plane diagnostic checkpoint settings differ");
    window_steps=int(s[16]);window.fill(0);
    if(comm->me==0)std::copy_n(s+17,window_size(),window.begin());
    if(v3){
      const double *p=s+17+window_size();
      const double *e=p+6+profile.size();
      if(evidence && (e[0]!=chain_s||e[1]!=approach_min||e[2]!=work_factor))
        error->all(FLERR,"Origin settings differ from checkpoint");
      if(p[0]!=criteria.min_cos||p[1]!=criteria.on||p[2]!=criteria.off||
         p[3]!=criteria.occupancy||p[4]!=criteria.gap_s||p[5]!=criteria.gap_d)
        error->all(FLERR,"Support or gap criteria differ from checkpoint");
      profile.fill(0);
      if(comm->me==0)std::copy_n(p+6,profile.size(),profile.begin());
    }
  }
}
void FixAeolianMotion::post_run(){
  for(int i=0;i<atom->nlocal;++i){
    double *s=array_atom[i];
    if(!(atom->mask[i]&groupbit)||!s[ACTIVE])continue;
    if(event_mode==FULL)emit(i,"flight_sample");
    if(event_mode==COMPACT && (s[LEFT_CENSORED] || flight_ready(update->ntimestep-s[TAKEOFF])))
      emit(i,"open_flight");
  }
  if(events)std::fflush(events);if(counts)std::fflush(counts);
}
int FixAeolianMotion::pack_forward_comm(int n,int *indices,double *b,int,int *){
  int m=0;
  for(int k=0;k<n;++k){
    const auto s=array_atom[indices[k]];b[m++]=s[AIR_STEPS];
    if(evidence){b[m++]=s[SEED_STEP];b[m++]=s[SEED_ID];}
  }
  return m;
}
void FixAeolianMotion::unpack_forward_comm(int n,int first,double *b){
  int m=0;
  for(int k=0;k<n;++k){
    auto s=array_atom[first+k];s[AIR_STEPS]=b[m++];
    if(evidence){s[SEED_STEP]=b[m++];s[SEED_ID]=b[m++];}
  }
}
double FixAeolianMotion::memory_usage(){return double(nmax)*N_COLS*sizeof(double);}
