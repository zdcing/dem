// GPL-2.0-or-later. Mean-wind feedback reconstructed from Kamath et al. (2022).
#include "fix_kamath_wind.h"
#include "wind_upper.h"
#include "fix_aeolian_motion.h"
#include "modify.h"
#include <limits>
#include <sstream>
#include <iomanip>
#include "atom.h"
#include "memory.h"
#include "neighbor.h"
#include "neigh_list.h"
#include "neigh_request.h"
#include "comm.h"
#include "domain.h"
#include "error.h"
#include "update.h"
#include "utils.h"
#include <algorithm>
#include <cmath>
#include <cstring>
#include <fstream>
#include <string>
using namespace LAMMPS_NS;
using namespace FixConst;
FixKamathWind::FixKamathWind(LAMMPS *lmp,int narg,char **arg):Fix(lmp,narg,arg) {
  // fix ID mobile kamath/wind ustar rho mu dm hbase dz every alpha out dynamic prefix zcut
  // Optional model selector precedes the existing sine suffix. Old inputs keep their physics.
  bool sliced=false;
  if(narg>=19 && std::strcmp(arg[16],"nearbed")==0){
    if(!std::strcmp(arg[17],"sheltered"))sheltered=exposed=true;
    else if(std::strcmp(arg[17],"exposed")==0)exposed=true;
    else if(std::strcmp(arg[17],"center")!=0)error->all(FLERR,"Invalid nearbed drag");
    if(std::strcmp(arg[18],"interpolated")==0)interpolate=true;
    else if(!std::strcmp(arg[18],"sliced"))sliced=true;
    else if(std::strcmp(arg[18],"grid")!=0)error->all(FLERR,"Invalid nearbed surface");
  }
  if(narg>=19 && (!std::strcmp(arg[narg-3],"coupled")||!std::strcmp(arg[narg-3],"unsteady"))){
    unsteady=!std::strcmp(arg[narg-3],"unsteady");
    coupled=!unsteady;
    tolerance=utils::numeric(FLERR,arg[narg-2],false,lmp);
    limit=utils::inumeric(FLERR,arg[narg-1],false,lmp);
    if(!(tolerance>0 && tolerance<1)||limit<2||limit>1000)
      error->all(FLERR,"Invalid wind tolerance or iteration limit");
    narg-=3;
  }
  lid=domain->zprd;
  // V6.5 retains the V6.4 pressure/stress protocol and adds a mesh count.
  if(narg>=20 && !std::strcmp(arg[narg-4],"upper651"))
    error->all(FLERR,"Archived reflecting upper651 input. Regenerate transport with upper652");
  surface_lid=narg>=20 && !std::strcmp(arg[narg-4],"upper652");
  if(surface_lid || (narg>=20 && !std::strcmp(arg[narg-4],"upper65"))){
    const int cells=utils::inumeric(FLERR,arg[narg-1],false,lmp);
    if(cells!=518 && cells!=1036)error->all(FLERR,"upper65 requires 518 or 1036 air cells");
    refined=cells/518;
    --narg;
  }
  v64=refined || (narg>=19 && !std::strcmp(arg[narg-3],"upper64"));
  if(v64 || (narg>=19 && !std::strcmp(arg[narg-3],"upper63"))){
    if(!unsteady||!sheltered)error->all(FLERR,"upper63 requires unsteady sheltered wind");
    upper=true;
    lid=utils::numeric(FLERR,arg[narg-2],false,lmp);
    zref=utils::numeric(FLERR,arg[narg-1],false,lmp);
    narg-=3;
  }
  if(sheltered && (!sliced||(!coupled&&!unsteady)))
    error->all(FLERR,"Sheltered drag requires sliced bed and coupled/unsteady solver");
  if(sheltered){
    if(narg<29 || std::strcmp(arg[25],"boundary") || std::strcmp(arg[26],"dynamic_offset"))
      error->all(FLERR,"V6.2 air boundary must be dynamic_offset");
    reference_override=utils::numeric(FLERR,arg[27],false,lmp);
    frame_stride=utils::inumeric(FLERR,arg[28],false,lmp);
    if(!(reference_override>=0 && reference_override<domain->zprd) || frame_stride<0)
      error->all(FLERR,"Invalid V6.2 half reference or trace stride");
  }
  const int pos=sheltered?29:sliced?21:((narg>=19 && std::strcmp(arg[16],"nearbed")==0)?19:16);
  if(narg!=pos&&narg!=pos+4)error->all(FLERR,"kamath/wind: optional suffix sine amplitude period start");
  us=utils::numeric(FLERR,arg[3],false,lmp);rho=utils::numeric(FLERR,arg[4],false,lmp);
  mu=utils::numeric(FLERR,arg[5],false,lmp);dm=utils::numeric(FLERR,arg[6],false,lmp);
  hbase=utils::numeric(FLERR,arg[7],false,lmp);h0=hbase;
  dz=utils::numeric(FLERR,arg[8],false,lmp);
  interval=utils::inumeric(FLERR,arg[9],false,lmp);alpha=utils::numeric(FLERR,arg[10],false,lmp);
  outstep=utils::inumeric(FLERR,arg[11],false,lmp);dynamic_bed=utils::inumeric(FLERR,arg[12],false,lmp);
  z0=utils::numeric(FLERR,arg[13],false,lmp);prefix=arg[14];zcut=utils::numeric(FLERR,arg[15],false,lmp);kappa=0.4;
  base_us=us;
  if(narg==pos+4){
    pressure=v64 && !std::strcmp(arg[pos],"pressure");
    if(!pressure && std::strcmp(arg[pos],"sine"))error->all(FLERR,"Expected sine or pressure, amplitude period start");
    gust_amp=utils::numeric(FLERR,arg[pos+1],false,lmp);
    gust_period=utils::numeric(FLERR,arg[pos+2],false,lmp);
    gust_start=utils::numeric(FLERR,arg[pos+3],false,lmp);
  }
  if(!std::isfinite(base_us)||!std::isfinite(gust_amp)||!std::isfinite(gust_period)||!std::isfinite(gust_start)||gust_amp<0||(pressure?gust_amp==0:gust_amp>=base_us)||gust_period<=0||gust_start<0)
    error->all(FLERR,"Require finite u0>amplitude>=0, period>0, start>=0");
  if(us<=0||rho<=0||mu<=0||dm<=0||dz<=0||z0<=0||zcut<0||zcut>=domain->boxhi[2]||interval<1||outstep<1||alpha<=0||alpha>1||outstep%interval)
    error->all(FLERR,"Invalid kamath/wind parameters (out must be a multiple of every)");
  if(sliced){
    const double scale=utils::numeric(FLERR,arg[19],false,lmp);
    const double phi=utils::numeric(FLERR,arg[20],false,lmp);
    if(!dynamic_bed||!(scale>=.025&&scale<=.5&&phi>0&&phi<1))
      error->all(FLERR,"Sliced bed needs dynamic bed, spacing 0.025 to 0.5 d and 0 < phi < 1");
    // Keep a generous guard region above the settled plane. Failure to find
    // a bracket is fatal. Never substitute the upper edge or the bed floor.
    const double ceiling=std::min(domain->zprd,std::max(hbase+16*dm,zcut+10*dm));
    slices=std::make_unique<KamathWind::BedSlices>(scale*dm,phi,ceiling);
  }
  if(sheltered){
    air_offset=utils::numeric(FLERR,arg[21],false,lmp);
    reach=utils::numeric(FLERR,arg[22],false,lmp)*dm;
    strips=utils::inumeric(FLERR,arg[23],false,lmp);
    diam_limit=utils::numeric(FLERR,arg[24],false,lmp);
    air_floor=zcut+dm*(air_offset-.5);
    if(!(air_offset>=-.5 && air_offset<=.5 && air_floor>=0 && air_floor<domain->zprd-dz &&
         reach>=0 && reach<=3*dm && strips>=4 && strips<=128 &&
         diam_limit>=.999999*dm && diam_limit<.5*domain->yprd && reach<.5*domain->xprd))
      error->all(FLERR,"Invalid V6.1 air offset, reach, strips, domain or diameter limit");
    peratom_flag=1;size_peratom_cols=3;peratom_freq=1;
  }
  if(!(lid>dz && lid/dz<=1000000))error->all(FLERR,"Invalid air height or grid size");
  nb=int(std::ceil(lid/dz-(upper?1.e-10:0.)));dz=lid/nb;
  if(refined){
    if(surface_lid && (domain->boxlo[2]!=0. || domain->boxhi[2]!=lid))
      error->all(FLERR,"V6.5.2 requires coincident DEM and air lids");
    if(lid!=.30 || domain->zprd>lid)
      error->all(FLERR,"upper65 requires 0.30 m air top and DEM top at or below it");
    nb=518*refined;
    dz=lid/nb; // nominal restart field only. All V6.5 lookups use physical faces.
  }
  if(upper){
    clean_floor=air_floor;
    if(!(zref>clean_floor && std::max(zref,clean_floor+100*dm)<=lid-(refined?.001/refined:.5*dz)))
      error->all(FLERR,"Reference or 100d probe outside resolved air column");
    positive.assign(nb+2,0.);
    if(comm->me==0){
      zero.assign(nb,0.);
      clean=std::make_unique<KamathWind::AirColumn>(nb,dz,rho,mu,z0,kappa,refined);
      if(!clean->initialize(clean_floor,rho*base_us*base_us))error->one(FLERR,"Invalid clean air geometry");
      clean_start=clean->momentum();
    }
  }
  local.assign(4*nb,0);global.assign(4*nb,0);tau.assign(nb,0);
  wind=std::make_unique<KamathWind::Profile>(nb,dz,h0,z0,kappa,rho,us);
  if(unsteady){
    if(nb<2||!(hbase>=0 && hbase<(lid-(refined?.002/refined:dz))))error->all(FLERR,"Invalid unsteady air grid");
    air=std::make_unique<KamathWind::AirColumn>(nb,dz,rho,mu,z0,kappa,refined);
    previous_bin.assign(nb,0.);current_bin.assign(nb,0.);
  }
  restart_global=1;nevery=1;
}
FixKamathWind::~FixKamathWind(){if(frames)std::fclose(frames);if(sheltered)memory->destroy(array_atom);if(stats)std::fclose(stats);if(profiles)std::fclose(profiles);}
double FixKamathWind::simulation_time() const {
  // The fixed-step unsteady protocol starts transport at step zero.
  // Use one clock across restart boundaries, including at a phase wrap.
  if(unsteady)return double(update->ntimestep)*update->dt;
  return update->atime+(update->ntimestep-update->atimestep)*update->dt;
}
double FixKamathWind::prescribed_us(double t) const {
  if(pressure||t<=gust_start||gust_amp==0)return base_us;
  return base_us+gust_amp*std::sin(2*KamathWind::pi*std::fmod(t-gust_start,gust_period)/gust_period);
}
int FixKamathWind::setmask(){return POST_FORCE|END_OF_STEP|(upper?POST_INTEGRATE:0);}
// V6.5.2. All ranks make the decision before atom migration or another kick.
// A single scalar collective on normal parallel steps. Only a failure needs
// further reductions. Verlet velocities here are the drift (half-step) values.
void FixKamathWind::check_lid(bool initial){
  int first=-1,hits=0;
  double lag=-1.;
  for(int i=0;i<atom->nlocal;++i)if(atom->mask[i]&groupbit){
    const double cap=lid-atom->radius[i],z=atom->x[i][2];
    if(!(z>=cap))continue;
    ++hits;
    const double vz=atom->v[i][2];
    const double dt=(!initial && vz>0.)?std::clamp((z-cap)/vz,0.,update->dt):0.;
    if(first<0 || dt>lag || (dt==lag && atom->tag[i]<atom->tag[first])){
      first=i;lag=dt;
    }
  }
  double global_lag=lag;
  if(comm->nprocs>1)MPI_Allreduce(&lag,&global_lag,1,MPI_DOUBLE,MPI_MAX,world);
  if(global_lag<0.)return;

  tagint candidate=(first>=0 && lag==global_lag)?atom->tag[first]:std::numeric_limits<tagint>::max();
  tagint selected;
  MPI_Allreduce(&candidate,&selected,1,MPI_LMP_TAGINT,MPI_MIN,world);
  int owner=(first>=0 && lag==global_lag && atom->tag[first]==selected)?comm->me:comm->nprocs;
  int writer;
  MPI_Allreduce(&owner,&writer,1,MPI_INT,MPI_MIN,world);
  double local_values[2]={double(hits),0.},totals[2];
  for(int j=0;j<atom->nlocal;++j)if(atom->mask[j]&groupbit)
    local_values[1]+=atom->rmass[j]*atom->v[j][0];
  MPI_Allreduce(local_values,totals,2,MPI_DOUBLE,MPI_SUM,world);

  int saved=0;
  if(comm->me==writer){
    const int i=first;
    const double *x=atom->x[i],*v=atom->v[i];
    const double r=atom->radius[i],t=simulation_time(),hit_time=t-lag;
    const bool periodic=gust_amp>0. && hit_time>=gust_start;
    double launch=-1;int origin=-1;bool censored=false;
    if(!initial)for(auto *fix:modify->get_fix_by_style("^aeolian/motion$")){
      auto *motion=dynamic_cast<FixAeolianMotion*>(fix);
      if(motion && motion->flight_at_lid(this,i,launch,origin,censored))break;
    }
    static const char *names[]={"unknown","splash_candidate","rebound","aerodynamic_candidate",
                                "injected","indirect_candidate","mixed_candidate"};
    std::ostringstream out;
    out<<std::setprecision(17);
    auto optional=[&](bool present,double value){
      if(present && std::isfinite(value))out<<value;else out<<"null";
    };
    out<<"{\n  \"status\":\"INVALID\", \"reason\":\"particle_top_contact\", \"version\":\"6.5.2\","
       <<"\n  \"step\":"<<update->ntimestep<<", \"step_time_s\":"<<t<<", \"contact_time_s\":"<<hit_time
       <<", \"stage\":\""<<(initial?"initial_or_restart":"verlet_drift")<<"\","
       <<"\n  \"owner_rank\":"<<writer<<", \"contacts_this_step\":"<<totals[0]
       <<", \"particle_id\":"<<selected<<", \"type\":"<<atom->type[i]<<", \"diameter_m\":"<<2*r
       <<", \"lid_m\":"<<lid<<", \"air_cells\":"<<nb<<","
       <<"\n  \"position_at_detection_m\":["<<x[0]<<","<<x[1]<<","<<x[2]<<"],"
       <<"\n  \"position_at_contact_m\":["<<x[0]-lag*v[0]<<","<<x[1]-lag*v[1]<<","<<x[2]-lag*v[2]<<"],"
       <<"\n  \"velocity_mps\":["<<v[0]<<","<<v[1]<<","<<v[2]<<"], \"overshoot_m\":"<<x[2]-(lid-r)<<","
       <<"\n  \"driver\":\""<<(pressure?"pressure":"stress")<<"\", \"gust_start_s\":"<<gust_start
       <<", \"period_s\":"<<gust_period<<", \"phase_cycles\":";
    optional(periodic,periodic?std::fmod(hit_time-gust_start,gust_period)/gust_period:0.);
    out<<", \"Q_all_instant_kg_m_s\":"<<totals[1]/area<<","
       <<"\n  \"origin\":";
    if(origin>=0 && origin<=6)out<<'"'<<names[origin]<<'"';else out<<"null";
    out<<", \"left_censored\":";
    if(launch>=0)out<<(censored?"true":"false");else out<<"null";
    out<<", \"takeoff_step\":";optional(launch>=0 && !censored,launch);
    out<<", \"flight_time_s\":";optional(launch>=0 && !censored,hit_time-launch*update->dt);
    out<<", \"tracked_air_time_s\":";optional(launch>=0,hit_time-launch*update->dt);
    out<<"\n}\n";
    // The file itself is the invalidity marker. Even a truncated record
    // blocks postprocessing. Keep a second copy in the captured error stream.
    const std::string record=out.str();
    std::ofstream file("INVALID_CASE.json",std::ios::out|std::ios::trunc);
    file<<record;
    file.close();
    saved=file.good()?1:0;
    std::fputs(record.c_str(),stderr);
  }
  std::fflush(nullptr);
  MPI_Bcast(&saved,1,MPI_INT,writer,world);
  if(!saved)error->all(FLERR,"INVALID CASE: top contact, cannot save INVALID_CASE.json. See stderr");
  error->all(FLERR,"INVALID CASE: particle {} touched top at step {}. See INVALID_CASE.json",selected,update->ntimestep);
}

void FixKamathWind::post_integrate(){
  if(surface_lid){check_lid(false);return;}
  // Archived center-plane protocols only. Formal upper652 never reflects.
  for(int i=0;i<atom->nlocal;i++)if(atom->mask[i]&groupbit){
    double &z=atom->x[i][2];
    const double cap=domain->boxhi[2];
    if(z>cap){
      z=cap-(z-cap);
      atom->v[i][2]*=-1.;
      ++reflections;
    }
  }
}


void FixKamathWind::init(){
  if(!atom->radius_flag||!atom->rmass_flag)error->all(FLERR,"kamath/wind requires atom_style sphere");
  if(domain->boxlo[2]!=0||domain->triclinic||!domain->xperiodic||!domain->yperiodic)
    error->all(FLERR,"kamath/wind requires orthogonal x/y periodic box with zlo=0");
  if(std::strcmp(update->integrate_style,"verlet"))error->all(FLERR,"kamath/wind requires Verlet");
  area=domain->xprd*domain->yprd;
  if(surface_lid){
    int invalid=0;
    if(comm->me==0)invalid=std::ifstream("INVALID_CASE.json").good();
    MPI_Bcast(&invalid,1,MPI_INT,0,world);
    if(invalid)error->all(FLERR,"INVALID CASE: existing INVALID_CASE.json blocks restart and reuse of this output directory");
    check_lid(true);
  }
  if(sheltered){
    for(int i=0;i<atom->nlocal;i++)if(2*atom->radius[i]>diam_limit*(1+1.e-10))
      error->one(FLERR,"Grain exceeds shelter neighbour diameter limit");
    if(reach>0){
      auto *req=neighbor->add_request(this,NeighConst::REQ_FULL);
      req->set_cutoff(std::hypot(reach,diam_limit));
    }
  }
  if(!restored){wind_time=simulation_time();us=prescribed_us(wind_time);}
  wind->ustar=us;
  wind->h0=bottom();
  if(!unsteady)wind->rebuild(tau);
  else {
    if(air_ready && air_dt!=update->dt)error->all(FLERR,"Cannot change unsteady time step");
    air_dt=update->dt;
    if(pressure && gust_period<4*air_dt*outstep)
      error->all(FLERR,"Pressure driver requires at least four transport samples per cycle");
  }
  if(comm->me==0&&!stats){
    bool existing=false;
    std::ifstream previous(prefix+".csv");std::string line;
    if(previous.good()){
      existing=true;
      if(!restored)error->one(FLERR,"Transport output exists; use a fresh case/prefix");
      std::getline(previous,line);
      if(surface_lid!=(line.find(",z_surface_max,")!=std::string::npos) ||
         v64!=(line.find(",air_J_pressure,")!=std::string::npos) ||
         upper!=(line.find(",N_top_reflect,")!=std::string::npos) ||
         (sheltered)!=(line.find("h_air_force")!=std::string::npos) ||
         sheltered!=(line.find("A_effective_m2")!=std::string::npos) ||
         bool(slices)!=(line.find("bed_phi_peak")!=std::string::npos) ||
         unsteady!=(line.find("air_momentum_end")!=std::string::npos) ||
         coupled!=(line.find("coupling_max_residual")!=std::string::npos))
        error->one(FLERR,"Wind solver/output header mismatch");
      legacy_csv=line.find("N_exposed")==std::string::npos;
      if(line.find("ustar_applied")==std::string::npos)error->one(FLERR,"Old CSV schema; use a fresh output prefix");
      long long last=-1;
      while(std::getline(previous,line)){
        if(line.empty())continue;
        try{size_t n=0;long long step=std::stoll(line,&n);
          if(n>=line.size()||line[n]!=','||step<=last)throw 1;
          last=step;
        }catch(...){error->one(FLERR,"Invalid/nonmonotone transport CSV");}
      }
      const long long boundary=(long long)update->ntimestep-nobs;
      if(last!=boundary && !(last<0 && boundary==0))
        error->one(FLERR,"CSV must end at the last completed checkpoint window; trim abandoned outputs before resume");
    }
    if(unsteady){
      if(restored && !existing && update->ntimestep>nobs)
        error->one(FLERR,"Missing unsteady transport history");
      check_profile_tail();
    }
    if(frame_stride){
      const std::string path=prefix+"_boundary.csv";
      std::ifstream f(path);
      const std::string header="step,h_air_force,h_air,h0_half_bulk,h_half_initial";
      if(restored){
        if(!std::getline(f,line)||line!=header)error->one(FLERR,"Missing boundary history");
        long long last=-frame_stride,step;
        while(std::getline(f,line)){
          if(std::sscanf(line.c_str(),"%lld,",&step)!=1 || step!=last+frame_stride ||
             std::count(line.begin(),line.end(),',')!=4)
            error->one(FLERR,"Broken boundary history");
          last=step;
        }
        if(last!=update->ntimestep-update->ntimestep%frame_stride)
          error->one(FLERR,"Boundary history must end at checkpoint frame");
      }else if(f.good())error->one(FLERR,"Boundary history exists");
      f.close();
      frames=std::fopen(path.c_str(),restored?"a":"w");
      if(!frames)error->one(FLERR,"Cannot open boundary history");
      if(!restored)std::fprintf(frames,"%s\n",header.c_str());
    }
    stats=std::fopen((prefix+".csv").c_str(),restored?"a":"w");
    profiles=std::fopen((prefix+"_profiles.csv").c_str(),restored?"a":"w");
    if(!stats||!profiles)error->one(FLERR,"Cannot open kamath/wind output");
    if(!existing){
      std::fprintf(stats,"step,time,window_s,Q_all,Q_above_h0,M_above_h0,Q_salt_fixed,M_salt_fixed,P_end,drag_mean,bed_stress_mean,budget_residual,h0,min_air_stress_ratio,clipped_updates,wind_updates,N_above_h0,N_near_top,ustar_applied,ustar_command,wind_time,phase,N_exposed,N_partial");
      if(slices)std::fprintf(stats,",bed_phi_peak,bed_phi_lower,bed_phi_upper,bed_bridged_gaps,bed_max_jump_d");
      if(sheltered)std::fprintf(stats,",h_air,h_reference,phi_bulk,h0_half_bulk,h0_gradient,h0_phi05,h0_phi10,h0_phi15,bulk_reliable,N_effective,N_sheltered,A_clear_m2,A_effective_m2,blocked_fraction");
      if(sheltered){
        std::fprintf(stats,",h_half_initial,h_air_start,h_air_force,air_max_jump_d,air_travel_d,air_weak_updates");
        if(unsteady)std::fprintf(stats,",air_J_swept,air_abs_J_remap,air_abs_J_folded,air_max_remap_error,air_max_exchange_error");
      }
      if(coupled)std::fprintf(stats,",coupling_evaluations,coupling_max_evals,coupling_backtracks,coupling_max_residual");
      if(unsteady)std::fprintf(stats,",air_evaluations,air_max_evals,air_backtracks,air_max_residual,air_negative_updates,air_momentum_start,air_momentum_end,air_J_top,air_J_wall,air_J_grains,air_J_remap,air_budget_residual,air_exchange_residual,air_max_step_error,air_tau_top,air_tau_wall,air_U_1d,air_U_5d,air_U_10d");
      if(surface_lid)std::fprintf(stats,",z_surface_max");
      if(upper)std::fprintf(stats,",z_max,top_clearance,N_top_reflect,Q_top_fraction,z_Q99,Q_positive_layer,air_tau_step,air_U_ref,air_tau_ref,air_U_20d,air_U_50d,air_U_100d,air_U_top_cell,air_tau_1d,air_tau_5d,air_tau_10d,air_tau_20d,air_tau_50d,air_tau_100d,clean_U_ref,clean_tau_ref,clean_U_5d,clean_tau_wall");
      if(v64)std::fprintf(stats,",pressure_driver,air_pressure_U,air_pressure_a,air_dpdx,air_dU_pressure,air_J_pressure,air_abs_J_pressure,air_J_pressure_geometry,air_max_pressure_error,clean_J_pressure,clean_J_wall,clean_momentum_start,clean_momentum_end,clean_budget_residual,grain_P_start,joint_budget_residual");
      std::fputc('\n',stats);
      if(unsteady)std::fprintf(profiles,"step,time,z,U,tau_p_interval,tau_air_model,%s,ustar_applied,wind_time,z_lo,z_hi,tau_lower,tau_upper\n",sheltered?"h_air":"h0");
      else std::fprintf(profiles,"step,time,z,U,%s,tau_air_model,%s,ustar_applied,wind_time\n",
                    coupled?"tau_p_coupled":"tau_p_filtered",sheltered?"h_air":"h0");
    }
  }
}
void FixKamathWind::setup(int vflag){
  const bool first_setup=!restored && !air_ready && !initial_half;
  if(!restored && nsample==0 && (dynamic_bed||coupled||unsteady) && !air_ready){
    if(!slices)for(int i=0;i<atom->nlocal;++i){
      int j=std::max(0,std::min(nb-1,int(atom->x[i][2]/dz)));
      double r=atom->radius[i],*v=atom->v[i];
      local[nb+j]+=4*KamathWind::pi*r*r*r/3;
      local[2*nb+j]+=std::sqrt(v[0]*v[0]+v[1]*v[1]+v[2]*v[2]);local[3*nb+j]++;
    }
    nsample=1;update_wind();updates=clipupdates=0;minratio=1;
    evaluations=max_evals=backtracks=0;worst=0;
  }
  if(sheltered)prepare_projections();
  if(first_setup && sheltered)record_boundary();
  in_setup=true;post_force(vflag);in_setup=false;prevdrag=drag;prevbed=bed;
  if(!nobs){
    pstart=0;for(int i=0;i<atom->nlocal;++i)if(atom->mask[i]&groupbit)pstart+=atom->rmass[i]*atom->v[i][0];
  }
}
// Full list includes periodic and cross-rank images in shifted coordinates.
// Only owned targets are updated. Recompute after migration at every force step.
KamathWind::Exposure FixKamathWind::projection(int i){
  const double *x=atom->x[i];
  const double z=x[2],r=atom->radius[i];
  const auto clear=KamathWind::exposure(z,r,air_floor);
  array_atom[i][0]=clear.fraction;
  shadow.disks.clear();
  if(!reach || clear.fraction<=0)return clear;
  const int *list=neighbours->firstneigh[i];
  for(int k=0;k<neighbours->numneigh[i];k++){
    const int j=list[k]&NEIGHMASK;
    const double *y=atom->x[j];
    shadow.add(x[0]-y[0],y[1]-x[1],y[2]-z,r,atom->radius[j],reach,air_floor-z);
  }
  return shadow.visible(z,r,air_floor,strips,clear);
}
void FixKamathWind::record_boundary(){
  if(frames && update->ntimestep%frame_stride==0){
    std::fprintf(frames,"%lld,%.17g,%.17g,%.17g,%.17g\n",
      (long long)update->ntimestep,force_floor,air_floor,metrics.half,initial_half);
    std::fflush(frames);
  }
}
double FixKamathWind::selected_floor() const {
  const double base=zcut+dm*(air_offset-.5);
  return base+(metrics.half-initial_half);
}
void FixKamathWind::move_boundary(){
  const bool starting=initial_half==0;
  if(starting)initial_half=reference_override>0?reference_override:metrics.half;
  const double h=selected_floor();
  const double jump=starting?0.:std::abs(h-air_floor)/dm;
  if(!(initial_half>0 && h>=0 && h<(lid-(refined?.002/refined:dz)) && jump<=1.))
    error->all(FLERR,"Invalid air boundary or jump at step {}: {} m, {} d",update->ntimestep,h,jump);
  if(starting)window_floor=h;
  else if(!metrics.reliable)++weak_updates;
  max_floor_jump=std::max(max_floor_jump,jump);
  travel+=jump;
  air_floor=h;
}
void FixKamathWind::prepare_projections(){
  force_floor=air_floor;
  if(!array_atom || allocated<atom->nmax){
    allocated=std::max(1,atom->nmax);
    memory->destroy(array_atom);
    if(refined)maps.resize(allocated);
    memory->create(array_atom,allocated,3,"wind:projection");
  }
  if(reach>0 && !neighbours)error->all(FLERR,"Missing shelter neighbour list");
  for(int i=0;i<atom->nlocal;i++){
    auto *out=array_atom[i];
    if(!(atom->mask[i]&groupbit)){out[0]=out[1]=out[2]=0.;continue;}
    const auto cap=projection(i);
    if(refined && cap.fraction>0 && !maps[i].prepare(atom->x[i][2],atom->radius[i],strips,shadow,*air))
      error->one(FLERR,"Invalid drag footprint");
    out[1]=cap.fraction;out[2]=cap.fraction>0?cap.z:0.;
  }
}
KamathWind::Exposure FixKamathWind::cap_at(int i) const {
  if(sheltered)return {array_atom[i][1],array_atom[i][2]};
  const double z=atom->x[i][2];
  return exposed?KamathWind::exposure(z,atom->radius[i],h0):KamathWind::Exposure{1.,z};
}
void FixKamathWind::solve_feedback(){
  coupling.begin(*wind);
  for(int i=0;i<atom->nlocal;i++)if(atom->mask[i]&groupbit){
    const double r=atom->radius[i];
    const auto cap=cap_at(i);
    coupling.add(*wind,cap,2*r,atom->v[i],mu,area);
  }
  auto sum=[this](double *a,double *b,int n){MPI_Allreduce(a,b,n,MPI_DOUBLE,MPI_SUM,world);};
  const auto info=coupling.solve(*wind,tau,tolerance,limit,sum);
  if(!info.converged)
    error->all(FLERR,"Wind feedback failed at step {} after {} evaluations, normalized residual {}",
               update->ntimestep,info.evaluations,info.residual);
  worst=std::max(worst,info.residual);
  evaluations+=info.evaluations;backtracks+=info.backtracks;
  max_evals=std::max(max_evals,info.evaluations);
}
void FixKamathWind::update_bed(){
  // Sample positions at the wind-update endpoint, not once per DEM kick.
  // All ranks measure owned spheres, including the fixed roughness layer.
  auto &b=*slices;
  std::fill(b.local.begin(),b.local.end(),0.);
  for(int i=0;i<atom->nlocal;i++)b.deposit(atom->x[i][2],atom->radius[i]);
  MPI_Allreduce(b.local.data(),b.total.data(),b.n,MPI_DOUBLE,MPI_SUM,world);
  const auto reading=b.read(area,hbase,dm);
  if(!reading.valid)
    error->all(FLERR,"Sliced bed lost base or threshold bracket at step {}, peak phi {}",update->ntimestep,reading.peak);
  const double jump=bed_read.valid?std::abs(reading.h-h0)/dm:0.;
  if(jump>1.)error->all(FLERR,"Sliced bed moved {} diameters in one update at step {}",jump,update->ntimestep);
  max_bed_jump=std::max(max_bed_jump,jump);
  h0=reading.h;bed_read=reading;
  if(sheltered && !metrics.measure(b,area,hbase,zcut-.5*dm,dm))
    error->all(FLERR,"Bed diagnostic bracket unavailable at step {}",update->ntimestep);
  if(sheltered)move_boundary();
}
void FixKamathWind::update_wind(){
  MPI_Allreduce(local.data(),global.data(),4*nb,MPI_DOUBLE,MPI_SUM,world);
  if(!coupled&&!unsteady){
    std::vector<double> force(nb);
    for(int j=0;j<nb;++j)force[j]=global[j]/nsample;
    auto target=KamathWind::stress_above(force,area);
    for(int j=0;j<nb;++j)tau[j]=(1-alpha)*tau[j]+alpha*target[j];
  }
  wind_time=simulation_time();us=prescribed_us(wind_time);wind->ustar=us;
  if(slices)update_bed();
  else if(dynamic_bed){
    double bedheight=hbase;
    // Connected dense bed; isolated grains at an apex cannot define the bed.
    int first=std::max(0,int(hbase/dz)-1);
    for(int j=first;j<nb;++j){
      double phi=global[nb+j]/(nsample*area*dz);
      double count=global[3*nb+j];
      double speed=count>0?global[2*nb+j]/count:1e30;
      if(phi<0.1)break;
      if(speed<0.1*us){
        double height=(j+1)*dz;
        if(interpolate && j+1<nb)
          height=KamathWind::threshold_height(j,dz,phi,global[nb+j+1]/(nsample*area*dz));
        bedheight=std::max(bedheight,height);
      }
    }
    h0=bedheight;
  }
  wind->h0=bottom();
  if(unsteady){
    if(!air_ready){
      if(!air->initialize(bottom(),rho*us*us))error->all(FLERR,"Cannot initialize air column");
      air_start=air->momentum();air_ready=true;
    }else advance_air();
    std::fill(local.begin(),local.end(),0.);nsample=0;return;
  }
  if(coupled){if(sheltered)prepare_projections();solve_feedback();}
  else wind->rebuild(tau);
  bool clipped=false;
  for(int j=0;j<nb;++j)if((j+1)*dz>bottom()){
    double ratio=1-tau[j]/(rho*us*us);minratio=std::min(minratio,ratio);clipped|=ratio<0;
  }
  clipupdates+=clipped;updates++;
  std::fill(local.begin(),local.end(),0);nsample=0;
}
void FixKamathWind::check_profile_tail() const {
  std::ifstream old(prefix+"_profiles.csv");
  const long long boundary=(long long)update->ntimestep-nobs;
  if(!old.good()){
    if(restored && boundary>=outstep)error->one(FLERR,"Missing unsteady air profiles");
    return;
  }
  if(!restored)error->one(FLERR,"Air profiles already exist. Use a fresh prefix");
  std::string line;
  if(!std::getline(old,line)||line.find("tau_lower,tau_upper")==std::string::npos ||
     sheltered!=(line.find(",h_air,")!=std::string::npos))
    error->one(FLERR,"Unsteady profile header differs");
  long long next=outstep;int row=0;
  while(std::getline(old,line)){
    long long found;
    if(next>boundary||std::sscanf(line.c_str(),"%lld,",&found)!=1||found!=next||
       std::count(line.begin(),line.end(),',')!=12)
      error->one(FLERR,"Invalid air profile history. Trim to checkpoint");
    if(++row==nb){row=0;next=next==outstep?100LL*outstep:next+100LL*outstep;}
  }
  if(row||next<=boundary)error->one(FLERR,"Incomplete air profiles at restart");
}
void FixKamathWind::advance_air(){
  const double dt=nsample*update->dt;
  const double stress=upper&&!pressure?KamathWind::mean_top(wind_time,dt,gust_start,gust_period,base_us,gust_amp,rho):rho*us*us;
  const double kick=pressure?KamathWind::pressure_kick(wind_time,dt,gust_start,gust_period,gust_amp):0.;
  const double old_floor=air->bed;
  if(upper){
    if(bottom()>=zref || bottom()+100*dm>lid-(refined?.001/refined:.5*dz))
      error->all(FLERR,"Moving bed invalidated reference or 100d probe");
    if(clean && gust_amp>0 && wind_time>gust_start){
      const auto c=clean->advance(dt,clean_floor,stress,zero.data(),tolerance,limit,kick);
      clean_J+=c.pressure;clean_wall+=c.wall;
      if(!c.converged||std::abs(c.residual)>1.e-12+1.01*tolerance*c.top)
        error->one(FLERR,"Clean-air control failed at {}",update->ntimestep);
    }else if(clean)clean_wall+=stress*dt;
  }
  for(int j=0;j<nb;j++)global[j]/=nsample*area;
  const auto r=air->advance(dt,bottom(),stress,global.data(),tolerance,limit,kick);
  if(pressure){
    drive_J+=r.pressure;drive_abs+=std::abs(r.pressure);
    drive_err=std::max(drive_err,r.pressure_error);
    drive_du+=kick;
    // Discrete integration by parts: sum H_new*dU = [H*U] + sum U_old*dh.
    drive_geom+=rho*KamathWind::pressure_U(wind_time-dt,gust_start,gust_period,gust_amp)*(air->bed-old_floor);
  }
  if(!r.converged)
    error->all(FLERR,"Air momentum solve failed at step {}, evaluations {}, residual {}",
               update->ntimestep,r.evaluations,r.norm);
  if(sheltered){
    // Separate scalar kick integral, reduced with the spatial bins.
    const double impulse=global[nb]*update->dt/area;
    const double err=std::abs(impulse-r.grains);
    if(!(r.remap_error<=1.e-12 && err<=1.e-12+1.e-9*std::abs(impulse) &&
         std::abs(r.residual)<=1.e-12+1.01*tolerance*r.top))
      error->all(FLERR,"Air step {} failed: remap {}, exchange {}, residual {}",
        update->ntimestep,r.remap_error,err,r.residual);
    swept+=r.remap_check;remap_abs+=std::abs(r.remap);folded+=r.folded;
    max_remap_error=std::max(max_remap_error,r.remap_error);
    max_exchange_error=std::max(max_exchange_error,err);
  }
  // Reconstruct the mean cumulative particle stress for profile diagnostics only.
  double sum=0;
  for(int j=nb-1;j>=air->first;j--){
    tau[j]=sum+.5*air->src[j];sum+=air->src[j];
  }
  std::fill(tau.begin(),tau.begin()+air->first,0.);
  top_imp+=r.top;wall_imp+=r.wall;grain_imp+=r.grains;remap_imp+=r.remap;
  air_step_error=std::max(air_step_error,std::abs(r.residual));
  minratio=std::min(minratio,r.min_tau/stress);reversed+=(r.min_tau<0);
  ++updates;worst=std::max(worst,r.norm);evaluations+=r.evaluations;backtracks+=r.backtracks;
  max_evals=std::max(max_evals,r.evaluations);
}
void FixKamathWind::output_air(double particles,double duration){
  const double end=air->momentum(),res=end-air_start-top_imp-drive_J+wall_imp+grain_imp-remap_imp;
  if(updates!=outstep/interval || std::abs(grain_imp-particles)>1e-12+1e-9*std::abs(particles) ||
     std::abs(res)>1e-12+1.01*tolerance*top_imp || !(duration>0))
    error->one(FLERR,"Air momentum or particle exchange budget failed at step {}",update->ntimestep);
  std::fprintf(stats,",%d,%d,%d,%.16g,%d,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.16g,%.16g,%.16g,%.16g,%.16g",
    evaluations,max_evals,backtracks,worst,reversed,air_start,end,top_imp,wall_imp,grain_imp,remap_imp,
    res,grain_imp-particles,air_step_error,upper?rho*us*us:air->face[nb],air->face[air->first],
    air->at(bottom()+dm),air->at(bottom()+5*dm),air->at(bottom()+10*dm));
}
void FixKamathWind::post_force(int){
  if(sheltered&&!in_setup && (unsteady||nsample<interval))prepare_projections();
  // Legacy uses preceding drag. Coupled solves on this step before forces are applied.
  if(!in_setup&&!unsteady&&nsample>=interval)update_wind();
  if(unsteady)std::fill(current_bin.begin(),current_bin.end(),0.);
  drag=bed=0;
  for(int i=0;i<atom->nlocal;++i){
    if(atom->type[i]==1)bed+=atom->f[i][0]; // must run before freeze
    if(!in_setup&&!slices){
      int j=std::max(0,std::min(nb-1,int(atom->x[i][2]/dz)));
      double r=atom->radius[i];local[nb+j]+=4*KamathWind::pi*r*r*r/3;
      double *v=atom->v[i];local[2*nb+j]+=std::sqrt(v[0]*v[0]+v[1]*v[1]+v[2]*v[2]);local[3*nb+j]+=1;
    }
    double fd[3];
    const double sample=grain_drag(i,fd);
    if(sample<=bottom())continue;
    for(int k=0;k<3;++k)atom->f[i][k]+=fd[k];
    drag+=fd[0];
    if(unsteady){
      if(refined)maps[i].deposit(current_bin,fd[0]);
      else current_bin[air->index(sample)]+=fd[0];
    }
    else if(!in_setup&&!coupled)local[std::max(0,std::min(nb-1,int(sample/dz)))]+=fd[0];
  }
  if(unsteady){
    if(!in_setup)for(int j=0;j<nb;j++)local[j]+=.5*(previous_bin[j]+current_bin[j]);
    if(!in_setup && sheltered)local[nb]+=.5*(prevdrag+drag);
    previous_bin.swap(current_bin);
  }
  if(!in_setup){
    nsample++;
    impdrag+=0.5*update->dt*(prevdrag+drag);impbed+=0.5*update->dt*(prevbed+bed);
  }
  prevdrag=drag;prevbed=bed;
}
void FixKamathWind::end_of_step(){
  // V6: compare endpoint coordinates to the same h0 printed in the row.
  // Both Verlet kicks have already finished. V5 keeps its sampling convention.
  if(slices && unsteady && nsample==interval)update_wind();
  // At an unsteady update, current projections belong to the just-finished kick.
  if(sheltered)record_boundary();
  const double projection_floor=sheltered?force_floor:bottom();
  double ne=0,np=0,active=0,blocked=0,clear_area=0,eff_area=0;
  double p=0,qa=0,ma=0,qf=0,mf=0,na=0,ntop=0;
  for(int i=0;i<atom->nlocal;++i)if(atom->mask[i]&groupbit){
    double px=atom->rmass[i]*atom->v[i][0];p+=px;
    const double z=atom->x[i][2],r=atom->radius[i];
    if(z+r>projection_floor){ne++;if(z-r<projection_floor)np++;}
    if(sheltered && nobs+1==outstep){
      const auto *v=array_atom[i];
      active+=v[1]>0.;blocked+=v[1]<v[0];
      clear_area+=KamathWind::pi*r*r*v[0];eff_area+=KamathWind::pi*r*r*v[1];
    }
    if(atom->x[i][2]>h0){qa+=px;ma+=atom->rmass[i];na++;}
    if(atom->x[i][2]>zcut){qf+=px;mf+=atom->rmass[i];}
    const double top=surface_lid?std::min(lid,z+r):z;
    if(top>domain->boxhi[2]-5*dm)ntop++;
    if(upper){
      highest=std::max(highest,z);
      if(surface_lid)highest_surface=std::max(highest_surface,top);
      if(z>zcut && px>0){
        positive[air->index(z)]+=px;
        if(top>domain->boxhi[2]-5*dm)top_px+=px;
      }
    }
  }
  nobs++;qsum+=p;qabove+=qa;msum+=ma;qfixed+=qf;mfixed+=mf;top_samples+=ntop;
  // Complete both particle kicks before advancing the finite-volume air state.
  if(!slices && unsteady && nsample==interval)update_wind();
  if(nobs<outstep)return;
  double a[18]={qsum/nobs,qabove/nobs,msum/nobs,qfixed/nobs,mfixed/nobs,p,impdrag,impbed,p-pstart-impdrag+impbed,na,top_samples,ne,np,active,blocked,clear_area,eff_area,pstart},b[18];
  MPI_Allreduce(a,b,18,MPI_DOUBLE,MPI_SUM,world);
  double duration=nobs*update->dt;
  if(upper){
    positive[nb]=reflections;positive[nb+1]=top_px;
    MPI_Allreduce(positive.data(),global.data(),nb+2,MPI_DOUBLE,MPI_SUM,world);
    double max_z;
    MPI_Allreduce(&highest,&max_z,1,MPI_DOUBLE,MPI_MAX,world);
    highest=max_z;
    if(surface_lid)MPI_Allreduce(MPI_IN_PLACE,&highest_surface,1,MPI_DOUBLE,MPI_MAX,world);
  }
  if(comm->me==0){
    const double t=simulation_time();
    double phase=t<gust_start?-1:std::fmod(t-gust_start,gust_period)/gust_period;
    if(unsteady && phase>=1.-5.e-13)phase=0.;
    std::fprintf(stats,"%lld,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%d,%d,%.0f,%.0f,%.12g,%.12g,%.12g,%.12g",
      (long long)update->ntimestep,t,duration,b[0]/area,b[1]/area,b[2]/area,b[3]/area,b[4]/area,b[5]/area,b[6]/(area*duration),b[7]/(area*duration),b[8]/area,h0,minratio,clipupdates,updates,b[9],b[10],us,prescribed_us(t),wind_time,phase);
    if(!legacy_csv)std::fprintf(stats,",%.0f,%.0f",b[11],b[12]);
    if(slices)std::fprintf(stats,",%.17g,%.17g,%.17g,%d,%.17g",bed_read.peak,bed_read.lo,bed_read.hi,bed_read.gaps,max_bed_jump);
    if(sheltered)std::fprintf(stats,",%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%d,%.0f,%.0f,%.17g,%.17g,%.17g",
      air_floor,zcut-.5*dm,metrics.bulk,metrics.half,metrics.gradient,metrics.p05,metrics.p10,metrics.p15,int(metrics.reliable),
      b[13],b[14],b[15],b[16],b[15]>0?1.-b[16]/b[15]:0.);
    if(sheltered){
      std::fprintf(stats,",%.17g,%.17g,%.17g,%.17g,%.17g,%d",initial_half,window_floor,force_floor,max_floor_jump,travel,weak_updates);
      if(unsteady)std::fprintf(stats,",%.17g,%.17g,%.17g,%.17g,%.17g",swept,remap_abs,folded,max_remap_error,max_exchange_error);
    }
    if(coupled)std::fprintf(stats,",%d,%d,%d,%.16g",evaluations,max_evals,backtracks,worst);
    if(unsteady)output_air(b[6]/area,duration);
    if(upper)output_upper();
    if(v64){
      const double B=pressure?gust_amp:0.;
      const double U=KamathWind::pressure_U(t,gust_start,gust_period,B);
      const double U0=KamathWind::pressure_U(t-duration,gust_start,gust_period,B);
      const double acc=KamathWind::pressure_a(t,gust_start,gust_period,B);
      const double expected=rho*((lid-bottom())*U-(lid-window_floor)*U0)+drive_geom;
      const double clean_end=clean->momentum();
      const double clean_res=clean_end-clean_start-top_imp-clean_J+clean_wall;
      const double joint=air->momentum()-air_start+(b[5]-b[17]+b[7])/area
                         -top_imp-drive_J+wall_imp-remap_imp;
      const double eps=1.e-12+1.e-10*drive_abs;
      if(!(std::abs(expected-drive_J)<=eps && std::abs(drive_du-U+U0)<=1.e-11 &&
           std::abs(clean_J-rho*(lid-clean_floor)*(U-U0))<=eps &&
           std::abs(clean_res)<=1.e-12+1.01*tolerance*top_imp &&
           std::abs(joint)<=1.e-11+1.01*tolerance*top_imp+1.e-9*std::abs(grain_imp)))
        error->one(FLERR,"V6.4 momentum mismatch at {}: pressure={} dU={} clean_pressure={} "
                   "clean_balance={} joint={} particle_balance={} P0={} P1={} Jdrag={} Jbed={}",
                   update->ntimestep,expected-drive_J,drive_du-U+U0,
                   clean_J-rho*(lid-clean_floor)*(U-U0),clean_res,joint,b[8]/area,
                   b[17]/area,b[5]/area,b[6]/area,b[7]/area);
      for(double value:{pressure?1.:0.,U,acc,-rho*acc,drive_du,drive_J,drive_abs,drive_geom,drive_err,
                         clean_J,clean_wall,clean_start,clean_end,clean_res,b[17]/area,joint})
        std::fprintf(stats,",%.17g",value);
      clean_start=clean_end;
    }
    std::fputc('\n',stats);
    // Profiles less frequent than scalar output (once every 100 windows, plus the first window).
    if(update->ntimestep%(100*outstep)==0 || update->ntimestep==outstep)for(int j=0;j<nb;++j){
      if(unsteady){
        const bool active=j>=air->first;
        const double lo=j==air->first?bottom():air->edge[j],hi=air->edge[j+1];
        const double left=active?air->face[j]:0.,right_face=active?air->face[j+1]:0.;
        std::fprintf(profiles,"%lld,%.12g,%.16g,%.16g,%.16g,%.16g,%.16g,%.12g,%.12g,%.16g,%.16g,%.16g,%.16g\n",
           (long long)update->ntimestep,simulation_time(),.5*(lo+hi),air->u[j],tau[j],
           .5*(left+right_face),bottom(),us,wind_time,lo,hi,left,right_face);
        continue;
      }
      double z=(j+0.5)*dz;
      std::fprintf(profiles,"%lld,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g\n",(long long)update->ntimestep,simulation_time(),z,wind->at(z),tau[j],rho*us*us-tau[j],bottom(),us,wind_time);
    }
    std::fflush(stats);std::fflush(profiles);
  }
  evaluations=max_evals=backtracks=0;worst=0;
  if(unsteady){
    air_start=air->momentum();top_imp=wall_imp=grain_imp=remap_imp=air_step_error=0.;reversed=0;
  }
  drive_J=drive_abs=drive_geom=drive_err=drive_du=clean_J=clean_wall=0.;
  if(upper){std::fill(positive.begin(),positive.end(),0.);highest=highest_surface=reflections=top_px=0.;}
  window_floor=air_floor;max_floor_jump=travel=remap_abs=swept=folded=0.;
  max_remap_error=max_exchange_error=0.;weak_updates=0;
  max_bed_jump=0.;
  pstart=p;nobs=0;qsum=qabove=msum=qfixed=mfixed=top_samples=impdrag=impbed=0;minratio=1;clipupdates=updates=0;
}
void FixKamathWind::output_upper(){
  double sum=std::accumulate(global.begin(),global.begin()+nb,0.),q99=0.,acc=0.;
  if(sum>0)for(int j=0;j<nb;j++){
    acc+=global[j];
    if(acc>=.99*sum){q99=air->edge[j+1];break;}
  }
  auto print=[this](double v){std::fprintf(stats,",%.17g",v);};
  if(surface_lid)print(highest_surface);
  print(highest);print(domain->boxhi[2]-(surface_lid?highest_surface:highest));print(global[nb]);
  print(sum>0?global[nb+1]/sum:0.);print(q99);print(sum/(area*nobs));
  print(air->face[nb]);print(air->at(zref));print(KamathWind::face_at(*air,zref));
  for(int k:{20,50,100})print(air->at(bottom()+k*dm));
  print(air->u.back());
  for(int k:{1,5,10,20,50,100})print(KamathWind::face_at(*air,bottom()+k*dm));
  print(clean->at(zref));print(KamathWind::face_at(*clean,zref));
  print(clean->at(clean_floor+5*dm));print(clean->face[clean->first]);
}
void FixKamathWind::applied_drag(int i,double *fd) const {
  grain_drag(i,fd);
}
double FixKamathWind::grain_drag(int i,double *fd) const {
  fd[0]=fd[1]=fd[2]=0;
  if(!(atom->mask[i]&groupbit))return bottom();
  const double r=atom->radius[i];
  const auto cap=cap_at(i);
  if(cap.fraction<=0 || cap.z<=bottom())return bottom();
  if(upper && cap.z>lid)
    error->one(FLERR,"Drag sample above air top. Increase --air-top-m");
  const double U=refined?maps[i].U:upper?KamathWind::speed_at(*air,cap.z):air_speed(cap.z);
  const double slip[3]={U-atom->v[i][0],-atom->v[i][1],-atom->v[i][2]};
  const double speed=std::sqrt(slip[0]*slip[0]+slip[1]*slip[1]+slip[2]*slip[2]);
  const double c=cap.fraction*KamathWind::drag_prefactor(2*r,speed,rho,mu);
  for(int k=0;k<3;++k)fd[k]=c*slip[k];
  return cap.z;
}
void FixKamathWind::write_restart(FILE *fp){
  // Flush pending local feedback accumulation into a globally portable state.
  MPI_Allreduce(local.data(),global.data(),4*nb,MPI_DOUBLE,MPI_SUM,world);
  std::vector<double> s={surface_lid?(pressure?16.:15.):refined?(pressure?12.:11.):v64?(pressure?10.:9.):upper?8.0:unsteady?7.0:coupled?6.0:5.0,double(nb),h0,double(nsample),base_us,rho,mu,dz,alpha,double(interval),z0,zcut,
    gust_amp,gust_period,gust_start,us,wind_time,(sheltered?2.:double(exposed)),slices?2.:double(interpolate),double(dynamic_bed),hbase};
  if(slices)s.insert(s.end(),{slices->dz,slices->threshold,dm,bed_read.peak,bed_read.lo,bed_read.hi,
                               double(bed_read.gaps),max_bed_jump});
  if(sheltered)s.insert(s.end(),{62.,air_offset,reach,double(strips),diam_limit,
    metrics.bulk,metrics.half,metrics.gradient,metrics.p05,metrics.p10,metrics.p15,double(metrics.reliable)});
  if(sheltered)s.insert(s.end(),{boundary_tag,reference_override,double(frame_stride),
    initial_half,air_floor,window_floor,max_floor_jump,travel,double(weak_updates),
    remap_abs,swept,folded,max_remap_error,max_exchange_error});
  s.insert(s.end(),tau.begin(),tau.end());s.insert(s.end(),global.begin(),global.end());
  double partial[]={pstart,qsum,qabove,msum,qfixed,mfixed,top_samples,impdrag,impbed},total[9];
  MPI_Allreduce(partial,total,9,MPI_DOUBLE,MPI_SUM,world);
  s.insert(s.end(),{double(outstep),double(nobs),minratio,double(clipupdates),double(updates)});
  s.insert(s.end(),total,total+9);
  if(coupled||unsteady)s.insert(s.end(),{tolerance,double(limit),double(evaluations),double(max_evals),double(backtracks),worst});
  if(unsteady){
    s.insert(s.end(),{air_start,top_imp,wall_imp,grain_imp,remap_imp,air_step_error,double(reversed),air_dt,dm});
    s.insert(s.end(),air->u.begin(),air->u.end());
    s.insert(s.end(),air->face.begin(),air->face.end());
  }
  if(upper){
    positive[nb]=reflections;positive[nb+1]=top_px;
    MPI_Allreduce(positive.data(),global.data(),nb+2,MPI_DOUBLE,MPI_SUM,world);
    double max_z;
    MPI_Allreduce(&highest,&max_z,1,MPI_DOUBLE,MPI_MAX,world);
    double max_surface=0.;
    if(surface_lid)MPI_Allreduce(&highest_surface,&max_surface,1,MPI_DOUBLE,MPI_MAX,world);
    if(comm->me==0){
      s.insert(s.end(),{lid,zref,domain->zprd,max_z});
      s.insert(s.end(),global.begin(),global.begin()+nb+2);
      s.insert(s.end(),clean->u.begin(),clean->u.end());
      s.insert(s.end(),clean->face.begin(),clean->face.end());
      if(v64)s.insert(s.end(),{drive_J,drive_abs,drive_geom,drive_err,drive_du,clean_J,clean_start,clean_wall});
      if(surface_lid)s.push_back(max_surface);
    }
  }
  if(comm->me==0){int bytes=int(s.size()*sizeof(double));std::fwrite(&bytes,sizeof(int),1,fp);std::fwrite(s.data(),sizeof(double),s.size(),fp);}
}
void FixKamathWind::restart(char *buf){
  double *s=(double*)buf;
  if(s[0]==13 || s[0]==14 || surface_lid!=(s[0]==15||s[0]==16))
    error->all(FLERR,"Upper rejection rule differs from checkpoint");
  if(bool(refined)!=(s[0]==11||s[0]==12||s[0]==15||s[0]==16) || (refined && s[1]!=nb))
    error->all(FLERR,"V6.5 checkpoint mesh or feedback differs. Start from a settled bed");
  if(v64!=(s[0]>=9 && s[0]<=16)||pressure!=(s[0]==10||s[0]==12||s[0]==16))
    error->all(FLERR,"V6.4 wind driver differs from checkpoint");
  if(upper!=(s[0]>=8)||unsteady!=(s[0]>=7)||coupled!=(s[0]==6))error->all(FLERR,"Cannot change wind solver on restart");
  if((s[0]!=2&&s[0]!=3&&s[0]!=4&&s[0]!=5&&s[0]!=6&&s[0]!=7&&s[0]!=8&&s[0]!=9&&s[0]!=10&&s[0]!=11&&s[0]!=12&&s[0]!=15&&s[0]!=16)||int(s[1])!=nb||s[4]!=base_us||s[5]!=rho||s[6]!=mu||s[7]!=dz||s[8]!=alpha||int(s[9])!=interval||s[10]!=z0||s[11]!=zcut)
    error->all(FLERR,"kamath/wind restart parameters differ");
  int offset=12;
  if(s[0]>=3){
    if(s[12]!=gust_amp||s[13]!=gust_period||s[14]!=gust_start)
      error->all(FLERR,"Periodic driver differs from checkpoint; preserve amplitude, period, absolute start");
    us=s[15];wind_time=s[16];offset=17;
  }else{
    if(gust_amp!=0)error->all(FLERR,"Legacy wind restart cannot resume new periodic driver; start from settled bed");
    us=base_us;wind_time=simulation_time();
  }
  if(s[0]>=5){
    if(s[17]!=(sheltered?2.:double(exposed))||s[18]!=(slices?2.:double(interpolate))||s[19]!=double(dynamic_bed)||s[20]!=hbase)
      error->all(FLERR,"Near-bed options differ from checkpoint; start from settled bed");
    offset=21;
    if(slices){
      if(s[21]!=slices->dz||s[22]!=slices->threshold||s[23]!=dm)
        error->all(FLERR,"Sliced bed resolution or threshold differs from checkpoint");
      bed_read.h=s[2];bed_read.peak=s[24];bed_read.lo=s[25];bed_read.hi=s[26];
      bed_read.gaps=int(s[27]);bed_read.valid=true;max_bed_jump=s[28];
      offset=29;
      if(sheltered){
        if(s[29]!=62.||s[30]!=air_offset||s[31]!=reach||s[32]!=strips||s[33]!=diam_limit)
          error->all(FLERR,"V6.1 shelter parameters differ from checkpoint");
        metrics={s[34],s[35],s[36],s[37],s[38],s[39],bool(s[40])};
        if(s[41]!=boundary_tag||s[42]!=reference_override||s[43]!=frame_stride)
          error->all(FLERR,"V6.2 air boundary or frame settings differ from checkpoint");
        initial_half=s[44];air_floor=s[45];window_floor=s[46];max_floor_jump=s[47];
        travel=s[48];weak_updates=int(s[49]);remap_abs=s[50];swept=s[51];folded=s[52];
        max_remap_error=s[53];max_exchange_error=s[54];offset=55;
        if(!(initial_half>0 && selected_floor()==air_floor && air_floor>=0 && air_floor<(lid-(refined?.002/refined:dz))))
          error->all(FLERR,"Inconsistent V6.2 air boundary checkpoint");
      }
    }
  }else if(exposed||interpolate||slices)error->all(FLERR,"Legacy wind restart requires center/grid");
  h0=s[2];nsample=int(s[3]);std::copy(s+offset,s+offset+nb,tau.begin());
  // Divide previously global accumulator equally among ranks, including changed MPI sizes.
  for(int j=0;j<4*nb;++j)local[j]=s[offset+nb+j]/comm->nprocs;
  if(s[0]>=4){
    const double *p=s+offset+5*nb;
    if(p[0]!=outstep)error->all(FLERR,"Transport averaging interval differs from checkpoint");
    if(coupled||unsteady){
      if(p[14]!=tolerance||p[15]!=limit)error->all(FLERR,"Wind solver settings differ from checkpoint");
      evaluations=int(p[16]);max_evals=int(p[17]);backtracks=int(p[18]);worst=p[19];
    }
    if(unsteady){
      air_start=p[20];top_imp=p[21];wall_imp=p[22];grain_imp=p[23];remap_imp=p[24];air_step_error=p[25];
      reversed=int(p[26]);air_dt=p[27];
      if(dm!=p[28]||nsample<0||nsample>=interval||int(p[1])%interval!=nsample||
         !air->initialize(bottom(),rho*us*us))error->all(FLERR,"Invalid unsteady restart state");
      std::copy_n(p+29,nb,air->u.begin());std::copy_n(p+29+nb,nb+1,air->face.begin());air_ready=true;
    }
    if(upper){
      const double *q=p+30+2*nb;
      if(q[0]!=lid||q[1]!=zref||q[2]!=domain->zprd)error->all(FLERR,"V6.3 height differs from checkpoint");
      if(comm->me==0){
        highest=q[3];std::copy_n(q+4,nb,positive.begin());
        reflections=q[4+nb];top_px=q[5+nb];
        if(surface_lid && reflections!=0.)error->one(FLERR,"Invalid top history in checkpoint");
        std::copy_n(q+6+nb,nb,clean->u.begin());
        std::copy_n(q+6+2*nb,nb+1,clean->face.begin());
        if(v64){
          const double *w=q+7+3*nb;
          drive_J=w[0];drive_abs=w[1];drive_geom=w[2];drive_err=w[3];drive_du=w[4];
          clean_J=w[5];clean_start=w[6];clean_wall=w[7];
          if(surface_lid)highest_surface=w[8];
        }
      }
    }
    nobs=int(p[1]);minratio=p[2];clipupdates=int(p[3]);updates=int(p[4]);
    double *values[]={&pstart,&qsum,&qabove,&msum,&qfixed,&mfixed,&top_samples,&impdrag,&impbed};
    for(int k=0;k<9;++k)*values[k]=comm->me==0?p[5+k]:0.;
  }
  restored=true;
}
