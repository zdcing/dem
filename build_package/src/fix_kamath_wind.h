// GPL-2.0-or-later. Independent reconstruction, not the authors' module.
#ifdef FIX_CLASS
FixStyle(kamath/wind,FixKamathWind);
#else
#ifndef LMP_FIX_KAMATH_WIND_H
#define LMP_FIX_KAMATH_WIND_H
#include "fix.h"
#include "wind_coupling.h"
#include "wind_unsteady.h"
#include "footprint.h"
#include <cstdio>
#include <memory>
#include <string>
#include <vector>
namespace LAMMPS_NS {
class FixKamathWind : public Fix {
 public:
  FixKamathWind(class LAMMPS*,int,char**);
  ~FixKamathWind() override;
  int setmask() override;
  void init() override;
  void init_list(int,class NeighList *ptr) override { neighbours=ptr; }
  void setup(int) override;
  void post_force(int) override;
  void post_integrate() override;
  void end_of_step() override;
  void write_restart(FILE*) override;
  void restart(char*) override;
  // Passive diagnostic accessor. Reproduces the drag applied in this post_force.
  void applied_drag(int, double *) const;
 private:
  int nb,interval,outstep,dynamic_bed,nsample=0,nobs=0;
  double us,rho,mu,dm,z0,kappa,alpha,area=0,hbase,h0,dz,zcut;
  double base_us,gust_amp=0,gust_period=1,gust_start=0,wind_time=0;
  double simulation_time() const;
  double prescribed_us(double) const;
  double drag=0,bed=0,prevdrag=0,prevbed=0,impdrag=0,impbed=0,pstart=0;
  double qsum=0,qabove=0,msum=0,qfixed=0,mfixed=0,top_samples=0,minratio=1; int clipupdates=0,updates=0;
  bool in_setup=false,restored=false,exposed=false,interpolate=false,legacy_csv=false;
  bool sheltered=false;
  // Preserve the V6.2 dynamic_offset checkpoint tag.
  static constexpr double boundary_tag=3.;
  double initial_half=0.,reference_override=0.,force_floor=0.,window_floor=0.;
  double max_floor_jump=0.,travel=0.,remap_abs=0.,swept=0.,folded=0.;
  double max_remap_error=0.,max_exchange_error=0.;
  int weak_updates=0,frame_stride=0;
  FILE *frames=nullptr;
  void record_boundary();
  double selected_floor() const;
  void move_boundary();
  double air_floor=0,air_offset=0,reach=0,diam_limit=0;
  int strips=0,allocated=0;
  class NeighList *neighbours=nullptr;
  KamathWind::Shelter shadow;
  int refined=0; // zero for legacy uniform inputs, 1 or 2 for upper65
  std::vector<KamathWind::Footprint> maps;
  KamathWind::BedDiagnostics metrics;
  double bottom() const {return sheltered?air_floor:h0;}
  KamathWind::Exposure projection(int);
  void prepare_projections();
  KamathWind::Exposure cap_at(int i) const;
  double grain_drag(int,double *) const;
  std::string prefix;
  FILE *stats=nullptr,*profiles=nullptr;
  std::vector<double> local,global,tau;
  std::unique_ptr<KamathWind::Profile> wind;
  bool coupled=false,unsteady=false,air_ready=false;
  std::unique_ptr<KamathWind::AirColumn> air;
  std::vector<double> previous_bin,current_bin;
  // v6.3. The clean reference is integrated only on rank zero.
  bool upper=false,v64=false,pressure=false,surface_lid=false;
  double highest_surface=0;
  double drive_J=0.,drive_abs=0.,drive_geom=0.,drive_err=0.,drive_du=0.,clean_J=0.;
  double clean_start=0.,clean_wall=0.;
  double lid=0,zref=0,clean_floor=0,highest=0,reflections=0,top_px=0;
  std::unique_ptr<KamathWind::AirColumn> clean;
  std::vector<double> zero,positive;
  void output_upper();
  void check_lid(bool);
  double air_start=0,top_imp=0,wall_imp=0,grain_imp=0,remap_imp=0,air_step_error=0,air_dt=0;
  int reversed=0;
  double air_speed(double z) const {return unsteady?air->at(z):wind->at(z);}
  std::unique_ptr<KamathWind::BedSlices> slices;
  KamathWind::BedReading bed_read;
  double max_bed_jump=0.;
  void update_bed();
  void advance_air();
  void output_air(double,double);
  void check_profile_tail() const;
  double tolerance=0.,worst=0.;
  int limit=0,evaluations=0,max_evals=0,backtracks=0;
  KamathWind::Coupling coupling;
  void solve_feedback();
  void update_wind();
};
}
#endif
#endif
