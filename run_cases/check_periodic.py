#!/usr/bin/env python3
"""Read-only check of the prescribed and actually sampled periodic driver."""
import argparse,csv,json,math,pathlib
from diagnostics import shelter_checks
from diagnostics import upper_checks,mesh65
profile_steps={}
top_error=hits=near=0
clearance=math.inf
q99=0.
prior=None
previous64=None
net_pressure=abs_pressure=geometry_J=clean_pressure=clean_wall=bed_J=0.
max_pressure_err=max_clean=max_joint=0.
first_grain=first_clean=None
peak_jump=path_d=net_remap=abs_remap=total_top=total_wall=total_grains=total_drag=folded=0.
first_p=None;peak_remap=peak_exchange=weak_steps=0
weak=0;blocked_sum=0.;max_drift=0.;initial_half=None
p=argparse.ArgumentParser(description=__doc__);p.add_argument('case');a=p.parse_args()
solver_max=eval_total=max_evals=backs=half_windows=periodic_updates=periodic_clips=0
min_ratio=1.
last_p=None
bed_min=math.inf;bed_max=jump=max_phi=0.
max_balance=max_exchange=max_step=negative=0.
unsteady_fields=('air_momentum_start','air_momentum_end','air_J_top','air_J_wall','air_J_grains','air_J_remap',
                 'air_budget_residual','air_exchange_residual','air_max_step_error','air_tau_top','air_tau_wall',
                 'air_U_1d','air_U_5d','air_U_10d','air_evaluations','air_max_evals','air_backtracks',
                 'air_max_residual','air_negative_updates')
case=pathlib.Path(a.case)
from diagnostics.validity652 import require_valid
require_valid(case)
c=json.loads((case/'config.json').read_text());g=c['periodic']
def command(t):
    return c['ustar'] if t<=g['start'] else c['ustar']+g['amplitude']*math.sin(2*math.pi*math.fmod(t-g['start'],g['period'])/g['period'])
previous=None;n=0;err=0.;lo=math.inf;hi=-math.inf;clipped=updates=0
with (case/'transport.csv').open() as f:
    for raw in csv.DictReader(f):
        r={k:float(v) for k,v in raw.items()}
        if ('upper' in c)!=('N_top_reflect' in r):raise ValueError('V6.3 upper schema mismatch')
        if 'upper' in c:
            top_error=max(top_error,upper_checks.validate(c,r))
            if 'air_J_pressure' in r:
                if previous64 is not None and (abs(previous64['clean_momentum_end']-r['clean_momentum_start'])>1e-12 or
                        abs(previous64['P_end']-r['grain_P_start'])>1.e-11+1.e-10*abs(r['grain_P_start'])):
                    raise ValueError('Discontinuous clean air or grain momentum')
                if previous64 is None:
                    first_grain=r['grain_P_start'];first_clean=r['clean_momentum_start']
                previous64=r
                net_pressure+=r['air_J_pressure'];abs_pressure+=r['air_abs_J_pressure']
                geometry_J+=r['air_J_pressure_geometry'];clean_pressure+=r['clean_J_pressure']
                clean_wall+=r['clean_J_wall'];bed_J+=r['window_s']*r['bed_stress_mean']
                max_pressure_err=max(max_pressure_err,r['air_max_pressure_error'])
                max_clean=max(max_clean,abs(r['clean_budget_residual']))
                max_joint=max(max_joint,abs(r['joint_budget_residual']))
            hits+=int(r['N_top_reflect']);near+=int(r['N_near_top'])
            clearance=min(clearance,r['top_clearance']);q99=max(q99,r['z_Q99'])
        if not all(math.isfinite(v) for v in r.values()):raise ValueError('Nonfinite output')
        if previous is not None and (r['step']<=previous or r['step']-previous!=c['output_steps']):raise ValueError('Output gap or overlap')
        if c.get('upper',{}).get('version')==65 and (r['step']==c['output_steps'] or r['step']%(100*c['output_steps'])==0):
            profile_steps[int(r['step'])]=(r['h_air'],r['air_momentum_end'])
        previous=r['step'];n+=1
        err=max(err,abs(r['ustar_command']-command(r['time'])),abs(r['ustar_applied']-command(r['wind_time'])))
        if abs(r['time']-r['step']*c['dt'])>1e-8:raise ValueError('Time axis inconsistent')
        if r['wind_time']>r['time']+1e-9 or r['time']-r['wind_time']>(c['wind_every']+1)*c['dt']+1e-9:raise ValueError('Wind update timing inconsistent')
        lo=min(lo,r['ustar_applied']);hi=max(hi,r['ustar_applied'])
        count=r['wind_updates']
        if not 0<=r['clipped_updates']<=count:raise ValueError('Invalid clipping count')
        clipped+=r['clipped_updates'];updates+=count
        if r['time']-r['window_s']>=g['start']-1e-12 and (g['amplitude']>0 or g.get('pressure_amplitude',0)>0):
            periodic_updates+=count
            periodic_clips+=r['clipped_updates']
        min_ratio=min(min_ratio,r['min_air_stress_ratio'])
        half_windows+=int(count>0 and r['clipped_updates']*2==count)
        if (c.get('bed_drag')=='sheltered')!=('h_air' in r):raise ValueError('Inconsistent shelter schema')
        if c.get('bed_drag')=='sheltered':
            shelter_checks.validate(c,r,prior)
            if 'air_boundary' in c:
                peak_jump=max(peak_jump,r['air_max_jump_d'])
                path_d+=r['air_travel_d'];weak_steps+=r['air_weak_updates']
                peak_remap=max(peak_remap,r.get('air_max_remap_error',0))
                peak_exchange=max(peak_exchange,r.get('air_max_exchange_error',0))
                abs_remap+=r.get('air_abs_J_remap',0)
                folded+=r.get('air_abs_J_folded',0)
            prior=r
            weak+=int(not r['bulk_reliable'])
            blocked_sum+=r['blocked_fraction']
            if initial_half is None:initial_half=r['h0_half_bulk']
            max_drift=max(max_drift,abs(r['h0_half_bulk']-initial_half)/c['dm'])
        if c.get('bed_surface')=='sliced':
            threshold=c['bed_model']['phi']
            if not (c['hbase']<=r['h0']<c['Lz'] and 0<=r['bed_phi_upper']<threshold<=r['bed_phi_lower']<=r['bed_phi_peak']
                    and 0<=r['bed_max_jump_d']<=1 and r['bed_bridged_gaps']>=0):
                raise ValueError('Invalid V6 bed surface or volume fraction bracket')
            bed_min=min(bed_min,r['h0']);bed_max=max(bed_max,r['h0'])
            jump=max(jump,r['bed_max_jump_d']);max_phi=max(max_phi,r['bed_phi_peak'])
        if c.get('wind_solver')=='unsteady':
            if any(k not in r for k in unsteady_fields):raise ValueError('Missing unsteady output')
            if (count!=c['output_steps']//c['wind_every'] or r['clipped_updates'] or
                abs(r['window_s']-c['dt']*c['output_steps'])>1e-12 or abs(r['time']-r['wind_time'])>1e-10):
                raise ValueError('Air update schedule or clipping inconsistent')
            if not math.isclose(r['air_tau_top'],c['rho_air']*r['ustar_applied']**2,rel_tol=1e-10):
                raise ValueError('Top shear mismatch')
            peak=r['air_max_evals']
            if not (0<=r['air_max_residual']<=c['wind_tol']*(1+1e-12) and
                    1<=peak<=c['wind_max_evals'] and count<=r['air_evaluations']<=count*peak and
                    0<=r['air_backtracks']<=r['air_evaluations']-count and 0<=r['air_negative_updates']<=count):
                raise ValueError('Invalid unsteady convergence diagnostics')
            if last_p is not None and abs(last_p-r['air_momentum_start'])>1e-12:
                raise ValueError('Discontinuous air momentum')
            if first_p is None:first_p=r['air_momentum_start']
            last_p=r['air_momentum_end']
            total_top+=r['air_J_top'];total_wall+=r['air_J_wall'];total_grains+=r['air_J_grains']
            total_drag+=r['drag_mean']*r['window_s'];net_remap+=r['air_J_remap']
            balance=last_p-r['air_momentum_start']-r['air_J_top']-r.get('air_J_pressure',0.)+r['air_J_wall']+r['air_J_grains']-r['air_J_remap']
            exchange=r['air_J_grains']-r['drag_mean']*r['window_s']
            bound=1e-12+1.01*c['wind_tol']*r['air_J_top']
            if (r['air_J_top']<=0 or abs(balance)>bound or abs(balance-r['air_budget_residual'])>1e-12 or
                not 0<=r['air_max_step_error']<=bound):
                raise ValueError('Air momentum budget failed')
            if max(abs(exchange),abs(exchange-r['air_exchange_residual']),abs(r['air_exchange_residual']))>1e-12+1e-9*abs(r['air_J_grains']):
                raise ValueError('Air/particle impulse mismatch')
            negative+=r['air_negative_updates']
            max_balance=max(max_balance,abs(balance))
            max_exchange=max(max_exchange,abs(exchange))
            max_step=max(max_step,r['air_max_step_error'])
            solver_max=max(solver_max,r['air_max_residual'])
            max_evals=max(max_evals,peak)
            eval_total+=r['air_evaluations']
            backs+=r['air_backtracks']
        if c.get('wind_solver')=='coupled':
            peak=r['coupling_max_evals']
            if not 0<=r['coupling_max_residual']<=c['wind_tol']*(1+1e-12):
                raise ValueError('Coupling tolerance exceeded')
            if not (0<=peak<=c['wind_max_evals'] and count<=r['coupling_evaluations']<=count*peak):
                raise ValueError('Inconsistent evaluation count')
            solver_max=max(solver_max,r['coupling_max_residual'])
            max_evals=max(max_evals,peak)
            eval_total+=r['coupling_evaluations']
            backs+=r['coupling_backtracks']
if not n or err>1e-9:raise ValueError(f'Empty output or forcing mismatch: {err}')
cumulative=None
if first_p is not None:
    balance=last_p-first_p-total_top-net_pressure+total_wall+total_grains-net_remap
    if abs(balance)>1e-11+1.01*c['wind_tol']*total_top:raise ValueError('Cumulative air budget failed')
    if abs(total_grains-total_drag)>1.e-11+1.e-9*abs(total_grains):raise ValueError('Cumulative exchange failed')
    cumulative=dict(net_change=last_p-first_p,J_top=total_top,J_wall=total_wall,J_grains=total_grains,
                    J_remap=net_remap,residual=balance,exchange_error=total_grains-total_drag,
                    relative_to_top=abs(balance)/total_top)
if previous64 is not None:
    joint=balance-total_grains+r['P_end']-first_grain+bed_J
    clean=r['clean_momentum_end']-first_clean-total_top-clean_pressure+clean_wall
    if max(abs(joint),abs(clean))>1e-10+1.01*c['wind_tol']*total_top+1e-9*abs(total_grains):
        raise ValueError('Cumulative V6.4 clean or combined balance mismatch')
    cumulative.update(J_pressure=net_pressure,abs_J_pressure=abs_pressure,J_pressure_geometry=geometry_J,
        max_step_pressure_error=max_pressure_err,clean_residual=clean,joint_residual=joint,
        max_window_clean_error=max_clean,max_window_joint_error=max_joint,
        relative_to_external_scale=abs(balance)/(total_top+abs_pressure))
mesh=mesh65.check_profiles(case,c,profile_steps) if c.get('upper',{}).get('version')==65 else None
print(json.dumps(dict(rows=n,mesh=mesh,wind_driver=c.get('wind_driver','stress'),
    upper=dict(max_top_impulse_error_Pa_s=top_error,reflections=hits,near_top_samples=near,
               min_clearance_m=clearance,max_Q99_m=q99 or None,
               review_particle_lid=bool(hits or near)) if 'upper' in c else None,end_s=r['time'],forcing_max_abs_error=err,observed_ustar_range=[lo,hi],
    wind_solver=c.get('wind_solver','legacy'),min_air_stress_ratio=min_ratio,
    half_clipped_windows=half_windows,clipped_update_fraction=clipped/max(1,updates),
    periodic_clip_fraction=periodic_clips/periodic_updates if periodic_updates else None,
    cumulative_air_Pa_s=cumulative,
    boundary=dict(mode=c.get('air_boundary'),initial_half_m=r['h_half_initial'],
        max_update_jump_d=peak_jump,total_travel_d=path_d,weak_updates=weak_steps,
        gross_remap_Pa_s=abs_remap,remap_to_top=abs_remap/total_top if total_top else None,
        folded_Pa_s=folded,max_remap_error=peak_remap,max_exchange_error=peak_exchange)
        if 'air_boundary' in c else None,
    shelter=dict(air_m=r.get('h_air'),mean_blocked_fraction=blocked_sum/n,
                 max_half_bulk_drift_from_first_output_d=max_drift,unreliable_bulk_rows=weak)
       if c.get('bed_drag')=='sheltered' else None,
    sliced_bed=dict(min_m=bed_min,max_m=bed_max,max_jump_d=jump,max_phi=max_phi)
       if c.get('bed_surface')=='sliced' else None,
    air=dict(max_residual=solver_max,mean_evals=eval_total/max(1,updates),max_evals=max_evals,backtracks=backs,
             max_abs_budget_Pa_s=max_balance,max_abs_exchange_Pa_s=max_exchange,max_step_error_Pa_s=max_step,
             negative_stress_update_fraction=negative/max(1,updates)) if c.get('wind_solver')=='unsteady' else None,
    coupling=dict(max_residual=solver_max,mean_evals=eval_total/max(1,updates),max_evals=max_evals,
                  backtracks=backs) if c.get('wind_solver')=='coupled' else None,
    note='Checks time, driver and solver diagnostics; does not certify steady background, cycle convergence or physical validity.'),indent=2))
