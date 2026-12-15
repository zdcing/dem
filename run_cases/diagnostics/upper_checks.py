"""Independent V6.3/V6.4 forcing, lid and probe diagnostics (SI)."""
import math
from bisect import bisect_left
from .mesh65 import faces

PROBES=('air_U_ref','air_tau_ref','air_U_20d','air_U_50d','air_U_100d','air_U_top_cell',
        'air_tau_1d','air_tau_5d','air_tau_10d','air_tau_20d','air_tau_50d','air_tau_100d',
        'clean_U_ref','clean_tau_ref','clean_U_5d','clean_tau_wall')
FIELDS=PROBES+('N_near_top','z_max','top_clearance','N_top_reflect','Q_top_fraction','z_Q99',
               'Q_positive_layer','air_tau_step')

def impulse(c,end,width):
    """Integrate the command using its primitive, independent of the C++ sinc form."""
    g=c['periodic']
    a,u=g['amplitude'],c['ustar']
    w=2*math.pi/g['period']
    hi=max(0.,end-g['start'])
    lo=max(0.,hi-width)
    return c['rho_air']*(u*u*width+2*u*a*(math.cos(w*lo)-math.cos(w*hi))/w+
                          a*a*((hi-lo)/2-(math.sin(2*w*hi)-math.sin(2*w*lo))/(4*w)))

def validate(c,r):
    b=c['upper']
    pressure=c.get('wind_driver')=='pressure'
    if b['version'] not in (63,64,65) or b['waveform']!=('constant_top_pressure_kick' if pressure else 'squared_sine_exact_impulse'):
        raise ValueError('Unexpected air driver')
    z=b['air_top_m']
    graded=b['version']==65
    if graded:
        edge=faces(b['air_cells'])
        if (b['mesh']!='smooth_300mm' or z!=.30 or b['dz_m'] is not None or
                c['air_model'].get('reaction')!='visible_area_overlap' or
                c['air_model'].get('drag_sampling')!='visible_area_mean'):
            raise ValueError('V6.5 mesh or coupling mismatch')
        last_dz=edge[-1]-edge[-2]
    else:
        last_dz=b['dz_m']
        if not math.isclose(b['air_cells']*last_dz,z,abs_tol=1e-14):raise ValueError('Invalid uniform mesh')
    if (b['dem_top_m']!=c['Lz']
            or not math.isclose(b['initial_floor_m']+b['ref_height_m'],b['z_ref_m'],abs_tol=1e-14)
            or not r['h_air']<b['z_ref_m']<=z-.5*last_dz+1e-14
            or r['h_air']+100*c['dm']>z-.5*last_dz+1e-14):
        raise ValueError('Invalid air reference, probe or top geometry')
    if any(k not in r or not math.isfinite(r[k]) for k in FIELDS):
        raise ValueError('Missing or invalid V6.3 probes')
    surface=b.get('lid_rule')=='sphere_surface'
    if surface!=('z_surface_max' in r):raise ValueError('Reflection rule and profile columns differ')
    top=r['z_surface_max'] if surface else r['z_max']
    if b.get('lid_action')=='abort_first_contact' and (
            not surface or r['N_top_reflect']!=0 or r['top_clearance']<=0 or top>=z):
        raise ValueError('INVALID CASE: contact or reflection at the particle lid')
    if surface and not (z==c['Lz'] and c['diameter_min']/2-1e-12<=top-r['z_max']<=c['diameter_max']/2+1e-12):
        raise ValueError('Invalid outer surface height')
    if not (0<=r['z_max']<=top<=c['Lz'] and abs(top+r['top_clearance']-c['Lz'])<1e-12
            and 0<=r['Q_top_fraction']<=1+1e-12 and r['Q_positive_layer']>=0
            and all(r[k]>=0 and r[k]==int(r[k]) for k in ('N_top_reflect','N_near_top'))):
        raise ValueError('Invalid particle lid diagnostics')
    if r['Q_positive_layer']==0:
        if r['z_Q99'] or r['Q_top_fraction']:raise ValueError('Nonzero quantile without positive flux')
    elif graded:
        i=bisect_left(edge,r['z_Q99']-1e-13)
        if not (0<i<len(edge) and abs(edge[i]-r['z_Q99'])<1e-12 and edge[i]>=c['saltation_zcut'] and edge[i-1]<=r['z_max']+1e-12):
            raise ValueError('V6.5 flux height is not a valid upper face')
    elif not c['saltation_zcut']<=r['z_Q99']<=min(z,r['z_max']+b['dz_m'])+1e-12:
        raise ValueError('Invalid positive flux height')
    end=r['step']*c['dt']
    dt=c['wind_every']*c['dt']
    delta=abs(r['air_J_top']-impulse(c,end,r['window_s']))
    if delta>1e-12+1e-9*abs(r['air_J_top']) or abs(r['air_tau_step']*dt-impulse(c,end,dt))>1e-12:
        raise ValueError('Analytic top impulse mismatch')
    if (b['version'] in (64,65))!=('pressure_driver' in r) or (pressure and b['version'] not in (64,65)):
        raise ValueError('V6.4 momentum output mismatch')
    if b['version'] in (64,65):validate64(c,r)
    return delta

def cycle_metrics(row):
    for k,den in [('air_tau_wall','air_tau_top'),('clean_tau_wall','air_tau_top'),
                  ('air_U_ref','clean_U_ref'),('air_U_5d','clean_U_5d')]:
        a=row.get(k+'_amplitude')
        b=row.get(den+'_amplitude')
        row[k+'_over_'+den]=a/b if a is not None and b and b>1e-14 else None
    for k in ('air_U_ref','air_U_5d','clean_U_ref','air_pressure_U','air_pressure_a'):
        if k+'_amplitude' not in row:continue
        x,y=row.get('harmonic_lag_deg'),row.get(k+'_lag_deg')
        row['Q_lag_vs_'+k+'_deg']=(x-y+180)%360-180 if x is not None and y is not None else None

def add_window(row,part):
    for key in PROBES:row[key]=sum(r[key] for r in part)/len(part)
    for key in ('N_top_reflect','N_near_top'):row[key]=sum(r[key] for r in part)
    row['top_clearance']=min(r['top_clearance'] for r in part)
    q=sum(r['Q_positive_layer'] for r in part)
    row['Q_top_fraction']=sum(r['Q_top_fraction']*r['Q_positive_layer'] for r in part)/q if q else None
    if 'air_J_pressure' in part[0]:
        duration=sum(r['window_s'] for r in part)
        for k in ('air_J_pressure','air_abs_J_pressure','air_J_pressure_geometry','clean_J_pressure'):
            row[k+'_per_s']=sum(r[k] for r in part)/duration
        for k in DRIVE_PROBES:row[k]=sum(r[k] for r in part)/len(part)
        row['max_joint_residual']=max(abs(r['joint_budget_residual']) for r in part)
    row['U_ref_deficit']=row['clean_U_ref']-row['air_U_ref']

def summarize(rows):
    return dict(reflections=sum(int(r['N_top_reflect']) for r in rows),
                near_top_samples=sum(int(r['N_near_top']) for r in rows),
                min_clearance_m=min(r['top_clearance'] for r in rows),
                max_Q99_m=max(r['z_Q99'] for r in rows) or None,
                max_Q_top_fraction=max((r['Q_top_fraction'] for r in rows if r['Q_positive_layer']>0),default=None))

DRIVE_PROBES=('air_pressure_U','air_pressure_a','air_dpdx')
BUDGET64=DRIVE_PROBES+('pressure_driver','air_dU_pressure','air_J_pressure','air_abs_J_pressure',
    'air_J_pressure_geometry','air_max_pressure_error','clean_J_pressure','clean_J_wall',
    'clean_momentum_start','clean_momentum_end','clean_budget_residual','grain_P_start','joint_budget_residual')

def validate64(c,r):
    """Use absolute endpoint velocities and discrete integration by parts on moving cuts."""
    g,b=c['periodic'],c['upper']
    pressure=c.get('wind_driver')=='pressure'
    B=g.get('pressure_amplitude',0.)
    if (c.get('wind_driver') not in ('pressure','stress') or B<0 or not math.isfinite(B)
        or pressure!=(B>0) or (pressure and g['amplitude']) or r['pressure_driver']!=int(pressure)):
        raise ValueError('Pressure mode or amplitude inconsistent')
    if any(not math.isfinite(r[k]) for k in BUDGET64):raise ValueError('Invalid V6.4 diagnostics')
    t=r['step']*c['dt'];dt=r['window_s'];rho=c['rho_air'];w=2*math.pi/g['period']
    phase=w*max(0.,t-g['start'])
    u=B*math.sin(phase)
    v=B*math.sin(w*max(0.,t-dt-g['start']))
    a=B*w*math.cos(phase) if t>=g['start'] else 0.
    for k,x in [('air_pressure_U',u),('air_pressure_a',a),('air_dpdx',-rho*a),('air_dU_pressure',u-v)]:
        if abs(r[k]-x)>1e-10*max(1.,B*w if k in ('air_pressure_a','air_dpdx') else B):
            raise ValueError('Pressure command mismatch '+k)
    H=b['air_top_m']
    J=r['air_J_pressure']
    corr=r['air_J_pressure_geometry']
    expected=rho*((H-r['h_air'])*u-(H-r['h_air_start'])*v)+corr
    reference=rho*(H-b['initial_floor_m'])*(u-v)
    gross=r['air_abs_J_pressure']
    tol=1e-12+1e-10*gross
    if (gross<0 or gross+tol<abs(J) or abs(J-expected)>tol or
        abs(r['clean_J_pressure']-reference)>tol or abs(corr)>rho*B*c['dm']*r['air_travel_d']+tol or
        not 0<=r['air_max_pressure_error']<=tol or
        gross>rho*H*B*w*min(dt,max(t-g['start'],0.))+tol):
        raise ValueError('Pressure impulse or moving air geometry mismatch')
    top=r['air_J_top']
    net=r['air_momentum_end']-r['air_momentum_start']-top-J+r['air_J_wall']-r['air_J_remap']
    air=net+r['air_J_grains']
    joint=net+r['P_end']-r['grain_P_start']+dt*r['bed_stress_mean']
    clean=r['clean_momentum_end']-r['clean_momentum_start']-top-r['clean_J_pressure']+r['clean_J_wall']
    if max(abs(air-r['air_budget_residual']),abs(clean-r['clean_budget_residual']),
           abs(joint-r['joint_budget_residual']))>1e-11+1e-10*(abs(r['P_end'])+abs(dt*r['bed_stress_mean'])):
        raise ValueError('Reconstructed momentum residual mismatch')
    if max(abs(air),abs(clean),abs(joint))>1e-11+1.01*c['wind_tol']*top+1.e-9*abs(r['air_J_grains']):
        raise ValueError('V6.4 air, clean or joint momentum mismatch')

def cycle_budget64(c,rows,start,end):
    """Sum only whole windows. Never allocate a fraction of an impulse by interpolation."""
    a,b=rows[0],rows[-1]
    w=a['window_s']
    aligned=abs(a['time']-w-start)<=w*1e-8 and abs(b['time']-end)<=w*1e-8
    report=dict(momentum_cycle='aligned' if aligned else 'unaligned')
    if not aligned:return report
    for key in ('air_J_top','air_J_pressure','air_abs_J_pressure','air_J_pressure_geometry',
                'air_J_wall','air_J_remap','air_J_grains','clean_J_pressure','clean_J_wall'):
        report[key]=math.fsum(r[key] for r in rows)
    report['J_bed']=math.fsum(r['bed_stress_mean']*r['window_s'] for r in rows)
    report['delta_P_air']=b['air_momentum_end']-a['air_momentum_start']
    report['delta_P_grains']=b['P_end']-a['grain_P_start']
    common=report['delta_P_air']-report['air_J_top']-report['air_J_pressure']+report['air_J_wall']-report['air_J_remap']
    report['air_residual']=common+report['air_J_grains']
    report['joint_residual']=common+report['delta_P_grains']+report['J_bed']
    report['clean_residual']=(b['clean_momentum_end']-a['clean_momentum_start']-report['air_J_top']
                              -report['clean_J_pressure']+report['clean_J_wall'])
    report['pressure_cycle_error']=report['air_J_pressure']-report['air_J_pressure_geometry']
    limit=1e-10+1.01*c['wind_tol']*report['air_J_top']+1e-9*abs(report['air_J_grains'])
    if (max(abs(report[k]) for k in ('air_residual','clean_residual','joint_residual'))>limit or
        max(abs(report['pressure_cycle_error']),abs(report['clean_J_pressure']))>1e-10+1e-9*report['air_abs_J_pressure']):
        raise ValueError('V6.4 onset-aligned cycle momentum mismatch')
    return report
