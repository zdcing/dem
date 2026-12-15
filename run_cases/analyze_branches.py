#!/usr/bin/env python3
"""Pair rising and falling total or fixed-height flux within complete forcing cycles (SI units)."""
import argparse
from bisect import bisect_left, bisect_right
from collections import defaultdict,Counter
import csv
import hashlib
import heapq
import json
import math
from pathlib import Path
from statistics import median
from tempfile import TemporaryDirectory
from diagnostics.branch_events import excursions,level_crossing
from diagnostics import shelter_checks
from diagnostics import upper_checks

DEFAULT_LEVELS = (.2, .3, .4, .5, .6, .7, .8, .9)
SUM_KEYS = ('J_drag','J_contact','P_in','P_out','delta_stay','delta_enter','delta_leave',
            'n_in','n_out','n_takeoffs','n_landings','n_micro','momentum_residual','exchange_residual')
ORIGINS = ('unknown','splash_candidate','rebound','aerodynamic_candidate','injected','indirect_candidate','mixed_candidate')


AIR_PROBES=('air_tau_top','air_tau_wall','air_U_1d','air_U_5d','air_U_10d')

def air_harmonics(rows,onset,omega):
    # End-of-window probes, unlike Q which is a window average. Fit an
    # intercept and sin/cos at actual timestamps to avoid a half-window shift.
    if len(rows)<3:return {}
    phases=[omega*(r['time']-onset) for r in rows]
    def centered(a):
        mean=sum(a)/len(a)
        return [v-mean for v in a]
    x=centered(list(map(math.sin,phases)))
    y=centered(list(map(math.cos,phases)))
    def dot(a,b):return sum(u*v for u,v in zip(a,b))
    xx,yy,xy=dot(x,x),dot(y,y),dot(x,y)
    det=xx*yy-xy*xy
    if det<=1e-12*len(rows)**2:return {}
    result={}
    probes=AIR_PROBES+(upper_checks.PROBES if 'air_U_ref' in rows[0] else ())
    if 'pressure_driver' in rows[0]:probes+=upper_checks.DRIVE_PROBES
    for field in probes:
        v=centered([r[field] for r in rows])
        sx,sy=dot(x,v),dot(y,v)
        a,b=(sx*yy-sy*xy)/det,(sy*xx-sx*xy)/det
        amp=math.hypot(a,b)
        result[field+'_amplitude']=amp
        result[field+'_lag_deg']=math.degrees(math.atan2(-b,a)) if amp>1e-14 else None
    return result


def wind_cycles(data,edges,cfg):
    """All complete onset-anchored cycles, including spin-up. Air probes are endpoint samples."""
    period=cfg['periodic']['period']
    onset=cfg['periodic']['start']
    width=data[0]['window_s']
    first=max(0,math.ceil((edges[0]-onset)/period-1e-9))
    last=math.floor((edges[-1]-onset)/period+1e-9)
    if period<3*width:return
    for i in range(first,last):
        lo=onset+i*period
        hi=onset+(i+1)*period
        a=bisect_right(edges,lo+width*1e-8)-1
        b=bisect_right(edges,hi+width*1e-8)-1
        part=data[max(a,0):b]
        if len(part)<3:continue
        r=dict(cycle=i+1,start_s=lo,end_s=hi,probe_samples=len(part))
        r.update(air_harmonics(part,onset,2*math.pi/period))
        upper_checks.cycle_metrics(r)
        if 'air_J_pressure' in part[0]:
            r.update(upper_checks.cycle_budget64(cfg,part,lo,hi))
        for key in list(r):
            if key.startswith('Q_lag_vs_'):del r[key]
        if 'pilot_request' in cfg and 'clean_U_ref_amplitude' in r:
            target=cfg['pilot_request']['target']
            r.update(target_ref_A1_mps=target,clean_ref_relative_error=r['clean_U_ref_amplitude']/target-1)
        yield r

def read_rows(path, columns=None, frame_cohorts=False):
    with path.open(encoding='utf-8-sig', newline='') as stream:
        reader = csv.DictReader(stream)
        cohort_field = 'air_flux_by_takeoff_step'
        names = columns or [k for k in reader.fieldnames or [] if not (frame_cohorts and k==cohort_field)]
        if not names or not set(names).issubset(reader.fieldnames or []):
            raise ValueError(f'{path}: missing columns')
        previous = -1
        for line, record in enumerate(reader, 2):
            row = {key: float(record[key]) for key in names}
            if not all(map(math.isfinite, row.values())) or not row['step'].is_integer() or row['step'] <= previous:
                raise ValueError(f'{path}:{line}: invalid value or non-increasing step')
            previous = row['step'] = int(row['step'])
            if frame_cohorts and cohort_field in record:
                cohorts = json.loads(record[cohort_field])
                if any(not isinstance(born,int) or not 0<=born<=previous or not math.isfinite(q)
                       for born,q in cohorts):
                    raise ValueError(f'{path}:{line}: invalid airborne takeoff cohort')
                row[cohort_field] = cohorts
            yield row


def smooth(values, half):
    prefix = [0.]
    for v in values:
        prefix.append(prefix[-1]+v)
    result = []
    for i in range(len(values)):
        a,b = max(0,i-half),min(len(values),i+half+1)
        result.append((prefix[b]-prefix[a])/(b-a))
    return result


def write_table(path, rows, first_fields, encoding='utf-8'):
    fields = dict.fromkeys(first_fields)
    for row in rows:
        fields.update(dict.fromkeys(row))
    with path.open('w', newline='', encoding=encoding) as stream:
        writer = csv.DictWriter(stream, fieldnames=list(fields))
        writer.writeheader()
        writer.writerows(rows)


def analyze(folder, out, discard=1, definition='both', smooth_s=None, levels=DEFAULT_LEVELS,
            anchor='onset', with_flights=True, snapshots=None, cycle_tolerances=None,
            match_flux='all',max_mismatch=.02,max_target_error=.02):
    folder = Path(folder)
    from diagnostics.validity652 import require_valid
    require_valid(folder)
    cfg = json.loads((folder/'config.json').read_text(encoding='utf-8-sig'))
    driver = cfg.get('periodic',{})
    pressure=cfg.get('wind_driver')=='pressure'
    if driver.get('amplitude',0) <= 0 and not pressure:
        return {'status':'constant_wind'}
    if discard<0 or not levels or any(not 0<x<1 for x in levels) or list(levels)!=sorted(set(levels)):
        raise ValueError('Require nonnegative discard count and increasing, distinct levels strictly inside (0,1)')
    if cycle_tolerances is not None and (len(cycle_tolerances)!=3 or
            any(not math.isfinite(v) or v<0 for v in cycle_tolerances) or cycle_tolerances[2]>180):
        raise ValueError('Cycle tolerances require two nonnegative fractions and a phase tolerance in [0,180] degrees')
    period,onset,dt = driver['period'],driver['start'],cfg['dt']
    smoothing = min(.0505,.05*period) if smooth_s is None else smooth_s
    if not math.isfinite(smoothing) or not 0<=smoothing<period:
        raise ValueError('Smoothing must be in [0, period)')
    fields = ('step','time','window_s','Q_salt_fixed','M_salt_fixed','Q_all','ustar_applied')
    if match_flux not in ('all','fixed') or not 0<=max_mismatch<=2 or not 0<=max_target_error<=2:
        raise ValueError('Invalid flux definition or relative mismatch tolerance')
    with (folder/'transport.csv').open(encoding='utf-8-sig') as fh:
        header=next(csv.reader(fh))
    if 'clipped_updates' in header:
        fields+=('clipped_updates','wind_updates','min_air_stress_ratio')
    sliced='bed_phi_peak' in header or cfg.get('bed_surface')=='sliced'
    if sliced:
        fields+=('h0','N_exposed','N_partial','bed_max_jump_d','bed_phi_peak','bed_phi_lower','bed_phi_upper')
    sheltered=cfg.get('bed_drag')=='sheltered'
    if sheltered!=('h_air' in header):raise ValueError('Inconsistent shelter schema')
    if sheltered:fields+=shelter_checks.FIELDS
    moving='air_boundary' in cfg
    if moving!=('h_air_force' in header):raise ValueError('Air boundary schema mismatch')
    if moving:
        fields+=shelter_checks.BOUNDARY
        if cfg['wind_solver']=='unsteady':fields+=shelter_checks.BUDGET
    if 'coupling_max_residual' in header:
        fields+=('coupling_max_residual',)
    if 'air_max_residual' in header or cfg.get('wind_solver')=='unsteady':
        if 'wind_updates' not in fields:raise ValueError('Incomplete air diagnostics')
        fields+=AIR_PROBES+('air_max_residual','air_negative_updates','air_budget_residual','air_J_grains',
                            'air_J_top','air_J_wall','air_J_remap','air_momentum_start','air_momentum_end')
    upper='upper' in cfg
    if upper!=('N_top_reflect' in header):raise ValueError('V6.3 top boundary schema mismatch')
    if upper:fields+=upper_checks.FIELDS
    if 'z_surface_max' in header:fields+=('z_surface_max',)
    if upper and cfg['upper']['version'] in (64,65):
        fields+=upper_checks.BUDGET64+('P_end','bed_stress_mean')
    data = list(read_rows(folder/'transport.csv',fields))
    if not data:
        raise ValueError('Empty transport.csv')
    width = data[0]['window_s']
    if width<=0:
        raise ValueError('Invalid transport averaging window')
    for i,r in enumerate(data):
        if sheltered:shelter_checks.validate(cfg,r,data[i-1] if i else None)
        if upper:upper_checks.validate(cfg,r)
        if sliced:
            phi=cfg['bed_model']['phi']
            if not (r['bed_phi_upper']<phi<=r['bed_phi_lower']<=r['bed_phi_peak']) or not (
                    cfg['hbase']<=r['h0']<cfg['Lz'] and 0<=r['bed_max_jump_d']<=1):
                raise ValueError(f"Invalid sliced bed at step {r['step']}")
        if (not math.isclose(r['step']*dt,r['time'],abs_tol=1e-10) or
            not math.isclose(r['window_s'],width,abs_tol=1e-12) or
            (i and not math.isclose(r['time']-data[i-1]['time'],width,abs_tol=1e-10))):
            raise ValueError('Transport windows must be contiguous and uniform; check checkpoint history')
    edges = [data[0]['time']-width]+[r['time'] for r in data]
    times = [r['time']-width/2 for r in data]
    half = int(smoothing/(2*width)+1e-8)
    match_field='Q_all' if match_flux=='all' else 'Q_salt_fixed'
    q = [r[match_field] for r in data]
    filtered = smooth(q,half)
    layer = []
    layer_path = folder/'motion_layer.csv'
    if layer_path.is_file():
        layer = list(read_rows(layer_path))
        if (len(layer)!=len(data) or any(a['step']!=b['step'] or abs(a['window_s']-b['window_s'])>1e-10
                                        or abs(a['time']-b['time'])>1e-9 for a,b in zip(data,layer))):
            raise ValueError('motion_layer.csv and transport.csv cover different windows')
        # Validate both endpoints and independently recompute the two ledgers.
        # Signed sums across a long window could hide compensating errors.
        for i,r in enumerate(layer):
            delta=r['P_end']-r['P_start']
            budget=r['J_drag']+r['J_contact']+r['P_in']-r['P_out']
            exchange=r['delta_stay']+r['delta_enter']+r['delta_leave']
            if (not math.isclose(delta,budget,abs_tol=1e-11,rel_tol=1e-8)
                or not math.isclose(delta,exchange,abs_tol=1e-11,rel_tol=1e-8)
                or (i and not math.isclose(layer[i-1]['P_end'],r['P_start'],abs_tol=1e-11,rel_tol=1e-8))):
                raise ValueError(f"Fixed-layer momentum mismatch at step {r['step']}")
        state_columns=('Q_rest','Q_creep','Q_short_flight','Q_saltation','Q_unknown_air','Q_bed_activity')
        evidence=cfg.get('motion',{}).get('origin_model')=='evidence'
        origin_names=ORIGINS if evidence else ORIGINS[:5]
        if evidence and not all('Q_origin_'+s in layer[0] for s in ORIGINS):
            raise ValueError('Missing evidence-v4 origin flux columns')
        partitions=[state_columns,('Q_up','Q_down_or_level'),('Q_height_0_2mm','Q_height_2_12mm','Q_height_ge12mm'),
                    tuple('Q_origin_'+s for s in origin_names)+('Q_supported',)]
        for a,b in zip(data,layer):
            if not math.isclose(a['Q_salt_fixed'],b['Q_layer'],rel_tol=2e-9,abs_tol=1e-12):
                raise ValueError(f"Fixed-layer flux mismatch at step {a['step']}")
            for keys in partitions:
                if not math.isclose(sum(b[k] for k in keys),b['Q_layer'],rel_tol=2e-9,abs_tol=1e-12):
                    raise ValueError(f"Layer partition {keys[0]} fails at step {a['step']}")
    elif cfg.get('motion',{}).get('enabled') and cfg['motion'].get('event_schema')==3:
        raise ValueError('Missing required motion_layer.csv')
    area = cfg['Lx']*cfg['Ly']
    mono = cfg.get('grain_distribution',{}).get('kind')=='monodisperse'
    grain_mass = cfg['rho_p']*math.pi*cfg['dm']**3/6
    windows,cycles = [],[]
    defs = ('range','peak') if definition=='both' else (definition,)

    def nearest_edge(t):
        i = bisect_left(edges,t)
        if i==0 or i==len(edges):return min(i,len(edges)-1)
        return i if edges[i]-t<t-edges[i-1] else i-1

    def window(cycle, method, kind, branch, low, high, start, end, cross, target, cycle_lo,cycle_hi, quality):
        row=dict(cycle=cycle,event_id=event['event_id'],event_peak_s=event['peak_s'],
                 definition=method,kind=kind,branch=branch,low=low,high=high,
                 target_Q=target,cross_s=cross,exact_start_s=start,exact_end_s=end,peak_quality=quality)
        windows.append(row)
        if kind=='level':
            row['crossing_count']=num_hits
            if num_hits>1:
                row['status']='multiple_crossings';return
            if target<=0:
                row['status']='nonpositive_target';return
            if cross is not None:
                row['cross_phase']=((cross-onset)/period)%1
                row['cross_wind_cycle']=math.floor((cross-origin)/period)+1
        if start is None or end is None:
            row['status']='missing_crossing';return
        a,b=nearest_edge(max(cycle_lo,start)),nearest_edge(min(cycle_hi,end))
        if b<=a:
            row['status']='below_resolution';return
        if kind=='level':
            # A symmetric interval must lie on one side of the crest.
            if start<cycle_lo-1.e-10 or end>cycle_hi+1.e-10:
                row['status']='clipped_window';return
            ia,ib=max(0,a-1),min(len(filtered)-1,b)
            row['slope']=(filtered[ib]-filtered[ia])/(times[ib]-times[ia])
            if row['slope']*(1 if branch=='rise' else -1)<=0:
                row['status']='wrong_direction';return
        part=data[a:b]
        mass=sum(v['M_salt_fixed'] for v in part)/len(part)
        flux=sum(v['Q_salt_fixed'] for v in part)/len(part)
        row['match_Q']=sum(q[a:b])/len(part)
        if kind=='level':
            row['target_rel_error']=abs(row['match_Q']-target)/target
        if sliced:
            for key in ('h0','N_exposed','N_partial')+(shelter_checks.FIELDS if sheltered else ()):
                row[key]=sum(v[key] for v in part)/len(part)
            row['bed_max_jump_d']=max(v['bed_max_jump_d'] for v in part)
            row['bed_phi_peak']=max(v['bed_phi_peak'] for v in part)
        if moving:
            row['h_air_force']=sum(v['h_air_force'] for v in part)/len(part)
            row['air_displacement_d']=(part[-1]['h_air']-part[0]['h_air_start'])/cfg['dm']
            row['air_travel_d']=sum(v['air_travel_d'] for v in part)
            row['air_weak_updates']=sum(v['air_weak_updates'] for v in part)
            if 'air_abs_J_remap' in part[0]:
                row['air_abs_remap_stress']=sum(v['air_abs_J_remap'] for v in part)/(len(part)*width)
        if 'clipped_updates' in part[0]:
            n=sum(v['wind_updates'] for v in part)
            row['clip_fraction']=sum(v['clipped_updates'] for v in part)/n if n else None
            row['min_air_stress_ratio']=min(v['min_air_stress_ratio'] for v in part)
        if 'air_max_residual' in part[0]:
            if upper:upper_checks.add_window(row,part)
            for key in AIR_PROBES:row[key]=sum(v[key] for v in part)/len(part)
            row['max_solver_residual']=max(v['air_max_residual'] for v in part)
            row['air_negative_fraction']=sum(v['air_negative_updates'] for v in part)/n if n else None
            row['air_max_abs_budget']=max(abs(v['air_budget_residual']) for v in part)
            row['air_acceleration_stress']=(part[-1]['air_momentum_end']-part[0]['air_momentum_start'])/(len(part)*width)
            for key in ('air_J_grains','air_J_top','air_J_wall','air_J_remap'):
                row[key+'_per_s']=sum(v[key] for v in part)/(len(part)*width)
        if 'coupling_max_residual' in part[0]:
            row['max_solver_residual']=max(v['coupling_max_residual'] for v in part)
        row.update(status='included',start_step=round(edges[a]/dt),end_step=round(edges[b]/dt),
                   start_s=edges[a],end_s=edges[b],n_transport=b-a,duration_s=edges[b]-edges[a],
                   Q=flux,M=mass,V=flux/mass if mass>0 else None,
                   Q_all=sum(v['Q_all'] for v in part)/len(part),
                   ustar=sum(v['ustar_applied'] for v in part)/len(part))
        row['Q_below_cutoff']=row['Q_all']-flux
        if mono:row['N_layer']=mass*area/grain_mass
        first,last=part[0],part[-1]
        m0,m1=first['M_salt_fixed'],last['M_salt_fixed']
        if m0>0 and m1>0:
            v0,v1=first['Q_salt_fixed']/m0,last['Q_salt_fixed']/m1
            row['delta_Q_mass']=(v0+v1)*.5*(m1-m0)
            row['delta_Q_velocity']=(m0+m1)*.5*(v1-v0)
        if layer:
            samples=layer[a:b]
            row['P_start'],row['P_end']=samples[0]['P_start'],samples[-1]['P_end']
            for key in samples[0]:
                if key in SUM_KEYS:row[key]=sum(v[key] for v in samples)
                elif key.startswith('Q_') or key=='N_layer':row[key]=sum(v[key] for v in samples)/len(samples)
            row['net_boundary']=row['P_in']-row['P_out']
            row['delta_P']=row['P_end']-row['P_start']
            row['budget_error']=row['delta_P']-row['J_drag']-row['J_contact']-row['net_boundary']
            for key in ('n_in','n_out','n_takeoffs','n_landings'):
                row[key+'_per_m2_s']=row[key]/(row['duration_s']*area)

    # At trough anchoring, cycle k is centred on the same forcing peak as onset cycle k.
    origin = onset if anchor=='onset' else onset-period/4
    # Discard full periods, even when the first complete trough-to-trough
    # interval starts three quarters of a cycle after the forcing onset.
    first_cycle=max(math.ceil((max(onset,edges[0])-origin)/period-1e-9),0)+discard
    stop_cycle=math.floor((edges[-1]-origin)/period+1e-9)
    for k in range(first_cycle,stop_cycle):
        lo,hi=origin+k*period,origin+(k+1)*period
        a,b=bisect_left(times,lo),bisect_left(times,hi)
        t,f=times[a:b],filtered[a:b]
        if len(t)<3:
            cycles.append(dict(cycle=k+1,start_s=lo,end_s=hi,peak_quality='below_resolution'));continue
        peak=max(range(len(f)),key=f.__getitem__)
        base,top=min(f),f[peak]
        amp=top-base
        if amp<=max(1e-15,abs(top)*1e-10) or top<=0:quality='flat_or_no_positive_flux'
        elif peak in (0,len(f)-1):quality='peak_at_boundary'
        else:
            threshold=top-.05*amp
            islands=sum(v>=threshold and (i==0 or f[i-1]<threshold) for i,v in enumerate(f))
            quality='multiple_near_peaks' if islands>1 else 'single_peak'
            if sum(abs(v-top)<=max(1e-16,abs(top)*1e-12) for v in f)>1:quality+='|plateau'
        weights=[min(edges[i+1],hi)-max(edges[i],lo) for i in range(max(0,bisect_right(edges,lo)-1),min(len(data),bisect_left(edges,hi)))]
        i0=max(0,bisect_right(edges,lo)-1)
        # Integrate the measured, piecewise-constant scalar output over the exact forcing period.
        sine=cosine=0.
        omega=2*math.pi/period
        for j,w in enumerate(weights,i0):
            x,y=omega*(max(edges[j],lo)-onset),omega*(min(edges[j+1],hi)-onset)
            sine+=q[j]*(math.cos(x)-math.cos(y))/math.pi
            cosine+=q[j]*(math.sin(y)-math.sin(x))/math.pi
        harmonic=math.hypot(sine,cosine)
        cycles.append(dict(cycle=k+1,start_s=lo,end_s=hi,Q_mean=sum(w*q[j] for j,w in enumerate(weights,i0))/period,
                          Q_min=base,Q_peak=top,peak_s=t[peak],harmonic_amplitude=harmonic,
                          harmonic_lag_deg=math.degrees(math.atan2(-cosine,sine)) if harmonic>1e-14 else None,
                          peak_quality=quality))
        if 'air_max_residual' in data[0]:
            samples=data[bisect_right(edges,lo+width*1e-8)-1:bisect_right(edges,hi+width*1e-8)-1]
            cycles[-1].update(air_harmonics(samples,onset,omega))
            if upper:
                upper_checks.cycle_metrics(cycles[-1])
                if samples:cycles[-1].update(upper_checks.summarize(samples))
                if 'pilot_request' in cfg and 'clean_U_ref_amplitude' in cycles[-1]:
                    target=cfg['pilot_request']['target']
                    cycles[-1]['clean_ref_relative_error']=cycles[-1]['clean_U_ref_amplitude']/target-1
    # The wind-cycle table above is for harmonics only. Never cut Q at its edges.
    events=excursions(times,filtered,onset,period,discard,origin,width,half)
    for event in events:
        left,peak,right=event.pop('indices')
        quality=event['quality']
        if quality!='single_peak':continue
        t,f=times[left:right+1],filtered[left:right+1]
        peak-=left
        top,base=event['peak_Q'],event['base_Q']
        cycle=event['cycle']
        for method in defs:
            floor=base if method=='range' else 0.
            points={}
            for branch in ('rise','fall'):
                rising=branch=='rise'
                lo,hi=(t[0],t[peak]) if rising else (t[peak],t[-1])
                for level in levels:
                    target=floor+level*(top-floor)
                    x,num_hits=level_crossing(t,f,peak,target,rising)
                    points[branch,level]=x
                    radius=max(width/2,min(.010,period*.01))
                    window(cycle,method,'level',branch,level,level,x-radius if x is not None else None,
                           x+radius if x is not None else None,x,target,lo,hi,quality)
                points[branch,1.]=t[peak]
                for low,high in zip(levels,(*levels[1:],1.)):
                    start,end=points[branch,low],points[branch,high]
                    if branch=='fall':start,end=end,start
                    window(cycle,method,'band',branch,low,high,start,end,None,None,lo,hi,quality)

    if snapshots is not None:
        snap=Path(snapshots)
        meta=json.loads(snap.with_suffix('.json').read_text(encoding='utf-8'))
        if meta['config_sha256']!=hashlib.sha256((folder/'config.json').read_bytes()).hexdigest():
            raise ValueError('Frame table belongs to a different case configuration')
        add_snapshots(windows,snap)
    profile_rows=[]; profile_info=None
    v3=cfg.get('motion',{}).get('criteria')=='v3' and cfg['motion']['enabled']
    if v3:
        from diagnostics import motion_profiles
        profile_rows,profile_info=motion_profiles.aggregate(folder,cfg,data,layer,windows)
    flights_path=folder/'motion_flights.csv'
    use_flights=with_flights and flights_path.is_file() and cfg.get('motion',{}).get('event_mode')!='off'
    if use_flights:
        carry=sorted(folder.glob('motion_carry.rank*.csv')) if layer else []
        if layer and 'mpi_ranks' in layer[0]:
            ranks=range(int(max(r['mpi_ranks'] for r in layer)))
            for stem in ('motion_carry','motion_events'):
                if any(not (folder/f'{stem}.rank{i:06d}.csv').is_file() for i in ranks):
                    raise ValueError(f'Incomplete set of {stem} rank files')
        keys=contributing_flights(carry) if carry and v3 else None
        levels_by_flight=add_flights(windows,flights_path,cfg,collect_thresholds=bool(carry),keys=keys)
        del keys
        if layer and not carry:raise ValueError('Missing per-rank fixed-plane flight transport; restore motion_carry files')
        if carry:add_carry(windows,carry,levels_by_flight,layer,final_modes=v3,
                           by_origin=cfg.get('motion',{}).get('origin_model')=='evidence')
    for row in windows:
        if row['status']!='included':continue
        for prefix in ('','frame_'):
            total=row.get(prefix+'Q_layer')
            if total is None or abs(total)<=1e-12:continue
            for key in list(row):
                if not key.startswith(prefix+'Q_'):continue
                field=key[len(prefix):]
                if field.startswith(('Q_height_','Q_origin_','Q_final_','Q_air_')) or field in (
                    'Q_up','Q_down_or_level','Q_rest','Q_creep','Q_saltation','Q_bed_activity','Q_unknown_air','Q_short_flight','Q_supported'):
                    row['share_'+key]=row[key]/total
    pairs=pair_rows(windows,match_field,max_mismatch,max_target_error)
    by_event=defaultdict(list)
    for pair in pairs:
        if pair['kind']=='level':by_event[pair['event_id']].append(pair)
    for event in events:
        tested=by_event[event['event_id']]
        event.update(tested_levels=len(tested),paired_levels=sum(p['status']=='paired' for p in tested))
    if profile_rows:
        tags=('event_id','cycle','definition','kind','low','high')
        status={tuple(p[k] for k in tags):p['status'] for p in pairs}
        for row in profile_rows:row['pair_status']=status[tuple(row[k] for k in tags)]
    overview=overview_rows(pairs)
    wind_pairs=[]
    for cycle in cycles:
        for fraction in (.25,.5,.75):
            angle=math.asin(2*fraction-1)/(2*math.pi)
            record=dict(cycle=cycle['cycle'],wind_range_fraction=fraction,
                        target_ustar=cfg['ustar']+driver['amplitude']*(2*fraction-1))
            if pressure:
                record.pop('target_ustar')
                record['target_pressure_U']=driver['pressure_amplitude']*(2*fraction-1)
            for branch,phase in [('rising_wind',angle),('falling_wind',.5-angle)]:
                offset=(onset+phase*period-cycle['start_s'])/period%1
                if math.isclose(offset,1.,abs_tol=1e-12,rel_tol=0):offset=0.
                t=cycle['start_s']+offset*period
                if t<times[0] or t>times[-1]:continue
                i=max(1,bisect_left(times,t))
                alpha=(t-times[i-1])/(times[i]-times[i-1])
                record[branch+'_s']=t
                record[branch+'_Q']=q[i-1]+alpha*(q[i]-q[i-1])
            if 'rising_wind_Q' in record and 'falling_wind_Q' in record:
                record['Q_rising_minus_falling']=record['rising_wind_Q']-record['falling_wind_Q']
            wind_pairs.append(record)
    differences=defaultdict(list)
    wind_ids=defaultdict(set)
    for p in pairs:
        if p['status']!='paired':continue
        for metric,value in p.items():
            if metric.startswith('diff_'):
                group=(p['definition'],p['kind'],p['low'],p['high'],metric[5:])
                differences[group].append(value)
                wind_ids[group].add(p['cycle'])
    summary=[dict(definition=k[0],kind=k[1],low=k[2],high=k[3],metric=k[4],n_events=len(vals),n_cycles=len(wind_ids[k]),
                  median_rise_minus_fall=median(vals),mean_rise_minus_fall=sum(vals)/len(vals),
                  n_positive=sum(v>0 for v in vals),n_negative=sum(v<0 for v in vals))
             for k,vals in differences.items()]
    result=dict(status='analyzed' if cycles else 'insufficient_complete_cycles',source=str(folder.resolve()),
                seed=cfg['seed'],cutoff_m=cfg['saltation_zcut'],forcing_period_s=period,periodic_start_s=onset,
                pairing='continuous_Q_events_v6',event_count=len(events),max_target_relative_error=max_target_error,
                event_quality_counts=dict(Counter(e['quality'] for e in events)),
                point_window_status_counts=dict(Counter(w['status'] for w in windows if w['kind']=='level')),
                point_status_counts=dict(Counter(p['status'] for p in pairs if p['kind']=='level')),
                interval_count=sum(p['status']=='interval' for p in pairs),
                matching_field=match_field,layer_field='Q_salt_fixed',max_point_relative_mismatch=max_mismatch,
                rejected_levels=sum(p['kind']=='level' and p['status']!='paired' for p in pairs),
                overlapping_levels=sum(p['status']=='overlap' for p in pairs),
                paired_levels=sum(p['status']=='paired' and p['kind']=='level' for p in pairs),
                discarded_initial_cycles=discard,cycle_anchor=anchor,cycle_count=len(cycles),
                smoothing_samples=2*half+1,smoothing_s=(2*half+1)*width,definitions=defs,levels=levels,
                complete_pairs=sum(p['status']=='paired' for p in pairs),candidate_pairs=sum(p['kind']=='level' for p in pairs),
                layer_source='motion_layer.csv' if layer else None,snapshot_source=str(snapshots) if snapshots else None,
                flight_source=flights_path.name if use_flights else None,difference='rise minus fall',
                phase='positive harmonic lag means flux lags the imposed sine; peak_s is a separate waveform metric')
    if 'air_max_residual' in data[0]:
        result['air']=dict(solver='unsteady',forcing='prescribed top shear',
            sampling='end-of-window probes relative to '+(cfg.get('air_boundary','fixed h_air') if sheltered else 'moving h0'),
            phase='degrees wrapped to [-180,180] relative to imposed ustar sine',
            budget='Pa s per transport row. J_per_s and acceleration_stress are Pa')
    if pressure:
        result['air']['forcing']='steady top stress + pressure gradient'
        result['air']['phase']='lag vs external velocity perturbation B sin, acceleration leads it by 90 degrees'
        result['phase']='Q lag relative to B sin, not acceleration. Wind pairs use external velocity perturbation.'
    if upper:
        result['upper']=dict(**cfg['upper'],**upper_checks.summarize(data),
             phase_note='Q phase minus local velocity phase wrapped to [-180,180). Weak signals need replicate checks.',
             calibration_note='Clean air has a frozen initial floor. Differences include grain feedback and bed motion.')
        if 'pilot_request' in cfg:
            result['upper']['requested_clean_U_ref_A1_mps']=cfg['pilot_request']['target']
            result['upper']['actual_clean_relative_errors']=[r.get('clean_ref_relative_error') for r in cycles]
    successive={}
    for field in ('Q_mean','harmonic_amplitude','harmonic_lag_deg'):
        changes=[b[field]-a[field] for a,b in zip(cycles,cycles[1:])
                 if a.get(field) is not None and b.get(field) is not None]
        if field=='harmonic_lag_deg':changes=[(v+180)%360-180 for v in changes]
        if changes:successive[field]=dict(n=len(changes),median_absolute_change=median(map(abs,changes)),last_change=changes[-1])
    if profile_info:
        result['motion_profile']=profile_info
        result['motion_settings']=cfg['motion']
    result['successive_cycle_changes']=successive
    result['cycle_repeatability']=cycle_repeatability(cycles,cycle_tolerances)
    if layer:
        result['closure']=dict(windows=len(layer),max_abs_momentum_residual=max(abs(r['momentum_residual']) for r in layer),
                               max_abs_exchange_residual=max(abs(r['exchange_residual']) for r in layer),
                               units='kg/(m s)',cutoff_m=cfg['saltation_zcut'])
    out=Path(out);out.mkdir(parents=True,exist_ok=True)
    with TemporaryDirectory(dir=out) as tmp:
        tmp=Path(tmp)
        if upper:write_table(tmp/'wind_cycles.csv',list(wind_cycles(data,edges,cfg)),['cycle','start_s','end_s'])
        write_table(tmp/'branch_origin_bounds.csv',list(origin_bounds(pairs)),
                    ['cycle','definition','kind','low','high','origin','diff_min','diff_max','direction'])
        write_table(tmp/'branch_profiles.csv',profile_rows,['cycle','definition','kind','low','high','branch','pair_status','bin'])
        write_table(tmp/'branch_events.csv',events,['event_id','cycle','left_s','peak_s','right_s','quality'])
        write_table(tmp/'branch_cycles.csv',cycles,['cycle','start_s','end_s','peak_quality'])
        write_table(tmp/'branch_windows.csv',windows,['cycle','definition','kind','low','high','branch','status'])
        write_table(tmp/'branch_pairs.csv',pairs,['cycle','definition','kind','low','high','status'])
        write_table(tmp/'branch_overview.csv',overview,['周期','口径','比较类型','相对下限','相对上限','配对状态'],encoding='utf-8-sig')
        write_table(tmp/'branch_wind_pairs.csv',wind_pairs,['cycle','wind_range_fraction','target_pressure_U' if pressure else 'target_ustar'])
        write_table(tmp/'branch_summary.csv',summary,['definition','kind','low','high','metric','n_events'])
        (tmp/'branch_analysis.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n',encoding='utf-8')
        for name in ('branch_events.csv','branch_origin_bounds.csv','branch_profiles.csv','branch_cycles.csv','branch_windows.csv','branch_pairs.csv','branch_overview.csv',
                     'branch_wind_pairs.csv','branch_summary.csv','branch_analysis.json'):
            (tmp/name).replace(out/name)
        if upper:(tmp/'wind_cycles.csv').replace(out/'wind_cycles.csv')
    return result


def cycle_repeatability(cycles,tolerances):
    for previous,current in zip(cycles,cycles[1:]):
        changes=[]
        for field in ('Q_mean','harmonic_amplitude','harmonic_lag_deg'):
            a,b=previous.get(field),current.get(field)
            change=None
            if a is not None and b is not None:
                if field=='harmonic_lag_deg':
                    change=(b-a+180)%360-180
                elif max(abs(a),abs(b))>1e-14:
                    change=(b-a)/max(abs(a),abs(b))
            column='harmonic_lag_change_deg' if field=='harmonic_lag_deg' else field+'_relative_change'
            current[column]=change
            changes.append(change)
        if tolerances is not None and all(v is not None for v in changes):
            current['within_cycle_tolerances']=all(abs(v)<=limit for v,limit in zip(changes,tolerances))
    recent=[row.get('within_cycle_tolerances') for row in cycles[-3:]]
    if tolerances is None:status='tolerances_unset'
    elif len(recent)<3 or any(v is None for v in recent):status='insufficient_comparable_cycles'
    else:status='within_tolerances' if all(recent) else 'outside_tolerances'
    return dict(status=status,required_successive_pairs=3,tolerances=tolerances)


def origin_bounds(pairs):
    """Sharp count-share bounds conditional on leaving all other labels unchanged."""
    for p in pairs:
        if p['status']!='paired' or p['kind']!='level':continue
        if not all(p.get(side+'_n_launch_resolved',0)>0 for side in ('rise','fall')):continue
        for name in ('splash_candidate','indirect_candidate','rebound','aerodynamic_candidate','mixed_candidate'):
            row={k:p[k] for k in ('cycle','definition','kind','low','high')}
            row['event_id']=p.get('event_id')
            row['origin']=name
            for side in ('rise','fall'):
                n=p[side+'_n_launch_resolved'];k=p[side+'_n_launch_'+name];u=p[side+'_n_launch_unknown']
                row.update({side+'_n':n,side+'_labeled':k,side+'_unknown':u,
                            side+'_min':k/n,side+'_max':(k+u)/n})
            lo=row['rise_min']-row['fall_max'];hi=row['rise_max']-row['fall_min']
            row.update(diff_min=lo,diff_max=hi,
                       direction='rise_higher' if lo>0 else 'fall_higher' if hi<0 else 'undetermined')
            yield row


def overview_rows(pairs):
    rows=[]
    for pair in pairs:
        row={'输沙事件':pair.get('event_id'),'周期':pair['cycle'],'口径':'谷峰范围' if pair['definition']=='range' else '峰值比例',
             '比较类型':'同通量点' if pair['kind']=='level' else '通量区间',
             '相对下限':pair['low'],'相对上限':pair['high'],'配对状态':pair['status']}
        row['配对依据']=pair['matching_field']
        row['目标通量_g每米每秒']=1000*pair['target_Q'] if pair.get('target_Q') is not None else None
        row['峰值质量']=pair['peak_quality']
        row['窗口通量相对偏差']=pair.get('relative_mismatch')
        for side,cn in [('rise','增长'),('fall','衰减')]:
            def metric(name):return pair.get(side+'_'+name)
            q=metric('Q')
            if metric('h0') is not None:
                row[cn+'侧平均床高_mm']=metric('h0')*1000
                row[cn+'侧平均暴露数']=metric('N_exposed')
            if metric('h_air') is not None:
                row[cn+'侧空气下边界_mm']=metric('h_air')*1000
                row[cn+'侧半体积分数床高_mm']=metric('h0_half_bulk')*1000
                row[cn+'侧梯度床高_mm']=metric('h0_gradient')*1000
                row[cn+'侧床内参考可靠窗口占比']=metric('bulk_reliable')
                row[cn+'侧平均遮挡率']=metric('blocked_fraction')
                row[cn+'侧平均有效受风数']=metric('N_effective')
                row[cn+'侧有效受风面积_mm2']=metric('A_effective_m2')*1e6
            if metric('air_J_pressure_per_s') is not None:
                for key,label in [('air_J_pressure_per_s','压力梯度等效应力_Pa'),('air_pressure_U','外部速度扰动_m_s'),
                    ('air_dpdx','压力梯度_Pa_m'),('max_joint_residual','联合收支最大残差_Pa_s')]:
                    row[cn+'侧'+label]=metric(key)
            if metric('air_U_ref') is not None:
                for key,label in [('air_U_ref','参考风速_m_s'),('clean_U_ref','无沙参考风速_m_s'),
                                  ('air_U_5d','近床5d风速_m_s'),('air_tau_wall','床面空气应力_Pa'),
                                  ('air_tau_top','顶部瞬时应力均值_Pa'),('air_acceleration_stress','空气动量变化率_Pa'),
                                  ('air_J_grains_per_s','颗粒拖曳应力_Pa'),('N_top_reflect','顶壁反射次数')]:
                    row[cn+'侧'+label]=metric(key)
            if metric('h_air_force') is not None:
                row[cn+'侧施力边界_mm']=metric('h_air_force')*1000
                row[cn+'侧边界净位移_d']=metric('air_displacement_d')
                row[cn+'侧低可靠度更新数']=metric('air_weak_updates')
                row[cn+'侧边界动量交换_Pa']=metric('air_J_remap_per_s')
            row[cn+'侧交点_s']=metric('cross_s')
            row[cn+'侧筛选']=pair[side+'_status']
            row[cn+'侧外部风相位']=metric('cross_phase')
            row[cn+'侧目标相对误差']=metric('target_rel_error')
            row[cn+'侧平均起跳角_deg']=metric('mean_launch_angle_deg')
            row[cn+'侧有效角度数']=metric('n_launch_angles')
            row[cn+'侧平均跳高_m']=metric('mean_rise_m')
            row[cn+'侧平均飞行时间_s']=metric('mean_flight_s')
            row[cn+'侧平均入射顺风速度_m每秒']=metric('mean_prehit_vx')
            row[cn+'侧时长_s']=metric('duration_s')
            row[cn+'侧配对通量_g每米每秒']=1000*metric('match_Q') if metric('match_Q') is not None else None
            row[cn+'侧截断比例']=metric('clip_fraction')
            row[cn+'侧固定层通量_g每米每秒']=1000*q if q is not None else None
            for field in ('H50','H90'):
                if metric(field+'_m') is not None:
                    row[cn+'侧'+field+'_mm']=1000*metric(field+'_m')
            row[cn+'侧全床蠕移通量_g每米每秒']=1000*metric('all_Q_creep') if metric('all_Q_creep') is not None else None
            row[cn+'侧固定层完整跃移通量占比']=metric('share_Q_final_saltation')
            if metric('launch_unknown_fraction') is not None:
                row[cn+'侧床粒完整起跳次数']=metric('n_launch_resolved')
                row[cn+'侧床粒起跳来源未知次数占比']=metric('launch_unknown_fraction')
            if metric('resolved_unknown_fraction') is not None:
                row[cn+'侧完整飞行中来源未知净通量占比']=metric('resolved_unknown_fraction')
            row[cn+'侧平均粒数']=metric('N_layer')
            row[cn+'侧平均顺风速度_m每秒']=metric('V')
            row[cn+'侧摩阻风速_m每秒']=metric('ustar')
        rows.append(row)
    return rows


def pair_rows(windows,match_field='Q_all',max_mismatch=.02,max_target_error=.02):
    grouped=defaultdict(dict)
    keys=('cycle','definition','kind','low','high')
    if windows and 'event_id' in windows[0]:keys=('event_id',)+keys
    for r in windows:grouped[tuple(r[k] for k in keys)][r['branch']]=r
    pairs=[]
    skip=set(keys)|{'start_step','end_step','status','branch','peak_quality','target_Q','exact_start_s','exact_end_s','n_transport'}
    for key,branches in grouped.items():
        rise,fall=branches['rise'],branches['fall']
        valid=rise['status']==fall['status']=='included'
        p=dict(zip(keys,key),status='paired' if valid else 'unpaired',rise_status=rise['status'],fall_status=fall['status'],
               peak_quality=rise['peak_quality'],target_Q=rise['target_Q'])
        p['matching_field']=match_field
        if valid:
            x,y=rise['match_Q'],fall['match_Q']
            p['relative_mismatch']=2*abs(x-y)/max(abs(x)+abs(y),1e-30)
            if p['kind']=='level':
                if rise['end_step']>fall['start_step']:p['status']='overlap'
                elif p['relative_mismatch']>max_mismatch:p['status']='mismatch'
                elif min(x,y)<=0:p['status']='nonpositive'
                elif max(abs(x-p['target_Q']),abs(y-p['target_Q']))>max_target_error*abs(p['target_Q']):
                    p['status']='off_target'
                valid=p['status']=='paired'
            else:
                p['status']='interval'
                p['within_point_tolerance']=p['relative_mismatch']<=max_mismatch
                valid=False
        for field in dict.fromkeys((*rise, *fall)):
            if field in skip:continue
            u,v=rise.get(field),fall.get(field)
            if u is not None:p['rise_'+field]=u
            if v is not None:p['fall_'+field]=v
            if valid and u is not None and v is not None and field not in (
                    'cross_s','start_s','end_s','cross_wind_cycle','event_peak_s','cross_phase','crossing_count'):
                p['diff_'+field]=u-v
        pairs.append(p)
    return pairs


def add_snapshots(windows,path):
    frames=list(read_rows(path,frame_cohorts=True))
    times=[r['time'] for r in frames]
    for w in windows:
        if w['status']!='included':continue
        a,b=bisect_right(times,w['start_s']),bisect_right(times,w['end_s'])
        w['n_frames']=b-a
        if a==b:continue
        w['frame_start_s'],w['frame_end_s']=times[a],times[b-1]
        for name in frames[a]:
            if name.startswith('Q_') or name in ('N_layer','M_layer'):
                w['frame_'+name]=sum(row[name] for row in frames[a:b])/(b-a)
        if w['frame_M_layer']>0:w['frame_V']=w['frame_Q_layer']/w['frame_M_layer']
        if 'air_flux_by_takeoff_step' in frames[a]:
            carried=launched=0.
            for frame in frames[a:b]:
                for born,q in frame['air_flux_by_takeoff_step']:
                    if born<=w['start_step']:carried+=q
                    else:launched+=q
            w['frame_Q_air_carried_in']=carried/(b-a)
            w['frame_Q_air_new']=launched/(b-a)
            check_air_cohorts(w,'frame_')
        # Endpoint bookkeeping covers only transitions whose two frames are inside this window.
        if b-a>=2:
            for name in ('delta_stay','delta_enter','delta_leave','n_in','n_out'):
                w['frame_'+name]=sum(row[name] for row in frames[a+1:b])


def resolved_flights(path):
    with path.open('rb') as stream:
        col={k:i for i,k in enumerate(stream.readline().decode('utf-8-sig').strip().split(','))}
        mode=col['mode']
        for line in stream:
            if line.split(b',',mode+1)[mode] not in (b'saltation',b'short_hop'):continue
            f=line.rstrip().split(b',')
            if f[col['complete']]==b'True' and f[col['left_censored']]==b'False':yield col,f


def threshold_record(result,col,f):
    height=float(f[col['rise_over_d']])
    if height>=.5:
        key=int(f[col['id']]),int(f[col['takeoff_step']])
        result[key]=(1+int(height>=1)+int(height>=2),int(f[col['end_step']]))


def flight_thresholds(path):
    result={}
    for col,f in resolved_flights(path):threshold_record(result,col,f)
    return result


def check_air_cohorts(window,prefix=''):
    if prefix+'Q_supported' in window:
        total=sum(window[prefix+name] for name in ('Q_air_carried_in','Q_air_new','Q_supported'))
        if not math.isclose(total,window[prefix+'Q_layer'],rel_tol=2e-9,abs_tol=1e-12):
            raise ValueError('Airborne takeoff cohorts and supported flux do not close')


def contributing_flights(paths):
    # Keep only flights with actual fixed-plane transport. Millions of below-bed
    # detachments in the event table need no dictionary entry.
    keys=set()
    for path in paths:
        with path.open(newline='') as stream:
            for r in csv.DictReader(stream):keys.add((int(r['id']),int(r['takeoff_step'])))
    return keys


def add_carry(windows,paths,flights,layer,final_modes=False,by_origin=False):
    # A column contains Q integrated only while this flight actually transports above zcut.
    sums=defaultdict(lambda:[0.]*(6+len(ORIGINS)))
    def records(path):
        previous=-1;last_record=-1
        with path.open(newline='') as stream:
            for row in csv.DictReader(stream):
                step=int(row['window_end_step'])
                value=float(row['Q_time'])
                if step<previous or not math.isfinite(value):raise ValueError(f'{path}: invalid fixed-plane flight record')
                if 'record_step' in row:
                    stamp=int(row['record_step'])
                    if not last_record<=stamp<=step:raise ValueError(f'{path}: out-of-order flight contribution')
                    last_record=stamp
                previous=step
                yield step,(int(row['id']),int(row['takeoff_step'])),value
    steps=[r['step'] for r in layer]
    coverage=defaultdict(list)
    for w in windows:
        if w['status']!='included':continue
        w['Q_air_carried_in']=w['Q_air_new']=0.
        a,b=bisect_right(steps,w['start_step']),bisect_right(steps,w['end_step'])
        for step in steps[a:b]:coverage[step].append(w)
    allowed=set(steps);seen=set();previous=None
    for step,key,value in heapq.merge(*(records(p) for p in paths),key=lambda r:r[0]):
        if step!=previous:seen.clear();previous=step
        if key in seen:raise ValueError('Duplicate flight in a fixed-plane window; check checkpoint history')
        seen.add(key)
        if step>steps[-1]:continue  # Last, partially written window belongs to the next continuation.
        if step not in allowed:raise ValueError('Unmatched fixed-plane window')
        for w in coverage.get(step,()):
            field='Q_air_carried_in' if key[1]<=w['start_step'] else 'Q_air_new'
            w[field]+=value
        item=flights.get(key)
        level=item[0] if item else 0
        if final_modes:
            # 3=saltation, 4=resolved short hop, 5=censored/micro/unresolved.
            if key[1]>step:raise ValueError('Transport cannot precede flight')
            if item and item[1]<=step-(steps[1]-steps[0] if len(steps)>1 else steps[0]):
                raise ValueError('Flight ends before its reported transport window')
            sums[step][item[2] if item else 5]+=value
            if by_origin and item:sums[step][6+item[3]]+=value
        for i in range(level):sums[step][i]+=value
    for w in windows:
        if w['status']!='included':continue
        a,b=bisect_right(steps,w['start_step']),bisect_right(steps,w['end_step'])
        for field in ('Q_air_carried_in','Q_air_new'):w[field]/=w['duration_s']
        check_air_cohorts(w)
        for i,label in enumerate(('0p5d','1d','2d')):
            w['Q_final_hop_'+label]=sum(sums[step][i] for step in steps[a:b])/w['duration_s']


        if final_modes:
            for i,label in enumerate(('saltation','short_hop','unassigned'),3):
                w['Q_final_'+label]=sum(sums[step][i] for step in steps[a:b])/w['duration_s']
            traced=sum(w['Q_final_'+k] for k in ('saltation','short_hop','unassigned'))
            if not math.isclose(traced+w['Q_supported'],w['Q_layer'],rel_tol=2e-9,abs_tol=1e-12):
                raise ValueError('Retrospective flight partition does not close')
            if by_origin:
                resolved=w['Q_final_saltation']+w['Q_final_short_hop']
                for i,name in enumerate(ORIGINS,6):
                    w['Q_final_origin_'+name]=sum(sums[step][i] for step in steps[a:b])/w['duration_s']
                if not math.isclose(sum(w['Q_final_origin_'+k] for k in ORIGINS),resolved,rel_tol=2e-9,abs_tol=1e-12):
                    raise ValueError('Final origin partition does not close')
                w['resolved_unknown_fraction']=w['Q_final_origin_unknown']/resolved if abs(resolved)>1.e-12 else None


def add_flights(windows,path,cfg,collect_thresholds=False,keys=None):
    evidence=cfg.get('motion',{}).get('origin_model')=='evidence'
    stride=cfg.get('output_steps',1000)
    unknown=('short_history','insufficient_evidence','conflicting_impacts')
    work=('pre_duration_s','pre_W_drag_J','pre_W_contact_J','pre_W_gravity_J',
          'pre_J_drag_x','pre_J_drag_z','pre_J_contact_x','pre_J_contact_z')
    used=[w for w in windows if w['status']=='included']
    index=defaultdict(list)
    for w in used:
        for k in range(w['start_step']//stride,(w['end_step']-1)//stride+1):index[k].append(w)
        if evidence:
            w.update(n_launch_resolved=0,n_launch_budget=0)
            for name in ORIGINS:w['n_launch_'+name]=0
            for name in unknown:w['n_unknown_'+name]=0
            for name in work:w['sum_'+name]=0.
        for k in ('n_bed_launch','n_bed_land','n_type3_launch',*('n_origin_'+s for s in ORIGINS),
                  'n_hop_ge_0p5d','n_hop_ge_1d','n_hop_ge_2d','n_launch_angles','n_prehit','n_rebound_vx'):
            w[k]=0
        for k in ('launch_vz','rise_m','flight_s','dx_m','launch_angle_deg','prehit_vx','rebound_vx'):
            w['sum_'+k]=0.
    def hits(step):
        for w in index.get((step-1)//stride,()):
            if w['start_step']<step<=w['end_step']:yield w
    thresholds={}
    for col,f in resolved_flights(path):
        if collect_thresholds:
            if keys is None:threshold_record(thresholds,col,f)
            else:
                key=(int(f[col['id']]),int(f[col['takeoff_step']]))
                if key in keys:
                    h=float(f[col['rise_over_d']])
                    thresholds[key]=(sum(h>=a for a in (.5,1.,2.)),int(f[col['end_step']]),
                                     3 if f[col['mode']]==b'saltation' else 4,
                                       ORIGINS.index(f[col['origin']].decode('ascii')))
        start,end=int(f[col['takeoff_step']]),int(f[col['end_step']])
        if f[col['type']]==b'3':
            for w in hits(start):w['n_type3_launch']+=1
            continue
        if f[col['type']]!=b'2':continue
        if evidence:
            for w in hits(start):
                label=f[col['origin']].decode('ascii')
                w['n_launch_resolved']+=1;w['n_launch_'+label]+=1
                if label=='unknown':
                    why=f[col['origin_reason']].decode('ascii')
                    if why not in unknown:raise ValueError('Unknown reason incompatible with a resolved launch')
                    w['n_unknown_'+why]+=1
                if int(f[col['pre_steps']])>0:
                    w['n_launch_budget']+=1
                    for k in work:w['sum_'+k]+=float(f[col[k]])
        for w in hits(end):
            w['n_bed_land']+=1
            if 'prehit_vx_m_s' in col and f[col['prehit_vx_m_s']]:
                w['sum_prehit_vx']+=float(f[col['prehit_vx_m_s']]);w['n_prehit']+=1
        for w in hits(start):
            origin=f[col['origin']].decode('ascii')
            w['n_bed_launch']+=1;w['n_origin_'+origin]+=1
            for key,field in (('launch_vz','launch_vz_m_s'),('rise_m','rise_m'),('flight_s','flight_s'),('dx_m','dx_m')):
                w['sum_'+key]+=float(f[col[field]])
            height=float(f[col['rise_over_d']])
            for n,label in ((.5,'0p5d'),(1.,'1d'),(2.,'2d')):w['n_hop_ge_'+label]+=int(height>=n)
            if 'launch_angle_deg' in col and f[col['launch_angle_deg']]:
                w['sum_launch_angle_deg']+=float(f[col['launch_angle_deg']]);w['n_launch_angles']+=1
            if origin=='rebound' and 'launch_vx_m_s' in col and f[col['launch_vx_m_s']]:
                w['sum_rebound_vx']+=float(f[col['launch_vx_m_s']]);w['n_rebound_vx']+=1
    for w in used:
        for k in ('launch_vz','rise_m','flight_s','dx_m','launch_angle_deg','prehit_vx','rebound_vx'):
            denom=w[{'launch_angle_deg':'n_launch_angles','prehit_vx':'n_prehit','rebound_vx':'n_rebound_vx'}.get(k,'n_bed_launch')]
            total=w.pop('sum_'+k);w['mean_'+k]=total/denom if denom else None
        for k in ('n_bed_launch','n_bed_land'):w[k+'_per_m2_s']=w[k]/(cfg['Lx']*cfg['Ly']*w['duration_s'])
    if evidence:
        for w in windows:
            if w['status']!='included':continue
            n=w['n_launch_resolved'];m=w['n_launch_budget']
            w['launch_unknown_fraction']=w['n_launch_unknown']/n if n else None
            if sum(w['n_launch_'+name] for name in ORIGINS)!=n or sum(w['n_unknown_'+name] for name in unknown)!=w['n_launch_unknown']:
                raise ValueError('Launch attribution counts do not close')
            for k in work:
                total=w.pop('sum_'+k)
                w['mean_'+k]=total/m if m else None
    return thresholds


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('case',type=Path);p.add_argument('--out',type=Path)
    p.add_argument('--discard-cycles',type=int,default=1)
    p.add_argument('--definition',choices=('both','range','peak'),default='both')
    p.add_argument('--cycle-anchor',choices=('onset','trough'),default='trough')
    p.add_argument('--match-flux',choices=('all','fixed'),default='all')
    p.add_argument('--max-mismatch',type=float,default=.02,help='maximum symmetric mismatch for point pairs, default 0.02')
    p.add_argument('--max-target-error',type=float,default=.02,help='each point window must also match the target Q')
    p.add_argument('--smooth-s',type=float)
    p.add_argument('--cycle-tolerances',type=float,nargs=3,metavar=('MEAN_REL','AMPLITUDE_REL','PHASE_DEG'),
                   help='screen the last three complete-cycle transitions using the supplied tolerances')
    p.add_argument('--levels',nargs='+',type=float,default=DEFAULT_LEVELS)
    p.add_argument('--skip-flights',action='store_true')
    p.add_argument('--snapshots',type=Path,help='small fixed-plane frame table from extract_branch_frames.py for archived runs')
    a=p.parse_args()
    try:
        print(json.dumps(analyze(a.case,a.out or a.case/'branch_analysis',a.discard_cycles,a.definition,
                                 a.smooth_s,a.levels,a.cycle_anchor,not a.skip_flights,a.snapshots,a.cycle_tolerances,a.match_flux,a.max_mismatch,a.max_target_error),indent=2))
    except (ValueError,KeyError,OSError) as exc:p.exit(1,f'Branch analysis failed: {exc}\n')
