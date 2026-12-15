"""Stream the step-averaged profile without loading particle trajectories into RAM."""
import csv
import math
from collections import defaultdict

STATES=('Q_rest','Q_creep','Q_short_flight','Q_saltation','Q_unknown_air','Q_bed_activity')
SLIP=('Q_low_slip','Q_high_slip','Q_mixed_slip','Q_no_slip_data')
COUNTS=('N_supported','N_geometric','N_gap_candidate','N_window_ready')
METRICS=('N','M','Q','Q_pos','Q_up','Q_down','MVZ','E_trans','E_rot')+STATES+SLIP+('Q_pending',)+COUNTS
EDGES=(-1.5,-1,0,.5,1,2,3,5,10,20,40,60,100)

def close(x,y,where):
    if not math.isclose(x,y,rel_tol=3e-8,abs_tol=1e-11):
        raise ValueError(f'motion_profile.csv: {where}, {x} versus {y}')

def heights(profile,cutoff,fraction):
    """Forward flux only. Estimate within the containing bin; also report its limits."""
    total=sum(r['Q_pos'] for r in profile if r['z_lo_m']>=cutoff-1.e-12)
    if total<=1.e-14:return (None,None,None)
    target=total*fraction
    for r in profile:
        if r['z_lo_m']<cutoff-1.e-12:continue
        q=r['Q_pos']
        if target<=q and q>0:
            lo=max(0.,r['z_lo_m']-cutoff);hi=r['z_hi_m']-cutoff
            return lo+(hi-lo)*target/q,lo,hi
        target-=q
    raise ValueError('Invalid forward flux distribution')

def aggregate(folder,cfg,data,layer,windows):
    if not layer:raise ValueError('Layer statistics required with motion v3')
    if len(data)!=len(layer) or not data:raise ValueError('Mismatched profile, layer and transport windows')
    if tuple(cfg['motion']['profile_edges_dm'])!=EDGES:raise ValueError('Profile edges differ')
    d=cfg['dm'];cut=cfg['saltation_zcut'];ref=cut-.5*d
    edges=[0.]+[min(cfg['Lz'],max(0.,ref+v*d)) for v in EDGES]+[cfg['Lz']]
    bins=len(edges)-1
    nmobile=cfg['N_mobile']+cfg['n_impactors']
    step_size=cfg['output_steps']
    lookup=defaultdict(list)
    included=[w for w in windows if w['status']=='included']
    totals=[]
    for i,w in enumerate(included):
        if w['n_transport']<=0 or w['end_step']-w['start_step']!=w['n_transport']*step_size:
            raise ValueError('Inconsistent branch window width')
        totals.append([[0.]*len(METRICS) for _ in range(bins)])
        for end in range(w['start_step']+step_size,w['end_step']+1,step_size):lookup[end].append(i)
    worst=0.;num=0
    whole=[0.]*len(METRICS)
    with (folder/'motion_profile.csv').open(newline='') as f:
        reader=csv.reader(f)
        if tuple(next(reader,()))!=('step','time','bin','z_lo_m','z_hi_m')+METRICS:
            raise ValueError('Profile header mismatch')
        for obs,plane in zip(data,layer):
            step=obs['step']; rows=[]
            if step!=plane['step'] or step!=(num+1)*step_size:raise ValueError('Misaligned profile window')
            for j in range(bins):
                row=next(reader,None)
                if not row or len(row)!=len(METRICS)+5 or int(row[0])!=step or int(row[2])!=j:
                    raise ValueError(f'Incomplete or duplicate profile at step {step}, bin {j}')
                close(float(row[1]),obs['time'],'time')
                close(float(row[3]),edges[j],'lower edge');close(float(row[4]),edges[j+1],'upper edge')
                values=list(map(float,row[5:]))
                if not all(map(math.isfinite,values)):raise ValueError('Nonfinite profile')
                r=dict(zip(METRICS,values));rows.append(r)
                if (min(r['N'],r['M'],r['Q_pos'],r['E_rot'],r['E_trans'])<0 or
                    r['Q_pos']<r['Q']-1.e-11 or any(not 0<=r[k]<=r['N']+1.e-9 for k in COUNTS)
                    or r['N_supported']>r['N_geometric']+1.e-9):
                    raise ValueError(f'Invalid count, mass, energy or forward flux at step {step}')
                close(sum(r[k] for k in STATES),r['Q'],'six-state partition')
                close(r['Q_up']+r['Q_down'],r['Q'],'vertical direction')
                close(sum(r[k] for k in SLIP),r['Q_creep'],'creep slip partition')
                if edges[j]==edges[j+1]:close(r['N'],0.,'zero-thickness bin')
                for k,v in enumerate(values):whole[k]+=v
                for i in lookup.get(step,()):
                    bucket=totals[i][j]
                    for k,v in enumerate(values):bucket[k]+=v
            close(sum(r['N'] for r in rows),nmobile,'all grains')
            all_q=sum(r['Q'] for r in rows)
            close(all_q,obs['Q_all'],'all flux')
            worst=max(worst,abs(all_q-obs['Q_all']))
            above=rows[4:]
            for key,target in [('Q','Q_layer'),('N','N_layer'),('M','M_layer')]+[(k,k) for k in STATES]:
                close(sum(r[key] for r in above),plane[target],target)
            num+=1
        if next(reader,None) is not None:raise ValueError('Extra profile windows')
    results=[]
    for w,arr in zip(included,totals):
        profile=[]
        for j,values in enumerate(arr):
            row={key:w[key] for key in ('cycle','definition','kind','low','high','branch','start_s','end_s')}
            if 'event_id' in w:row['event_id']=w['event_id']
            row.update(bin=j,z_lo_m=edges[j],z_hi_m=edges[j+1],
                       lower_dm=(edges[j]-ref)/d,upper_dm=(edges[j+1]-ref)/d)
            row.update({k:v/w['n_transport'] for k,v in zip(METRICS,values)})
            dz=edges[j+1]-edges[j]
            row.update(q_kg_m2_s=row['Q']/dz if dz>0 else None,
                       C_kg_m3=row['M']/dz if dz>0 else None,
                       Vx_m_s=row['Q']/row['M'] if row['M'] else None,
                       Vz_m_s=row['MVZ']/row['M'] if row['M'] else None)
            profile.append(row)
        # Hold each Q-matched time interval fixed while varying the measurement plane.
        for label,first in (('0d',3),('0p5d',4),('1d',5),('2d',6)):
            for k in ('Q','M','N','Q_creep','Q_saltation','Q_unknown_air'):
                w[k+'_above_'+label]=sum(r[k] for r in profile[first:])
        for level in (50,90):
            for suffix,value in zip(('_m','_bin_lo_m','_bin_hi_m'),heights(profile,cut,level/100)):
                w['H'+str(level)+suffix]=value
        for k in STATES+SLIP+COUNTS+('Q_pending',):
            w['all_'+k]=sum(r[k] for r in profile)
        if 'Q_all' in w:close(sum(r['Q'] for r in profile),w['Q_all'],'branch total')
        if 'Q_layer' in w:close(w['Q_above_0p5d'],w['Q_layer'],'branch fixed cutoff')
        results.extend(profile)
    return results,dict(windows=num,bins=bins,reference_m=ref,cutoff_m=cut,max_abs_Q_all_error=worst,
                        whole_run_means=dict(zip(METRICS,[v/num for v in whole])),
                        heights='forward flux above fixed cutoff, linear within bin; bounds supplied')
