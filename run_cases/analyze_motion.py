#!/usr/bin/env python3
"""合并 MPI 运动事件，输出完整/截断飞行及运动状态汇总；仅依赖标准库。

诊断证据来自 aeolian/motion 每时间步的接触检查，不从稀疏位置反推碰撞。
使用流式多路归并，内存只随同时在飞颗粒数与 MPI 进程数增长。
"""
import argparse
from collections import Counter
import csv
import heapq
import json
import math
import struct
from pathlib import Path

ORIGINS={0:'unknown',1:'splash_candidate',2:'rebound',3:'aerodynamic_candidate',4:'injected',5:'indirect_candidate',6:'mixed_candidate'}
REASONS=('initial_history_missing','initial_injection','low_launch_speed','short_history',
         'insufficient_evidence','conflicting_impacts','recent_downward_landing','direct_impact',
         'two_contact_path','positive_drag_work','wind_and_collision')
GRADES=('unresolved','partial','candidate','observed')
EVIDENCE=('origin_flags','reason_code','grade_code','pre_steps','pre_supported_steps','chain_depth',
          'root_id','root_step','parent_id','transfer_step','normal_N','approach_m_s','arrival_vz_m_s',
          'pre_J_drag_x','pre_J_drag_y','pre_J_drag_z','pre_J_contact_x','pre_J_contact_y','pre_J_contact_z',
          'pre_W_drag_J','pre_W_contact_J','pre_W_gravity_J','pre_R_px','pre_R_py','pre_R_pz','pre_R_energy_J')
EXTRA=list(EVIDENCE)+['origin_reason','evidence_grade','pre_duration_s','evidence_rebound',
                      'evidence_direct','evidence_indirect','evidence_wind']

def validate_evidence(row):
    for k in EVIDENCE[:10]:
        if not float(row[k]).is_integer() or row[k]<0:raise ValueError('invalid evidence index '+k)
        row[k]=int(row[k])
    reason=row['reason_code'];grade=row['grade_code'];flags=row['origin_flags']
    if reason>=len(REASONS) or grade>=len(GRADES) or flags>15:
        raise ValueError('invalid evidence code')
    if (row['origin'],grade)!=((0,0),(4,3),(0,0),(0,0),(0,0),(0,0),(2,2),(1,2),(5,1),(3,2),(6,1))[reason]:
        raise ValueError('origin, grade and reason disagree')
    if row['pre_supported_steps']>row['pre_steps'] or row['pre_steps']>row['takeoff_step']:
        raise ValueError('invalid launch observation length')
    depth=row['chain_depth']
    if depth!=(1 if flags&2 else 2 if flags&4 else 0):raise ValueError('invalid impact depth')
    if depth:
        root,parent=row['root_id'],row['parent_id']
        if not (0<row['root_step']<=row['transfer_step']<=row['takeoff_step'] and
                min(root,parent)>0 and row['id'] not in (root,parent) and row['normal_N']>0
                and row['approach_m_s']>0 and (depth==1)==(root==parent)
                and (depth==1)==(row['root_step']==row['transfer_step'])):
            raise ValueError('invalid impact path')
    elif any(row[k] for k in EVIDENCE[6:12]):raise ValueError('orphan impact record')
    if reason>=5:
        expected=(5 if flags&1 and flags&6 else 10 if flags&8 and flags&7 else
                  6 if flags&1 else 7 if flags&2 else 8 if flags&4 else 9 if flags&8 else None)
        if reason!=expected:raise ValueError('evidence flags disagree with attribution')

EVENTS={'initial_airborne','takeoff','flight_sample','landing'}
COMPACT_EVENTS={'complete_flight','open_flight'}
FIELDS=['id','type','takeoff_step','end_step','complete','left_censored','mode','origin',
        'launch_vz_m_s','flight_s','rise_m','rise_over_d','dx_m','dy_m',
        'impact_step','partner_id','drag_work_J']
EVENT_FIELDS={'step','time','event','id','type','takeoff_step','origin','launch_vz',
              'flight_s','rise_m','dx_m','dy_m','impact_step','partner_id','drag_work_J'}
KINEMATICS={'launch_vx','launch_vy','launch_z','left_censored','prior_landing_step','bed_hit_step',
            'bed_hit_id','prehit_vx','prehit_vy','prehit_vz','end_vx','end_vy','end_vz'}
FLIGHT_KINEMATICS=['launch_vx_m_s','launch_vy_m_s','launch_z_m','launch_angle_deg','prior_landing_step',
                   'bed_hit_step','bed_hit_id','prehit_vx_m_s','prehit_vy_m_s','prehit_vz_m_s',
                   'landing_vx_m_s','landing_vy_m_s','landing_vz_m_s']

def event_rows(path,extended=False,compact=False,evidence=False):
    """拒绝回退的时间步、损坏行和非有限数；不静默修复错误续算。"""
    previous=-1
    with path.open(newline='') as stream:
        reader=csv.DictReader(stream)
        expected=(EVENT_FIELDS|KINEMATICS if extended else EVENT_FIELDS)
        if evidence:expected=expected|set(EVIDENCE)
        if set(reader.fieldnames or [])!=expected or len(reader.fieldnames)!=len(expected):
            raise ValueError(f'{path}: unexpected motion event header')
        for line,row in enumerate(reader,2):
            try:
                kind=row['event']
                if kind not in (COMPACT_EVENTS if compact else EVENTS):raise ValueError('unexpected event kind for recording mode')
                data={k:float(v) for k,v in row.items() if k!='event'}
                if any(not math.isfinite(v) for v in data.values()):raise ValueError('nonfinite value')
                for k in ('step','id','type','takeoff_step','origin','impact_step','partner_id'):
                    if not data[k].is_integer():raise ValueError(f'noninteger {k}')
                    data[k]=int(data[k])
                if data['step']<previous:raise ValueError('step rollback; trim data after checkpoint before resuming')
                if data['step']<data['takeoff_step'] or data['id']<=0:raise ValueError('invalid event identity')
                if evidence:validate_evidence(data)
                if data['origin'] not in ORIGINS or (not evidence and data['origin']>4):raise ValueError('unknown origin')
                if extended and (data['left_censored'] not in (0,1) or
                    any(not data[k].is_integer() for k in ('bed_hit_step','bed_hit_id','prior_landing_step'))):
                    raise ValueError('invalid event history')
                if data['flight_s']<0 or data['rise_m']<0:raise ValueError('negative flight duration/rise')
                previous=data['step'];data['event']=kind
            except (TypeError,ValueError) as exc:
                raise ValueError(f'{path}:{line}: {exc}') from exc
            yield data

def merged_events(paths,extended=False,compact=False,evidence=False):
    """按时间步归并各 rank 文件，事件随颗粒迁移后仍按粒子 ID 连接。"""
    streams=[event_rows(p,extended,compact,evidence) for p in paths]
    yield from heapq.merge(*streams,key=lambda r:r['step'])

def diameters(folder):
    """读取生成器写出的初态，保留多分散颗粒的实际直径。"""
    result={};in_atoms=False
    with (folder/'initial.data').open() as stream:
        for line in stream:
            if line.startswith('Atoms'):
                in_atoms=True;continue
            if not in_atoms or not line.strip():continue
            if line[0].isalpha():break
            cols=line.split()
            result[int(cols[0])]=float(cols[2])
    if not result or any(not math.isfinite(d) or d<=0 for d in result.values()):
        raise ValueError('Missing/invalid sphere diameters in initial.data')
    return result

def required_flight_steps(seconds,dt):
    ratio=seconds/dt
    if hasattr(math,'nextafter'):
        return math.ceil(math.nextafter(ratio,0.))
    # Python 3.8 lacks nextafter. For a positive IEEE double the preceding
    # bit pattern gives the same one-ULP boundary used by the solver.
    bits=struct.unpack('>Q',struct.pack('>d',ratio))[0]
    preceding=struct.unpack('>d',struct.pack('>Q',max(0,bits-1)))[0]
    return math.ceil(preceding)


def flight_record(first,last,diameter,motion,complete,left_censored=False,min_steps=None):
    """短飞行需等待落床后定性；未结束且未达跃移高度的轨迹保留待定。"""
    duration=last['flight_s'];rise=last['rise_m'];ratio=rise/diameter
    too_short=(last['step']-first['takeoff_step']<min_steps if min_steps is not None
               else duration<motion['min_flight_s'])
    left_censored=bool(left_censored or first['event']=='initial_airborne' or first.get('left_censored',0))
    if left_censored:mode='initial_or_missing_history'
    elif too_short:
        mode='micro_detachment' if complete else 'undetermined'
    elif first['launch_vz']<motion['vz_m_s']:mode='unresolved_detachment'
    elif ratio>=motion['hop_dm']:mode='saltation'
    else:mode='short_hop' if complete else 'undetermined'
    record=dict(id=first['id'],type=first['type'],takeoff_step=first['takeoff_step'],end_step=last['step'],
                complete=complete,left_censored=left_censored,mode=mode,origin=ORIGINS[first['origin']],
                launch_vz_m_s=first['launch_vz'],flight_s=duration,rise_m=rise,rise_over_d=ratio,
                dx_m=last['dx_m'],dy_m=last['dy_m'],impact_step=first['impact_step'],
                partner_id=first['partner_id'],drag_work_J=first['drag_work_J'])
    if 'launch_vx' in first:
        if not left_censored:
            record.update(launch_vx_m_s=first['launch_vx'],launch_vy_m_s=first['launch_vy'],launch_z_m=first['launch_z'],
                          launch_angle_deg=math.degrees(math.atan2(first['launch_vz'],math.hypot(first['launch_vx'],first['launch_vy']))),
                          prior_landing_step=int(first['prior_landing_step']))
        if last['bed_hit_step']>=0:
            record.update(bed_hit_step=int(last['bed_hit_step']),bed_hit_id=int(last['bed_hit_id']))
            for axis in 'xyz':record['prehit_v'+axis+'_m_s']=last['prehit_v'+axis]
        if complete:
            for axis in 'xyz':record['landing_v'+axis+'_m_s']=last['end_v'+axis]
    if 'origin_flags' in first:
        record.update({k:first[k] for k in EVIDENCE})
        record['origin_reason']=REASONS[first['reason_code']]
        record['evidence_grade']=GRADES[first['grade_code']]
        for i,name in enumerate(('rebound','direct','indirect','wind')):
            record['evidence_'+name]=int(bool(first['origin_flags']&(1<<i)))
    return record

def sampled_counts(path,expected_mobile,schema=None):
    """汇总等间隔瞬时抽样；Q 是带符号通量，不能当成绝对运动强度。"""
    states=('rest','creep','short_flight','saltation','unknown_air')
    samples=0;totals=Counter();previous=-1;first_time=last_time=None
    with path.open(newline='') as stream:
        reader=csv.DictReader(stream)
        has_activity='N_bed_activity' in (reader.fieldnames or [])
        if schema is not None and has_activity!=(schema==2):
            raise ValueError('Motion count header differs from config schema; do not mix old/new output')
        if has_activity:
            if 'Q_bed_activity' not in reader.fieldnames:raise ValueError('Missing Q_bed_activity')
            states+=('bed_activity',)
        for row in reader:
            step=int(row['step']);time=float(row['time'])
            if step<=previous:raise ValueError('motion_counts.csv: repeated/rolled-back steps')
            previous=step
            values={k:float(v) for k,v in row.items() if k not in ('step','time')}
            if not math.isfinite(time) or any(not math.isfinite(v) for v in values.values()):
                raise ValueError('Nonfinite motion counts/flux')
            numbers=[values['N_'+s] for s in states]
            if any(n<0 or not n.is_integer() for n in numbers) or sum(numbers)!=expected_mobile:
                raise ValueError('Motion state counts do not partition all mobile particles')
            samples+=1;totals.update(values)
            if first_time is None:first_time=time
            last_time=time
    return dict(schema=2 if has_activity else 1,samples=samples,first_time_s=first_time,last_time_s=last_time,
                mean_counts={s:totals['N_'+s]/samples for s in states} if samples else {},
                mean_signed_Q_kg_m_s={s:totals['Q_'+s]/samples for s in states} if samples else {},
                interpretation='arithmetic means of instantaneous samples; early flight labels are provisional')

def analyze(folder):
    """产生可追踪到粒子、起跳步及碰撞粒子 ID 的飞行表。"""
    folder=Path(folder).resolve()
    from diagnostics.validity652 import require_valid
    require_valid(folder)
    config=json.loads((folder/'config.json').read_text())
    motion=config.get('motion',{'enabled':False})
    if not motion['enabled']:
        return {'status':'disabled_or_legacy_case','message':'No online motion evidence was recorded; legacy grains.dump cannot establish launch origin.'}
    extended=motion.get('event_schema')==3
    compact=motion.get('event_mode')=='compact'
    evidence=motion.get('origin_model')=='evidence'
    reasons=Counter();grades=Counter();completed=Counter();residuals=Counter()
    if evidence and (not extended or motion.get('origin_schema')!=4):raise ValueError('Expected origin schema 4')
    if motion.get('event_mode')=='off':
        counts=sampled_counts(folder/'motion_counts.csv',config['N_mobile']+config['n_impactors'],motion['schema'])
        result=dict(status='events_disabled',schema=motion['schema'],sampled_motion=counts)
        (folder/'motion_summary.json').write_text(json.dumps(result,indent=2)+'\n')
        return result
    paths=sorted(folder.glob('motion_events.rank*.csv'))
    if not paths:raise ValueError('No motion event files; use the new executable and newly generated inputs')
    ds=diameters(folder);active={};active_ids={};closed={};modes=Counter();origins=Counter();complete_count=left_count=rows_count=0
    final_step=0;dt=config['dt'];recorded_ids=set()
    min_steps=required_flight_steps(motion['min_flight_s'],dt) if extended else None
    # 写临时文件，成功后再替换，避免错误续算数据产生看似完成的飞行表。
    temporary=folder/'motion_flights.csv.tmp'
    def checked_record(first,last,complete,left=False):
        diameter=ds.get(first['id'])
        if diameter is None:
            if first['type']!=3:raise ValueError(f"Missing diameter for particle {first['id']}")
            diameter=config['dm']
        return flight_record(first,last,diameter,motion,complete,left,min_steps)
    try:
        with temporary.open('w',newline='') as stream:
            writer=csv.DictWriter(stream,fieldnames=FIELDS+(FLIGHT_KINEMATICS if extended else [])+(EXTRA if evidence else []));writer.writeheader()
            def emit(record):
                nonlocal complete_count,left_count,rows_count
                if evidence:
                    record['pre_duration_s']=record['pre_steps']*dt
                    if record['pre_duration_s']>motion['memory_s']+1.e-12:raise ValueError('Launch history exceeds memory')
                    if record['chain_depth']==2 and (record['transfer_step']-record['root_step'])*dt>motion['origin_chain_s']+1.e-12:
                        raise ValueError('Impact relay exceeds maximum delay')
                    for k in EVIDENCE[-4:]:residuals[k]=max(residuals[k],abs(record[k]))
                    if record['complete'] and not record['left_censored'] and record['type']==2 and record['mode'] in ('saltation','short_hop'):
                        reasons[record['origin_reason']]+=1;grades[record['evidence_grade']]+=1
                        completed[record['origin']]+=1
                writer.writerow(record);rows_count+=1;modes[record['mode']]+=1
                if record['complete']:complete_count+=1
                if record['left_censored']:left_count+=1
                if record['mode'] in ('saltation','short_hop') and not record['left_censored']:
                    origins[record['origin']]+=1
            for row in merged_events(paths,extended,compact,evidence):
                final_step=max(final_step,row['step']);key=(row['id'],row['takeoff_step'])
                recorded_ids.add(row['id'])
                if not math.isclose(row['time'],row['step']*dt,rel_tol=1e-9,abs_tol=1e-11):
                    raise ValueError('Event time disagrees with config timestep')
                if not math.isclose(row['flight_s'],(row['step']-row['takeoff_step'])*dt,rel_tol=1e-9,abs_tol=1e-11):
                    raise ValueError('Event flight duration disagrees with timestep')
                if compact:
                    if row['takeoff_step']<=closed.get(row['id'],-1) or active_ids.get(row['id'],key)!=key:
                        raise ValueError(f'Duplicate/conflicting compact flight {key}')
                    if row['event']=='complete_flight':
                        active.pop(key,None);active_ids.pop(row['id'],None)
                        closed[row['id']]=row['takeoff_step'];emit(checked_record(row,row,True))
                    else:
                        active_ids[row['id']]=key;active[key]=[row,row,False]
                    continue
                if row['event'] in ('takeoff','initial_airborne'):
                    if row['id'] in active_ids or row['takeoff_step']<=closed.get(row['id'],-1):
                        raise ValueError(f'Duplicate/overlapping flight start {key}; check restart output')
                    active[key]=[row,row,False]
                    active_ids[row['id']]=key
                elif key not in active:
                    if row['id'] in active_ids or row['takeoff_step']<=closed.get(row['id'],-1):
                        raise ValueError(f'Duplicate/conflicting flight segment {key}; check restart output')
                    # A restart may be transported without older rank files. Keep
                    # the segment, but never treat its origin as observed here.
                    active[key]=[row,row,True]
                    active_ids[row['id']]=key
                else:
                    first,prior,left=active[key]
                    if row['origin']!=first['origin'] or row['type']!=first['type']:
                        raise ValueError(f'Flight identity changed for {key}')
                    if row['rise_m']+1e-12<prior['rise_m']:
                        raise ValueError(f'Flight apex moved backwards for {key}')
                    active[key][1]=row
                if row['event']=='landing':
                    first,last,left=active.pop(key);active_ids.pop(row['id']);closed[row['id']]=row['takeoff_step']
                    emit(checked_record(first,last,True,left))
            for first,last,left in active.values():emit(checked_record(first,last,False,left))
        schema=motion.get('schema',1)
        if schema not in (1,2):raise ValueError('Unsupported motion schema')
        counts=sampled_counts(folder/'motion_counts.csv',config['N_mobile']+config['n_impactors'],schema)
        result=dict(schema=schema,status='diagnostic_classification',thresholds=motion,
                    event_mode=motion.get('event_mode','full'),
                    flight_table_scope=('flights reaching min_flight_s plus initial history; all micro landing counts in motion_layer.csv' if compact else 'all recorded events'),
                    flights=rows_count,completed_flights=complete_count,incomplete_flights=rows_count-complete_count,
                    left_censored_flights=left_count,particles_with_flight_records=len(recorded_ids),
                    modes=dict(modes),resolved_launch_origins=dict(origins),last_event_step=final_step,
                    sampled_motion=counts,
                    limitations=[
                        'Splash and aerodynamic origins are candidates, not independent causal proof.',
                        ('Support uses upward contact load in a fixed P99 band and geometric direction; raw gaps remain recorded.'
                         if motion.get('criteria')=='v3' else 'Support uses lower overlapping neighbors in a fixed band around the settled p99 surface.'),
                        'Indirect collision chains and evolving local bed topography are not resolved as causes.',
                        'Mean-wind drag has no explicit lift or turbulent fluctuations; positive drag work alone does not prove aerodynamic entrainment.',
                        'Initial airborne grains and unfinished low flights remain censored/undetermined.',
                        'State fluxes use trajectory/contact labels and are distinct from the original fixed-height Q_salt_fixed.',
                        'Schema 1 creep includes instantaneous bed activity; schema 2 separates it as state 5.',
                        'Schema 2 near-bed depth uses a settled plane, not a reconstructed local surface; defaults are uncalibrated.'
                    ])
        if evidence:
            n=sum(completed.values())
            result['launch_evidence']=dict(scope='complete, non-censored saltation and short_hop of type 2 only',
                n=n,origins=dict(completed),grades=dict(grades),reasons=dict(reasons),
                unknown_fraction=completed['unknown']/n if n else None,max_abs_residual_all_events=dict(residuals))
        temporary.replace(folder/'motion_flights.csv')
        (folder/'motion_summary.json').write_text(json.dumps(result,indent=2,ensure_ascii=False)+'\n')
        return result
    except Exception:
        temporary.unlink(missing_ok=True)
        raise

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('case_dir')
    args=parser.parse_args()
    try:print(json.dumps(analyze(args.case_dir),indent=2,ensure_ascii=False))
    except (ValueError,OSError,KeyError) as exc:parser.exit(1,f'Motion analysis failed: {exc}\n')
