#!/usr/bin/env python3
"""汇总单个有风输运算例的诊断量，输出 summary.json。

这里的 Q、Phi 和质量指标来自同一模拟，不构成独立物理验证。
"""
import argparse,csv,hashlib,json,math,pathlib,statistics

def initial_bed_drag(path):
    """Read only the first full trajectory frame. Missing or windowed dumps are allowed."""
    if not path.exists():return None
    with path.open() as f:
        header=[f.readline().strip() for _ in range(9)]
        if header[0]!='ITEM: TIMESTEP' or header[1]!='0':return None
        columns=header[8].split()[2:]
        if not {'type','drag_x_N'}.issubset(columns):return None
        it,ix=columns.index('type'),columns.index('drag_x_N')
        n=hit=impactors=0
        total=0.
        for _ in range(int(header[3])):
            row=f.readline().split()
            if len(row)!=len(columns):raise ValueError('Incomplete initial trajectory frame')
            if row[it]=='3':impactors+=1
            if row[it]!='2':continue
            force=float(row[ix])
            if not math.isfinite(force):raise ValueError('Nonfinite initial drag')
            n+=1
            hit+=int(force!=0.)
            total+=force
    return dict(bed_grains=n,impactors=impactors,bed_grains_nonzero_drag_x=hit,bed_drag_x_N=total)

def analyze(folder,tail_seconds=5.):
    """读取 config.json 与 transport.csv，计算指定末段统计和数值诊断。"""
    if not math.isfinite(tail_seconds) or tail_seconds<=0:raise ValueError('tail_seconds must be positive and finite')
    p=pathlib.Path(folder)
    from diagnostics.validity652 import require_valid
    require_valid(p)
    c=json.loads((p/'config.json').read_text())
    # transport.csv 每行对应 C++ fix 输出的一个完整采样窗口。
    rows=list(csv.DictReader((p/'transport.csv').open()))
    if not rows:raise RuntimeError('No complete output windows; run longer than output_steps*dt')
    rows=[{k:float(v) for k,v in r.items()} for r in rows]
    if not all(math.isfinite(v) for r in rows for v in r.values()):raise RuntimeError('Nonfinite result')
    if any(rows[i]['step']<=rows[i-1]['step'] for i in range(1,len(rows))):
        raise RuntimeError('Duplicate/nonmonotone output after restart. Resume in a copy; truncate rows after checkpoint first.')
    # 4 秒预扫描可用末 0.5 秒；正式峰值分析仍需足够长的稳定采样。
    end=rows[-1]['time'];tail=[r for r in rows if r['time']>end-tail_seconds]
    duration=sum(r['window_s'] for r in tail)
    # 按每行实际窗口时长加权，避免续算后不完整窗口改变平均值。
    mean=lambda key:sum(r[key]*r['window_s'] for r in tail)/duration
    # Q_salt_fixed 以固定床面高度以上的颗粒水平动量通量为主口径。
    # Phi 的分母使用外部规定的 ustar，而非风场反馈后的局部摩阻速度。
    q=mean('Q_salt_fixed');phi=9.81*q/(c['rho_air']*c['ustar']**3)
    # 前后半段均值差仅是漂移筛选，不单独证明统计稳态。
    mid=(tail[0]['time']+tail[-1]['time'])/2
    a=[r['Q_salt_fixed'] for r in tail if r['time']<=mid];b=[r['Q_salt_fixed'] for r in tail if r['time']>mid]
    drift=abs(statistics.mean(a)-statistics.mean(b))/max(abs(q),1e-15) if a and b else None
    # 颗粒水平动量预算：比较残差与曳力、床面反力的绝对冲量规模。
    impulse_scale=sum((abs(r['drag_mean'])+abs(r['bed_stress_mean']))*r['window_s'] for r in rows)
    residual=sum(r['budget_residual'] for r in rows)
    # 记录空气应力模型出现负值时被剪裁的更新比例。
    clipped=sum(r['clipped_updates'] for r in rows);updates=sum(r['wind_updates'] for r in rows)
    # summary.json 保存单个算例的诊断结果。
    report=dict(status='exploratory scan for a peak in normalized saltation flux; no independent validation',
      final_time_s=end,tail_target_s=tail_seconds,tail_duration_s=duration,full_tail_available=duration>=tail_seconds-1e-9,
      tail_Q_kg_per_m_s=q,tail_Q_definition="mobile particle centers above a fixed post-settling surface cutoff",
      saltation_zcut_m=c["saltation_zcut"],tail_Q_all=mean("Q_all"),tail_Phi_all=9.81*mean("Q_all")/(c["rho_air"]*c["ustar"]**3),tail_Q_temporal_sd=statistics.stdev([r['Q_salt_fixed'] for r in tail]) if len(tail)>1 else None,
      tail_Phi=phi,tail_Q_above_h0=mean('Q_above_h0'),tail_M_above_h0=mean('M_above_h0'),tail_M_salt_fixed=mean("M_salt_fixed"),tail_half_mean_relative_difference=drift,
      full_5s_available=duration>=5-1e-9,positive_transport=q>1e-8,
      momentum_residual_kg_per_m_s=residual,
      momentum_residual_relative_to_absolute_impulses=abs(residual)/max(impulse_scale,1e-30),
      clipped_update_fraction=clipped/max(updates,1),min_air_stress_ratio=min(r['min_air_stress_ratio'] for r in rows),
      near_top_particle_step_samples=sum(r['N_near_top'] for r in rows),
      original_damping_mapping_resolved=False,independent_air_stress_validation=False,
      source_hashes={name:hashlib.sha256((p/name).read_bytes()).hexdigest() for name in ['config.json','initial.data','in.transport.lmp','transport.csv']})
    # next_checks 提醒后续检查，不会将算例自动标记为“已复现”。
    report['next_checks']=[]
    if not report['full_tail_available']:report['next_checks'].append('Requested tail window is incomplete.')
    if not report['full_5s_available']:report['next_checks'].append('Need at least 5 seconds AFTER steady state, not just 5 seconds total.')
    if tail_seconds<5:report['next_checks'].append('Short tail is exploratory; do not use it as a formal peak verdict.')
    if c.get('periodic',{}).get('amplitude',0)>0 or c.get('wind_driver')=='pressure':
        report['status']='periodic forcing; see complete cycles and paired flux in branch_analysis'
        report['tail_drift_applicable_to_steady_state']=False
        report['next_checks']=[msg for msg in report['next_checks'] if 'steady state' not in msg and 'formal peak verdict' not in msg]
        report['next_checks'].append('Compare full forcing cycles and paired branches in branch_analysis/branch_cycles.csv and branch_analysis/branch_pairs.csv.')
    elif drift is None or drift>.1:report['next_checks'].append('Tail means drift; extend and inspect time series.')
    if not report['positive_transport']:report['next_checks'].append('Transport may have extinguished; do not label this saturated saltation.')
    if clipped:report['next_checks'].append('Negative modeled air stress was clipped for wind integration; assess frequency and grid/coupling sensitivity.')
    if 'upper' in c:
        from diagnostics import upper_checks
        report['upper']=upper_checks.summarize(rows)
        if c['upper']['version'] in (64,65):
            for r in rows:upper_checks.validate(c,r)
            report['driver']=c['wind_driver']
            report['J_pressure_Pa_s']=sum(r['air_J_pressure'] for r in rows)
            report['max_joint_residual_Pa_s']=max(abs(r['joint_budget_residual']) for r in rows)
        if report['upper']['reflections']:
            report['next_checks'].append('Particle reflections at lid. Review DEM height before interpreting pairs.')
    if report['near_top_particle_step_samples']:report['next_checks'].append('Grains reached top vicinity; inspect height/domain effects.')
    report['abs_window_budget_residual_fraction']=sum(abs(r['budget_residual']) for r in rows)/max(impulse_scale,1e-30)
    report['wind_solver']=c.get('wind_solver','legacy')
    if report['wind_solver']=='unsteady':
        report['air']=dict(max_residual=max(r['air_max_residual'] for r in rows),
            mean_evals=sum(r['air_evaluations'] for r in rows)/max(updates,1),
            max_evals=max(r['air_max_evals'] for r in rows),
            negative_stress_fraction=sum(r['air_negative_updates'] for r in rows)/max(updates,1),
            max_abs_budget_Pa_s=max(abs(r['air_budget_residual']) for r in rows),
            max_abs_exchange_Pa_s=max(abs(r['air_exchange_residual']) for r in rows))
        if clipped or report['air']['max_residual']>c['wind_tol']*(1+1e-12):
            raise ValueError('Invalid unsteady solver diagnostics')
        if report['air']['negative_stress_fraction']:
            report['next_checks'].append('Signed negative shear retained. Inspect profiles, forcing and grid/time convergence.')
    if report['wind_solver']=='coupled':
        report['max_coupling_residual']=max(r['coupling_max_residual'] for r in rows)
        report['mean_evaluations_per_update']=sum(r['coupling_evaluations'] for r in rows)/max(updates,1)
        report['max_evaluations_per_update']=max(r['coupling_max_evals'] for r in rows)
        if report['max_coupling_residual']>c['wind_tol']*(1+1e-12):
            raise ValueError('Feedback residual exceeds requested tolerance')
    report['startup']=c.get('startup','impact')
    report['bed_drag']=c.get('bed_drag','center')
    report['bed_surface']=c.get('bed_surface','grid') if c.get('dynamic_bed',True) else 'fixed'
    if report['bed_surface']=='sliced':
        report['bed_v6']=dict(min_m=min(r['h0'] for r in rows),max_m=max(r['h0'] for r in rows),
            max_jump_d=max(r['bed_max_jump_d'] for r in rows),
            max_phi=max(r['bed_phi_peak'] for r in rows),
            mean_exposed=statistics.mean(r['N_exposed'] for r in rows))
        if report['bed_v6']['max_phi']>1:
            report['next_checks'].append('Section volume fraction above one. Inspect roughness overlap and bed mesh.')
    if c.get('bed_drag')=='sheltered':
        if 'air_boundary' in c:
            report['boundary_v62']=dict(mode=c['air_boundary'],initial_air=rows[0]['h_air_start'],
                initial_half=rows[0]['h_half_initial'],min_air=min(r['h_air'] for r in rows),
                max_air=max(r['h_air'] for r in rows),weak_updates=sum(r['air_weak_updates'] for r in rows))
            if report['boundary_v62']['weak_updates']:
                report['next_checks'].append('Half-bulk reference quality low during one or more wind updates.')
        report['shelter_v61']=dict(h_air=rows[0]['h_air'] if 'air_boundary' not in c else rows[0]['h_air_start'],
            mean_blocked_fraction=statistics.mean(r['blocked_fraction'] for r in rows),
            mean_effective_area_m2=statistics.mean(r['A_effective_m2'] for r in rows),
            unreliable_bulk_rows=sum(not r['bulk_reliable'] for r in rows))
        if report['shelter_v61']['unreliable_bulk_rows']:
            report['next_checks'].append('Thin or disturbed interior slab. Half-bulk and gradient heights need review.')
    if 'N_exposed' in rows[0]:
        first=rows[0]
        report['first_window']={k:first[k] for k in ('time','h0','N_above_h0','N_exposed','N_partial','drag_mean','Q_salt_fixed')}
        frame=initial_bed_drag(p/'motion.dump')
        report['initial_frame']=frame
        if frame is not None and (frame['impactors']!=c['n_impactors'] or frame['bed_grains']!=c['N_mobile']):
            raise ValueError('Initial trajectory population disagrees with config.json')
        if report['startup']=='fluid' and ((frame is not None and not frame['bed_grains_nonzero_drag_x']) or first['drag_mean']==0):
            report['next_checks'].append('No initial bed drag or zero first-window net drag. Inspect exposure and bed height before interpreting a threshold.')
    (p/'summary.json').write_text(json.dumps(report,indent=2)+'\n')
    return report
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('case');ap.add_argument('--tail-seconds',type=float,default=5.)
    a=ap.parse_args();print(json.dumps(analyze(a.case,a.tail_seconds),indent=2))
