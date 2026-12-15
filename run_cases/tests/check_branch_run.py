#!/usr/bin/env python3
"""Run the actual solver, compare compact/full/off output and resume inside a 0.5 ms window."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile

ROOT=Path(__file__).resolve().parents[1]


def read_table(folder,name):
    with (folder/name).open(newline='') as f:return list(csv.DictReader(f))


def check(exe,ranks,mpiexec,resume_ranks,settled_from,wind_solver,driver,air_cells=None):
    env=dict(os.environ,PYTHONUTF8='1',PYTHONDONTWRITEBYTECODE='1',OMP_NUM_THREADS='1')
    def command(args,cwd):
        result=subprocess.run(list(map(str,args)),cwd=cwd,env=env,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
        if result.returncode:
            raise RuntimeError(result.stdout[-3000:].decode(errors='replace'))
    def solver(case,script,n,extra=()):
        prefix=[mpiexec,'-n',n] if n>1 else []
        # Keep the solver error in the captured output even if MPI aborts and the temp folder is removed.
        command([*prefix,exe,*extra,'-in',script,'-log','log.'+script,'-nonbuf'],case)
    def analyze(case):
        for name in ('analyze.py','analyze_motion.py','analyze_branches.py'):command([sys.executable,ROOT/name,'.'],case)
    with tempfile.TemporaryDirectory(prefix='aeolmp-branches-') as temp:
        root=Path(temp)
        for mode in ('compact','full','off','split','v3','wind_sensitive'):
            case=root/mode
            args=[sys.executable,ROOT/'prepare.py','new',case,'--preset','smoke','--grain-preset','mono200','--ustar','.206',
                  '--gust-amplitude','.103','--gust-period','.004','--gust-start','.002','--settle','.2',
                  '--seconds','.0087535' if mode=='split' else '.02','--motion-events','compact' if mode in ('split','v3','wind_sensitive') else mode]
            args+=['--wind-solver',wind_solver]
            if driver=='pressure':
                args[args.index('--gust-amplitude')]='--pressure-amplitude'
                args+=['--wind-driver','pressure']
            if mode=='v3':args+=['--origin-model','legacy']
            if air_cells:args+=['--air-cells',str(air_cells)]
            if mode=='wind_sensitive':args+=['--origin-work-factor','1e-6']
            if mode=='full':args+=['--motion-dump-every','1000','--motion-dump-window','.007','.013']
            command(args,root)
            if mode=='compact' and settled_from is None:
                solver(case,'in.settle.lmp',ranks)
                command([sys.executable,ROOT/'prepare.py','finish','.'],case)
            else:
                old=settled_from if mode=='compact' else root/'compact'
                command([sys.executable,ROOT/'prepare.py','reuse-settled','.',old],case)
            solver(case,'in.transport.lmp',ranks)
            if mode=='split' and resume_ranks==1:
                # An intentional MPI_Abort can terminate the enclosing Slurm job.
                resume=(case/'in.continue.lmp').read_text()
                if air_cells:
                    token=f' {air_cells} unsteady '
                    assert token in resume
                    other=1036 if air_cells==518 else 518
                    (case/'bad.in').write_text(resume.replace(token,f' {other} unsteady '))
                    try:solver(case,'bad.in',1,['-var','moresteps','22493'])
                    except RuntimeError:
                        assert 'V6.5 checkpoint mesh' in (case/'log.bad.in').read_text()
                    else:raise AssertionError('changed V6.5 mesh accepted')
                assert ' 1.5 12 ' in resume
                (case/'bad.in').write_text(resume.replace(' 1.5 12 ',' 1.5 24 '))
                try:solver(case,'bad.in',resume_ranks,['-var','moresteps','22493'])
                except RuntimeError:
                    assert 'V6.1 shelter parameters differ' in (case/'log.bad.in').read_text()
                else:raise AssertionError('changed shelter parameters accepted')
                (case/'bad.in').write_text(resume.replace('boundary dynamic_offset','boundary fixed_p99'))
                try:solver(case,'bad.in',1,['-var','moresteps','22493'])
                except RuntimeError:
                    assert 'V6.2 air boundary' in (case/'log.bad.in').read_text()
                else:raise AssertionError('changed air boundary accepted')
            if mode=='split':
                solver(case,'in.continue.lmp',resume_ranks,['-var','moresteps','22493'])
            analyze(case)
        compact=root/'compact';full=root/'full';split=root/'split';off=root/'off'
        projections=[]
        for step in (0,10000,40000):
            projections.append(json.loads(subprocess.check_output([sys.executable,str(ROOT/'check_shelter.py'),str(compact),'--step',str(step)])))
        flow=read_table(compact,'transport.csv');layer=read_table(compact,'motion_layer.csv')
        assert len(flow)==len(layer)==40
        if air_cells:
            cfg=json.loads((compact/'config.json').read_text())
            report=json.loads((compact/'settling.json').read_text())
            assert cfg['Lz']==cfg['upper']['air_top_m']==.3 and report['box_top_m']<.3
            assert all(report['checks'].values()) and report['tail_samples']>=5
            assert all(abs(float(r['z_surface_max'])-float(r['z_max'])-.0001)<1.e-12 for r in flow)
            assert all(abs(float(r['z_surface_max'])+float(r['top_clearance'])-.3)<1.e-12 for r in flow)
        ref=flow[0]['h_half_initial']
        assert all(r['h_half_initial']==ref for r in flow+read_table(split,'transport.csv'))
        assert any(float(r['air_travel_d'])>0 for r in flow)
        assert all(float(r['bed_phi_lower'])>=.1>float(r['bed_phi_upper']) for r in flow)
        assert (compact/'branch_analysis/branch_events.csv').is_file()
        if wind_solver=='unsteady':
            cycles=read_table(compact,'branch_analysis/branch_cycles.csv')
            budgets=read_table(compact,'branch_analysis/wind_cycles.csv')
            assert budgets and all(r['momentum_cycle']=='aligned' and abs(float(r['clean_J_pressure']))<1.e-12 for r in budgets)
            key='air_pressure_U_lag_deg' if driver=='pressure' else 'air_tau_top_lag_deg'
            assert cycles and all(abs(float(row[key]))<1.e-6 for row in cycles)
            if driver=='pressure':
                assert any(float(r['air_J_pressure'])<0 for r in flow)
                assert all(float(r['ustar_applied'])==.206 for r in flow)
                assert all(float(r['air_tau_top_amplitude'])<1e-12 for r in cycles)
            else:assert all(float(r['air_J_pressure'])==0. for r in flow)
            assert 'air_U_5d_amplitude' in cycles[0]
            assert 'clean_U_ref_amplitude' in cycles[0] and 'Q_lag_vs_air_U_5d_deg' in cycles[0]
            assert all(float(r['N_top_reflect'])==0 for r in flow)
            assert all(a['clean_U_ref']==b['clean_U_ref'] and a['clean_tau_wall']==b['clean_tau_wall']
                       for a,b in zip(flow,read_table(split,'transport.csv')))
            assert 'air' in json.loads((compact/'summary.json').read_text())
            wind=read_table(compact,'transport_profiles.csv')
            if air_cells:assert len(wind)==air_cells and float(wind[-1]['z_hi'])==.30
            assert wind==read_table(split,'transport_profiles.csv') and 'tau_upper' in wind[0]
            assert all(abs(float(r['air_exchange_residual']))<1.e-12 for r in flow)
        profile=read_table(compact,'motion_profile.csv')
        resumed_profile=read_table(split,'motion_profile.csv')
        assert len(profile)==len(resumed_profile)==40*14
        with (compact/'motion.dump').open() as trace:
            header=next(line for line in trace if line.startswith('ITEM: ATOMS')).split()[2:]
        assert header[36:]==['clear_fraction','effective_fraction','wind_sample_z_m']
        assert all(0<=float(r['A_effective_m2'])<=float(r['A_clear_m2']) and
                   0<=int(r['N_effective'])<=int(r['N_exposed']) for r in flow)
        assert len(header)==39 and header[30:36]==['geom_support','support_mg','contact_slip',
                                                 'gap_candidate','bed_supported_steps','support_fraction']
        branches=read_table(compact,'branch_analysis/branch_profiles.csv')
        assert len(branches)%14==0
        selected=[r for r in read_table(compact,'branch_analysis/branch_windows.csv') if r['status']=='included']
        assert len(branches)==len(selected)*14
        for r in selected:
            if wind_solver=='unsteady':assert 'clean_U_ref' in r and 'air_U_ref' in r
            assert abs(float(r['Q_layer'])-float(r['Q_above_0p5d']))<1e-10
            assert abs(float(r['Q_layer'])-sum(float(r[k]) for k in ('Q_final_saltation','Q_final_short_hop',
                                                                       'Q_final_unassigned','Q_supported')))<1e-10
        assert profile[:17*14]==resumed_profile[:17*14]
        assert [r['step'] for r in resumed_profile]==[r['step'] for r in profile]
        for case in (full,off):
            assert read_table(case,'motion_profile.csv')==profile
        prefix='air' if wind_solver=='unsteady' else 'coupling'
        assert all(float(r[prefix+'_max_residual'])<=1.000001e-6 for r in flow)
        assert all(int(r[prefix+'_evaluations'])>=int(r['wind_updates']) for r in flow)
        command([sys.executable,ROOT/'check_periodic.py','.'],compact)
        command([sys.executable,ROOT/'check_periodic.py','.'],split)
        for case in (full,off):
            assert read_table(case,'transport.csv')==flow and read_table(case,'motion_layer.csv')==layer
        def accepted(case):
            return {(r['id'],r['takeoff_step']):r for r in read_table(case,'motion_flights.csv')
                    if r['complete']=='True' and r['mode']!='micro_detachment'}
        for other in (root/'v3',root/'wind_sensitive'):
            assert read_table(other,'transport.csv')==flow and read_table(other,'motion_profile.csv')==profile
        kept=accepted(compact)
        assert kept.keys()==accepted(root/'v3').keys()==accepted(root/'wind_sensitive').keys()
        sensitivity=json.loads((root/'wind_sensitive'/'motion_summary.json').read_text())['launch_evidence']
        assert max(int(r['pre_steps']) for r in kept.values())<=4000
        evidence=json.loads((compact/'motion_summary.json').read_text())['launch_evidence']
        assert evidence['n']==sum(evidence['origins'].values())==sum(evidence['grades'].values())
        assert evidence['max_abs_residual_all_events']['pre_R_energy_J']<1.e-16
        for key in ('pre_R_px','pre_R_py','pre_R_pz'):
            assert evidence['max_abs_residual_all_events'][key]<1.e-16
        assert 'Q_origin_indirect_candidate' in layer[0] and 'Q_origin_mixed_candidate' in layer[0]
        assert kept==accepted(full) and kept
        assert any(r['prehit_vz_m_s'] for r in kept.values()) and any(r['launch_angle_deg'] for r in kept.values())
        assert not list(off.glob('motion_events.rank*.csv'))
        for case in (compact,off,split):
            with (case/'motion.dump').open() as trace:
                default_steps=[int(next(trace)) for line in trace if line.startswith('ITEM: TIMESTEP')]
            assert default_steps==list(range(0,40001,10000)), default_steps
        with (full/'motion.dump').open() as trace:
            trace_steps=[int(next(trace)) for line in trace if line.startswith('ITEM: TIMESTEP')]
        assert trace_steps==list(range(14000,26001,1000))
        restarted=read_table(split,'transport.csv');continued=read_table(split,'motion_layer.csv')
        assert len(restarted)==40 and flow[:17]==restarted[:17]
        assert [r['step'] for r in continued]==[r['step'] for r in layer]
        for rows in (layer,continued):
            assert sum(float(r['n_in']) for r in rows)>0 and sum(float(r['n_out']) for r in rows)>0
            for field in ('exchange_residual','momentum_residual'):
                assert max(abs(float(r[field])) for r in rows)<1e-12
        def closure(case):return json.loads((case/'branch_analysis/branch_analysis.json').read_text())['closure']
        def event_bytes(case):return sum(f.stat().st_size for f in case.glob('motion_events.rank*.csv'))
        return dict(case='smoke_mono200',boundary='dynamic_offset',
                    max_air_excursion_d=max(abs(float(r['h_air'])-float(flow[0]['h_air_start']))/.0002 for r in flow),
                    air_QC=json.loads(subprocess.check_output([sys.executable,str(ROOT/'check_periodic.py'),str(compact)])),projection_checks=projections,ranks=ranks,resume_ranks=resume_ranks,executable_sha256=hashlib.sha256(exe.read_bytes()).hexdigest(),
                    bed_max_jump_d=max(float(r['bed_max_jump_d']) for r in flow),
                    bed_height_range_m=[op(float(r['h0']) for r in flow) for op in (min,max)],
                    max_residual=max(float(r[prefix+'_max_residual']) for r in flow),
                    max_resumed_air_difference={k:max(abs(float(a[k])-float(b[k])) for a,b in zip(flow,restarted))
                        for k in ('air_momentum_end','air_U_1d','air_J_grains','air_budget_residual') if k in flow[0]},
                    launch_evidence=evidence,low_work_factor_test=sensitivity,
                    v3_evidence_identical_transport_profile_and_flight_keys=True,
                    trajectory_columns=len(header),branch_profile_rows=len(branches),
                    profile_rows=len(profile),full_compact_off_profiles_identical=True,
                    shared_pre_checkpoint_windows=17,checkpoint_step=17507,wind_solver=wind_solver,final_step=40000,
                    full_compact_off_transport_and_layer_identical=True,matched_completed_nonmicro_flights=len(kept),
                    exactly_200_steps_retained=sum(int(r['end_step'])-int(r['takeoff_step'])==200 for r in kept.values()),
                    trace_window_steps=trace_steps,compact_closure=closure(compact),resumed_closure=closure(split),
                    resumed_max_absolute_flux_difference=max(abs(float(a['Q_salt_fixed'])-float(b['Q_salt_fixed'])) for a,b in zip(flow,restarted)),
                    compact_events_bytes=event_bytes(compact),full_events_bytes=event_bytes(full))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--lmp',type=Path,required=True)
    p.add_argument('--ranks',type=int,default=1);p.add_argument('--resume-ranks',type=int)
    p.add_argument('--mpiexec',default='mpiexec');p.add_argument('--settled-from',type=Path)
    p.add_argument('--wind-solver',choices=('coupled','unsteady'),default='unsteady')
    p.add_argument('--report',type=Path)
    p.add_argument('--driver',choices=('stress','pressure'),default='stress')
    p.add_argument('--air-cells',type=int,choices=(518,1036))
    a=p.parse_args()
    result=check(a.lmp.resolve(),a.ranks,a.mpiexec,a.resume_ranks or a.ranks,a.settled_from.resolve() if a.settled_from else None,a.wind_solver,a.driver,a.air_cells)
    result['air_cells']=a.air_cells
    result['driver']=a.driver
    report=json.dumps(result,indent=2)+'\n';print(report)
    if a.report:a.report.write_text(report,encoding='utf-8')

