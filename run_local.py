"""本机串行运行。用 python run_local.py --help 查看参数，未指定模式时不会启动。"""
import argparse
from datetime import datetime
import hashlib
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
CODE = ROOT / 'run_cases'
EXE = ROOT / 'build_package' / 'build' / ('lmp.exe' if os.name == 'nt' else 'lmp')


def settings():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('mode', choices=['steady', 'pressure', 'stress', 'smoke'],
                   help='恒定风 S0 / 周期压力梯度 / 周期顶部剪切 / 小算例自检')
    p.add_argument('--seconds', type=float, help='输运秒数，恒定风 10，周期风 20')
    p.add_argument('--settle', type=float, default=0.5, help='沉降时间，默认 0.5 s')
    p.add_argument('--startup', choices=['fluid', 'impact'], default='fluid')
    p.add_argument('--seed', type=int, default=20261007)
    p.add_argument('--air-cells', type=int, choices=[518, 1036], default=518)
    p.add_argument('--ustar', type=float, help='顶部摩阻风速，m/s')
    p.add_argument('--gust-period', type=float, default=0.5, help='周期，默认 0.5 s')
    p.add_argument('--gust-start', type=float, default=5., help='周期风开始时刻，默认 5 s')
    p.add_argument('--pressure-amplitude', type=float, help='pressure 组外部速度振幅，默认 0.10 m/s')
    p.add_argument('--gust-amplitude', type=float, help='stress 组摩阻风速振幅，默认 0.103 m/s')
    p.add_argument('--target-ref-amplitude', type=float, help='匹配无沙参考点风速振幅，m/s')
    p.add_argument('--settled-from', type=Path, help='复用已通过沉降检查的算例目录')
    p.add_argument('--output-root', type=Path, default=ROOT/'runs', help='结果父目录，可用其他盘')
    p.add_argument('--preview', action='store_true', help='仅显示命令和磁盘余量')
    a = p.parse_args()
    if a.mode == 'smoke':
        if any(arg.split('=')[0] not in ('--preview','--output-root','smoke') and arg.startswith('--')
               for arg in sys.argv[1:]):
            p.error('smoke 是固定的小算例，只接受 --output-root 和 --preview')
        a.seconds, a.settle, a.startup = .02, .2, 'impact'
        a.gust_start, a.gust_period, a.ustar, a.pressure_amplitude = .002, .004, .206, .103
    if a.mode == 'steady':
        if a.target_ref_amplitude is not None or any(k.split('=')[0] in ('--gust-start','--gust-period') for k in sys.argv):
            p.error('恒定风不使用周期参数')
        a.gust_start = 0.
    if a.pressure_amplitude is not None and a.mode not in ('pressure','smoke'):
        p.error('--pressure-amplitude 用于 pressure 模式')
    if a.gust_amplitude is not None and a.mode != 'stress':
        p.error('--gust-amplitude 用于 stress 模式')
    if a.seconds is None:
        a.seconds = 10. if a.mode == 'steady' else 20.
    if a.ustar is None:
        a.ustar = .412 if a.mode == 'stress' else .4183879778387519
    if a.mode != 'steady' and (a.gust_period <= 0 or a.gust_start < 0 or a.gust_start >= a.seconds):
        p.error('周期必须大于零，周期风开始时刻应在输运时间内')
    if a.mode == 'stress' and a.gust_amplitude is not None and a.gust_amplitude <= 0:
        p.error('周期剪切振幅应大于零，恒定风请用 steady')
    if any(isinstance(v,float) and not math.isfinite(v) for v in vars(a).values()) or min(a.seconds,a.settle,a.ustar)<=0:
        p.error('时间和摩阻风速必须为正，各项参数必须有限')
    if a.settled_from and not (a.settled_from/'settling.json').is_file():
        p.error('复用目录缺少 settling.json')
    return a


def parameters(a):
    driver = 'pressure' if a.mode in ('pressure','smoke') else 'stress'
    options = dict(preset='smoke' if a.mode=='smoke' else 'paper', grain_preset='mono200',
                   startup=a.startup, seed=a.seed, settle=a.settle, seconds=a.seconds,
                   dt=0.0000005, wind_every=20, motion_dump_every=10000,
                   wind_driver=driver, ustar=a.ustar, gust_start=a.gust_start,
                   gust_period=a.gust_period, wind_solver='unsteady', wind_tol=1e-6,
                   wind_max_evals=40, air_cells=a.air_cells, air_top_m=.30, dem_top_m=.30,
                   wind_ref_m=.010, bed_drag='sheltered', air_offset_dm=0, shelter_dm=1.5,
                   shelter_strips=12, bed_surface='sliced', bed_dz_dm=.125, bed_phi=.10,
                   motion_criteria='v3', origin_model='evidence', motion_events='compact',
                   motion_memory=.002, origin_chain_s=.0002, origin_approach=.01,
                   origin_work_factor=1., motion_support_cos=.15, motion_support_on=.05,
                   motion_support_off=.02, motion_support_fraction=.90, motion_gap_s=.0001,
                   motion_gap_dm=.1, motion_creep_window=.005, motion_creep_net_dm=.25,
                   motion_creep_coherence=.7, motion_hop_dm=1., motion_vz=.01,
                   motion_min_flight=.0001, checkpoint_mode='rolling')
    if driver=='pressure':
        options['pressure_amplitude'] = .10 if a.pressure_amplitude is None else a.pressure_amplitude
    else:
        options['gust_amplitude'] = 0. if a.mode=='steady' else a.gust_amplitude
        if options['gust_amplitude'] is None:
            options['gust_amplitude'] = .103
    if a.target_ref_amplitude is not None:
        options['target_ref_amplitude'] = a.target_ref_amplitude
    return [s for k,v in options.items() for s in ('--'+k.replace('_','-'),str(v))]


def main():
    a = settings()
    parent = a.output_root.expanduser().resolve()
    name = f'{a.mode}_N{a.air_cells}_s{a.seed}_' + datetime.now().strftime('%Y%m%d_%H%M%S_%f')
    case = parent/name
    args = parameters(a)
    print('结果目录', case, flush=True)
    disk = next(d for d in [parent,*parent.parents] if d.exists())
    print(f'本机串行，磁盘可用 {shutil.disk_usage(disk).free/2**30:.1f} GiB，全颗粒轨迹每 5 ms 保存', flush=True)
    if a.preview:
        print(' '.join(args))
        return 0
    if not EXE.is_file():
        raise SystemExit(f'缺少求解器 {EXE}')
    env = dict(os.environ, PYTHONUTF8='1', PYTHONDONTWRITEBYTECODE='1', OMP_NUM_THREADS='1')
    py = [sys.executable, '-B']
    # prepare.py creates the directory exclusively, including its parents.
    subprocess.run([*py,CODE/'prepare.py','new',case,*args],cwd=ROOT,env=env,check=True)
    cfg = json.loads((case/'config.json').read_text(encoding='utf-8'))
    if cfg['upper'].get('lid_action') != 'abort_first_contact':
        raise SystemExit('缺少首次碰顶停算设置，未启动。')
    meta = dict(mode=a.mode, arguments=args, solver_sha256=hashlib.sha256(EXE.read_bytes()).hexdigest(),
                settled_from=str(a.settled_from.resolve()) if a.settled_from else None)
    (case/'local_run.json').write_text(json.dumps(meta,indent=2),encoding='utf-8')

    def run(log, cmd):
        print('正在执行', Path(cmd[2]).name, ' 日志',log,flush=True)
        with (case/log).open('wb') as f:
            rc = subprocess.run(cmd,cwd=case,env=env,stdout=f,stderr=subprocess.STDOUT).returncode
        if (case/'INVALID_CASE.json').exists():
            print('首次碰顶，整次输运失效。请查看',case/'INVALID_CASE.json',file=sys.stderr)
            sys.exit(65)
        if rc:
            print('执行失败，请查看',case/log,file=sys.stderr)
            sys.exit(rc)

    def solve(stage):
        run('screen.'+stage,[EXE,'-in','in.'+stage+'.lmp','-log','log.'+stage,'-nonbuf'])

    if a.settled_from:
        run('prepare.log', [*py,CODE/'prepare.py','reuse-settled','.',a.settled_from.resolve()])
    else:
        solve('settle')
        run('prepare.log', [*py,CODE/'prepare.py','finish','.'])
    solve('transport')
    run('validation_checks.json', [*py,CODE/'check_periodic.py','.'])
    run('analyze.log', [*py,CODE/'analyze.py','.','--tail-seconds','5'])
    run('motion.log', [*py,CODE/'analyze_motion.py','.'])
    if a.mode!='steady':
        run('branches.log', [*py,CODE/'analyze_branches.py','.','--match-flux','all',
                             '--cycle-anchor','trough','--max-mismatch','.02','--max-target-error','.02'])
    print('计算与检查完成',case)
    return 0


if __name__ == '__main__':
    sys.exit(main())

