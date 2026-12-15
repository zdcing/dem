#!/usr/bin/env python3
# 单一粒径风沙输运分析；Python >=3.8，numpy>=1.23，matplotlib>=3.6。
# 安装依赖：python3 -m pip install "numpy>=1.23" "matplotlib>=3.6"
# 运行命令（在 run_cases 目录中）：
# python3 plots/analyze_mono_transport.py runs/mono200_sine
# python3 plots/analyze_mono_transport.py runs/mono200_sine --analysis-window 10 20
# python3 plots/analyze_mono_transport.py runs/mono200_sine --heights-mm 0.5 1.5 3 5 --thickness-mm 0.5
# python3 plots/analyze_mono_transport.py runs/mono200_sine --tasks global phase
# python3 plots/analyze_mono_transport.py runs/mono200_sine --tasks extract
# python3 plots/analyze_mono_transport.py runs/mono200_sine --tasks heights
# python3 plots/analyze_mono_transport.py runs/mono200_sine --tasks heights --rebuild-layers
# python3 plots/analyze_mono_transport.py runs/mono200_sine --layers-csv runs/mono200_sine/mono_analysis/layers.csv
# python3 plots/analyze_mono_transport.py runs/mono200_sine --tasks heights --layers-csv runs/mono200_sine/mono_analysis/layers.csv
# python3 plots/analyze_mono_transport.py runs/mono200_sine --tasks heights --time-range 15 20 --height-layout facets
# python3 plots/analyze_mono_transport.py runs/mono200_sine --flux Q_all --formats pdf svg png tiff
# python3 plots/analyze_mono_transport.py --help
# 默认高度相对沉降后固定床面 p99，不随动态床面移动；--height-reference domain 改为域底面。
# 层通量 Q_layer=sum(m*vx)/(Lx*Ly)，层厚固定；同时导出 q_x=Q_layer/层厚。
# 粒子速度为质量加权顺风速度，不是速度模长；空层速度为 NaN，不补零。
# 默认分析振荡开始后的第6个周期起，到最后一个完整周期；本算例对应10--20 s。
# 相位以 sin[2*pi*(t-t0)/T] 为参考；相位差报告主值，正滞后表示通量落后于风。
# 本脚本不修改原始数据；默认输出到算例自己的 mono_analysis/。
# 分层缓存自动检查：首次或缺文件时从轨迹提取；后续自动复用。无需手动创建缓存目录。
"""Monodisperse DEM analysis: forcing, flux, spectral period, phase and height layers."""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import time

import numpy as np

COLORS = ["#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9"]
WIND = "#30343B"
INK = "#253543"
SECONDARY = "#647584"
GRID = "#E8EDF1"
FLUXES = {"Q_salt_fixed": "mass flux above the fixed cutoff", "Q_all": "total mobile-particle mass flux",
          "Q_above_h0": "mass flux above the dynamic bed height"}
LAYER_FIELDS = ["time_s", "height_mm", "z_center_m", "z_lower_m", "z_upper_m", "N",
                "M_kg_m2", "Q_kg_m_s", "q_kg_m2_s", "Vx_m_s", "speed_m_s"]


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def clean(value):
    if isinstance(value, dict): return {k: clean(v) for k, v in value.items()}
    if isinstance(value, (list, tuple, np.ndarray)): return [clean(v) for v in value]
    if isinstance(value, (float, np.floating)): return float(value) if np.isfinite(value) else None
    if isinstance(value, np.integer): return int(value)
    return value


def json_write(path, value):
    path.write_text(json.dumps(clean(value), indent=2, ensure_ascii=False, allow_nan=False) + "\n", encoding="utf-8")


def write_csv(path, fields, rows):
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        for row in rows:
            writer.writerow({k: ("" if isinstance(row[k], (float, np.floating)) and not np.isfinite(row[k]) else row[k]) for k in fields})


def forcing_key(config):
    return 'air_pressure_U' if config.get('wind_driver')=='pressure' else 'ustar_command'

def forcing_wave(config,theta):
    g=config['periodic']
    if config.get('wind_driver')=='pressure':return g['pressure_amplitude']*np.sin(theta)
    return config['ustar']+g['amplitude']*np.sin(theta)

def forcing_name(config):
    return 'External velocity perturbation' if config.get('wind_driver')=='pressure' else 'External friction velocity'

def forcing_axis(config):
    symbol=r'$U_p$' if config.get('wind_driver')=='pressure' else r'$u_*^{\mathrm{ext}}$'
    return symbol+r' (m s$^{-1}$)'

def read_transport(case, config, flux):
    fields = ["step", "time", "window_s", flux, "ustar_command", "ustar_applied", "wind_time"]
    if config.get('wind_driver')=='pressure':fields.append('air_pressure_U')
    with (case / "transport.csv").open(newline="", encoding="utf-8-sig") as f:
        reader = csv.DictReader(f)
        if not set(fields).issubset(reader.fieldnames or []): raise ValueError("Missing transport columns")
        a = np.array([[float(row[k]) for k in fields] for row in reader], dtype=float)
    if len(a) < 2 or not np.isfinite(a).all(): raise ValueError("Empty, incomplete or nonfinite transport output")
    d = dict(zip(fields, a.T))
    if np.any(np.diff(d['step']) != config['output_steps']) or np.any(np.diff(d['time']) <= 0):
        raise ValueError("Duplicate, missing or rolled-back transport windows")
    if not np.allclose(d['time'], d['step'] * config['dt'], atol=1e-8, rtol=0): raise ValueError("Time/step mismatch")
    if np.any(d['window_s'] <= 0): raise ValueError("Invalid averaging windows")
    if np.any(d['step'] != np.floor(d['step'])):raise ValueError('Noninteger simulation steps')
    g = config['periodic']
    prescribed = lambda t: config['ustar'] + g['amplitude'] * np.sin(2*np.pi*np.maximum(t-g['start'], 0)/g['period'])
    error = max(np.max(abs(d['ustar_command']-prescribed(d['time']))),
                np.max(abs(d['ustar_applied']-prescribed(d['wind_time']))))
    y=forcing_wave(config,2*np.pi*np.maximum(d['time']-g['start'],0)/g['period'])
    error=max(error,np.max(abs(d[forcing_key(config)]-y)))
    if error > 1e-8: raise ValueError("Forcing does not match config.json")
    d['center'] = d['time'] - d['window_s']/2
    return d, float(error)


def wrap(degrees):
    return (np.asarray(degrees) + 180) % 360 - 180


def harmonic_fit(t, y, period, origin, widths=None):
    """Fit intercept, linear drift, and the forcing-frequency sine/cosine.

    Integrate the basis over native flux windows, rather than treating window
    averages as instantaneous observations. Phase is for the underlying sine.
    """
    t, y = np.asarray(t), np.asarray(y)
    theta = 2*np.pi*(t-origin)/period
    attenuation = 1 if widths is None else np.sinc(np.asarray(widths)/period)
    X = np.column_stack([np.ones(len(t)), t-t.mean(), attenuation*np.sin(theta), attenuation*np.cos(theta)])
    weights = np.ones(len(t)) if widths is None else np.asarray(widths)
    root = np.sqrt(weights / weights.mean())
    coef, _, rank, _ = np.linalg.lstsq(X*root[:, None], y*root, rcond=None)
    if rank < 4: raise ValueError("Insufficient independent samples for harmonic fit")
    amplitude = float(np.hypot(coef[2], coef[3]))
    phase = float(np.degrees(np.arctan2(coef[3], coef[2]))) if amplitude > max(abs(y.mean()), y.std(), 1e-12)*1e-10 else np.nan
    denominator = float(np.sum(weights*(y-np.average(y, weights=weights))**2))
    r2 = 1-float(np.sum(weights*(y-X@coef)**2))/denominator if denominator > 1e-30 else np.nan
    return dict(mean_at_window_center=float(coef[0]), linear_drift_per_s=float(coef[1]),
                amplitude=amplitude, sine_phase_deg=phase, r_squared=r2)


def spectrum(t, y):
    spacing = np.diff(t)
    dt = float(np.median(spacing))
    if not np.allclose(spacing, dt, rtol=1e-6, atol=1e-10): raise ValueError("Spectrum requires uniform samples")
    X = np.column_stack([np.ones(len(t)), t-t.mean()])
    residual = y-X@np.linalg.lstsq(X, y, rcond=None)[0]
    window = np.hanning(len(t))
    freq = np.fft.rfftfreq(len(t), dt)
    power = abs(np.fft.rfft(residual*window))**2 / ((1/dt)*np.sum(window**2))
    power[1:-1 if len(t)%2 == 0 else None] *= 2
    if np.std(residual) < max(abs(np.mean(y)), 1e-12)*1e-10:
        return freq, power, dict(dominant_period_s=np.nan, dominant_frequency_hz=np.nan, resolution_hz=1/(len(t)*dt))
    peak = int(np.argmax(power[1:])+1)
    # Report the actual FFT bin; no zero-padding/interpolation as fake resolution.
    return freq, power, dict(dominant_period_s=float(1/freq[peak]), dominant_frequency_hz=float(freq[peak]),
                            resolution_hz=float(1/(len(t)*dt)), detrend="linear", window="Hann")


def phase_analysis(d, config, args, out):
    g = config['periodic']; T = float(g['period']); origin = float(g['start'])
    if g.get('pressure_amplitude',g['amplitude']) <= 0: raise ValueError("Periodic phase analysis requires nonzero forcing amplitude")
    lo, hi = args.analysis_window or (origin + args.discard_cycles*T, d['time'][-1])
    lo = max(lo, origin, d['time'][0]-d['window_s'][0])
    hi = min(hi, d['time'][-1])
    begin = origin + math.ceil((lo-origin)/T-1e-9)*T
    end = origin + math.floor((hi-origin)/T+1e-9)*T
    cycles = int(round((end-begin)/T))
    if cycles < 3: raise ValueError("Need >=3 complete forcing cycles; set --analysis-window or --discard-cycles")
    m = (d['time'] > begin+1e-10) & (d['time'] <= end+1e-10)
    tq, q, widths = d['center'][m], d[args.flux][m], d['window_s'][m]
    tw, u = d['time'][m], d[forcing_key(config)][m]
    if abs(widths.sum()-(end-begin)) > 1e-7: raise ValueError("Analysis window is not fully covered")
    qfit = harmonic_fit(tq, q, T, origin, widths)
    wfit = harmonic_fit(tw, u, T, origin)
    lag = float(wrap(wfit['sine_phase_deg']-qfit['sine_phase_deg']))
    fq, pq, qs = spectrum(tq, q); fw, pw, ws = spectrum(tw, u)
    per_cycle, phase_samples = [], []
    bins = args.phase_bins
    if T/(float(np.median(widths))*bins) < 2: raise ValueError("Too many phase bins for native output cadence")
    for k in range(cycles):
        take = (tq >= begin+k*T) & (tq < begin+(k+1)*T)
        cf = harmonic_fit(tq[take], q[take], T, origin, widths[take])
        clag = float(wrap(wfit['sine_phase_deg']-cf['sine_phase_deg']))
        per_cycle.append(dict(cycle=k+1, start_s=begin+k*T, Q_mean=float(np.average(q[take], weights=widths[take])),
                              forcing_frequency_phase_lag_deg=clag, harmonic_amplitude=cf['amplitude']))
        index = np.minimum(bins-1, np.floor(((tq[take]-begin-k*T)/T)*bins).astype(int))
        weight = np.bincount(index, weights=widths[take], minlength=bins)
        if np.any(weight == 0): raise ValueError("Empty phase bin; reduce --phase-bins")
        phase_samples.append(np.bincount(index, weights=q[take]*widths[take], minlength=bins)/weight)
    phase_samples = np.asarray(phase_samples)
    phases = (np.arange(bins)+0.5)/bins
    averaged = [dict(phase_deg=float(phases[j]*360), Q_mean=float(phase_samples[:,j].mean()),
                    Q_cycle_sd=float(phase_samples[:,j].std(ddof=1)),
                    ustar=config['ustar']+g['amplitude']*math.sin(2*math.pi*phases[j])) for j in range(bins)]
    if config.get('wind_driver')=='pressure':
        for r in averaged:r['air_pressure_U']=float(forcing_wave(config,math.radians(r['phase_deg'])))
    valid_lags = np.array([r['forcing_frequency_phase_lag_deg'] for r in per_cycle])
    valid_lags = valid_lags[np.isfinite(valid_lags)]
    circular_sd = np.degrees(np.sqrt(-2*np.log(np.clip(abs(np.mean(np.exp(1j*np.radians(valid_lags)))), 1e-15, 1)))) if len(valid_lags) else np.nan
    report = dict(phase_reference=forcing_key(config),window_start_s=begin, window_end_s=end, complete_cycles=cycles, phase_origin_s=origin,
        phase_convention="y=c+drift*(t-t_mid)+A*sin(2*pi*(t-t0)/T+phi)",
        lag_convention="wrap(phi_wind-phi_flux) in [-180,180); positive means flux lags wind",
        forcing_period_s=T, wind_spectrum=ws, flux_spectrum=qs, wind_harmonic_fit=wfit, flux_harmonic_fit=qfit,
        forcing_frequency_lag_deg=lag, forcing_frequency_lag_cycles=lag/360,
        forcing_frequency_lag_s=lag*T/360, cycle_phase_circular_sd_deg=float(circular_sd),
        note="Phase is at the imposed forcing frequency, not a peak-time shift or proof of a purely sinusoidal response. Cycle SD is variability, not a confidence interval.")
    json_write(out/'period_phase.json', report)
    summary = (f"Analysis window: {begin:g}--{end:g} s ({cycles} complete cycles)\n"
               f"External forcing period: {T:.6g} s\n"
               f"Wind dominant spectral period: {ws['dominant_period_s']:.6g} s\n"
               f"Flux dominant spectral period: {qs['dominant_period_s']:.6g} s\n"
               f"FFT frequency resolution: {qs['resolution_hz']:.6g} Hz\n"
               f"Wind sine phase: {wfit['sine_phase_deg']:.3f} deg\n"
               f"Flux sine phase at forcing frequency: {qfit['sine_phase_deg']:.3f} deg\n"
               f"Flux lag relative to wind: {lag:.3f} deg = {lag*T/360:.6g} s\n"
               f"Cycle-to-cycle phase circular SD: {circular_sd:.3f} deg (not a confidence interval)\n"
               f"Flux harmonic-plus-drift fit R-squared: {qfit['r_squared']:.6g}\n"
               "Positive lag means flux lags wind. Phases are modulo one cycle.\n"
               "Reference: sin[2*pi*(t-t0)/T], t0 is periodic forcing onset.\n")
    (out/'period_phase_summary.txt').write_text(summary,encoding='utf-8')
    write_csv(out/'cycle_statistics.csv', list(per_cycle[0]), per_cycle)
    write_csv(out/'phase_average.csv', list(averaged[0]), averaged)
    write_csv(out/'flux_spectrum.csv', ['frequency_hz', 'PSD'], [dict(frequency_hz=float(f), PSD=float(p)) for f,p in zip(fq,pq)])
    print(json.dumps(clean(report), indent=2), flush=True)
    print(summary,flush=True)
    return report, averaged, (fq, pq)


def height_setup(config, args):
    ref = 0.0 if args.height_reference == 'domain' else float(config['saltation_zcut'])-0.5*config['dm']
    centers = ref + np.asarray(args.heights_mm)/1000
    half = args.thickness_mm/2000
    if np.any(centers-half < 0) or np.any(centers+half > config['Lz']): raise ValueError("Height layers extend outside domain")
    if len(centers)>1 and np.any(np.diff(np.sort(centers)) < 2*half-1e-12): raise ValueError("Height layers overlap; reduce --thickness-mm")
    return ref, centers, centers-half, centers+half


def layer_values(a, fields, config, heights, centers, lower, upper, step):
    col = {name:a[:,j] for j,name in enumerate(fields)}
    if not np.isfinite(a).all(): raise ValueError("Nonfinite particle data")
    if len(np.unique(col['id'])) != len(a): raise ValueError("Duplicate particle IDs in dump frame")
    mobile = np.isin(col['type'], [2,3])
    if not np.allclose(col['diameter'][mobile], config['dm'], atol=1e-12, rtol=0): raise ValueError("Dump is not monodisperse")
    mass = config['rho_p']*np.pi*col['diameter']**3/6
    area = config['Lx']*config['Ly']; rows=[]
    for h,z,lo,hi in zip(heights,centers,lower,upper):
        take = mobile & (col['z'] >= lo) & (col['z'] < hi)
        m=mass[take]; total=float(m.sum()); momentum=float(np.sum(m*col['vx'][take]))
        speed=np.sqrt(col['vx'][take]**2+col['vy'][take]**2+col['vz'][take]**2)
        rows.append(dict(time_s=step*config['dt'], height_mm=h, z_center_m=z, z_lower_m=lo,z_upper_m=hi,
            N=int(take.sum()),M_kg_m2=total/area,Q_kg_m_s=momentum/area,q_kg_m2_s=momentum/(area*(hi-lo)),
            Vx_m_s=momentum/total if total>0 else np.nan,
            speed_m_s=float(np.sum(m*speed)/total) if total>0 else np.nan))
    return rows


def extract_layers(case, config, args, out):
    ref, centers, lower, upper = height_setup(config,args)
    path = case/args.dump; before=path.stat(); previous=-1; rows=[]; frame=0
    expected_stride = config.get('dump_steps') if path.name=='grains.dump' else config.get('motion',{}).get('every') if path.name=='motion.dump' else None
    required=['id','type','diameter','z','vx','vy','vz']
    with path.open() as f:
        while True:
            line=f.readline()
            if not line: break
            if line.strip() != 'ITEM: TIMESTEP': raise ValueError("Unexpected or incomplete dump header")
            step=int(f.readline())
            if step <= previous: raise ValueError("Duplicate or rolled-back dump frames")
            if previous >= 0 and expected_stride and step-previous!=expected_stride:raise ValueError("Missing particle dump frames")
            previous=step
            if f.readline().strip() != 'ITEM: NUMBER OF ATOMS': raise ValueError("Missing atom count")
            n=int(f.readline())
            if n != config['N_mobile']+config['N_fixed']+config['n_impactors']: raise ValueError("Unexpected atom count")
            if not f.readline().startswith('ITEM: BOX BOUNDS'): raise ValueError("Missing bounds")
            bounds=np.array([[float(x) for x in f.readline().split()[:2]] for _ in range(3)])
            if not np.allclose(bounds[:,1]-bounds[:,0],[config['Lx'],config['Ly'],config['Lz']],atol=1e-10): raise ValueError("Dump geometry mismatch")
            header=f.readline().split()
            if header[:2] != ['ITEM:', 'ATOMS']: raise ValueError("Missing atom header")
            names=header[2:]
            if not set(required).issubset(names): raise ValueError("Missing particle columns")
            a=np.loadtxt(f,max_rows=n,usecols=[names.index(k) for k in required],ndmin=2)
            if len(a)!=n: raise ValueError("Incomplete dump frame")
            rows.extend(layer_values(a,required,config,args.heights_mm,centers,lower,upper,step))
            frame+=1
            if frame%50 == 0: print(f'Height extraction: {frame} frames, t={step*config["dt"]:g} s',flush=True)
    if frame<2: raise ValueError("Need >=2 particle frames")
    after=path.stat()
    if after.st_size != before.st_size or after.st_mtime_ns != before.st_mtime_ns: raise ValueError("Dump changed during extraction; use completed output or a stable copy")
    frames=np.unique([r['time_s'] for r in rows])
    if not np.allclose(np.diff(frames),np.median(np.diff(frames)),rtol=1e-7,atol=1e-10): raise ValueError("Irregular particle frame spacing")
    meta=dict(cache_schema=2,config_sha256=sha(case/'config.json'),heights_mm=args.heights_mm,thickness_mm=args.thickness_mm,
        height_reference=args.height_reference,reference_z_m=ref,frames=frame,cadence_s=float(np.median(np.diff(frames))),
        source=str(path),source_bytes=before.st_size,source_mtime_ns=before.st_mtime_ns,
        flux_definition='Q_layer=sum(m*vx)/A; q_x=Q_layer/dz; signed, instantaneous samples',
        velocity_definition='Vx=sum(m*vx)/sum(m); speed=sum(m*|v|)/sum(m); empty layers undefined')
    # Prepare both files before publishing either; hash detects an interrupted
    # replacement that leaves a new CSV beside metadata from an older run.
    csv_tmp=out/'layers.csv.tmp';meta_tmp=out/'layers_metadata.json.tmp'
    write_csv(csv_tmp,LAYER_FIELDS,rows)
    meta['csv_sha256']=sha(csv_tmp)
    json_write(meta_tmp,meta)
    csv_tmp.replace(out/'layers.csv')
    meta_tmp.replace(out/'layers_metadata.json')
    return rows,meta


def load_layers(path, case, config, args):
    meta=json.loads(path.with_name(path.stem+'_metadata.json').read_text())
    if meta['config_sha256']!=sha(case/'config.json'): raise ValueError("Layer cache config hash differs; rerun with --rebuild-layers to extract current settings")
    if meta['heights_mm']!=args.heights_mm or meta['thickness_mm']!=args.thickness_mm or meta['height_reference']!=args.height_reference:
        raise ValueError("Layer cache grid differs from requested settings; rerun with --rebuild-layers")
    if 'csv_sha256' in meta and meta['csv_sha256']!=sha(path):
        raise ValueError('Layer cache checksum differs; cache may be incomplete or changed. Rerun with --rebuild-layers')
    if Path(meta.get('source',args.dump)).name!=Path(args.dump).name:
        raise ValueError('Layer cache was extracted from a different dump; rerun with --rebuild-layers')
    source=case/args.dump
    if source.is_file():
        stat=source.stat()
        if stat.st_size!=meta['source_bytes'] or stat.st_mtime_ns!=meta['source_mtime_ns']:
            raise ValueError('Original particle dump changed after extraction; rerun with --rebuild-layers')
    with path.open(newline='') as f:
        reader=csv.DictReader(f)
        if not set(LAYER_FIELDS).issubset(reader.fieldnames or []):raise ValueError('Missing cached layer columns')
        rows=[{k:float(r[k]) if r[k] else np.nan for k in LAYER_FIELDS} for r in reader]
    if not rows:raise ValueError("Empty layer cache")
    if len(rows)!=meta['frames']*len(args.heights_mm):raise ValueError('Incomplete layer cache')
    for r in rows:
        if not np.isfinite([r[k] for k in LAYER_FIELDS if k not in ['Vx_m_s','speed_m_s']]).all():raise ValueError('Nonfinite cached layer data')
        if r['N']<0 or r['N']!=int(r['N']):raise ValueError('Invalid cached particle count')
        if r['height_mm'] not in args.heights_mm:raise ValueError('Unexpected cached height')
        if r['N']==0:
            if r['M_kg_m2']!=0 or r['Q_kg_m_s']!=0 or np.isfinite(r['Vx_m_s']):raise ValueError('Invalid empty-layer statistics')
        else:
            if r['M_kg_m2']<=0 or not np.isfinite([r['Vx_m_s'],r['speed_m_s']]).all():raise ValueError('Invalid layer velocity')
            if not np.isclose(r['Q_kg_m_s'],r['M_kg_m2']*r['Vx_m_s'],rtol=1e-9,atol=1e-14):raise ValueError('Layer Q=M*V mismatch')
        if not np.isclose(r['q_kg_m2_s'],r['Q_kg_m_s']/(r['z_upper_m']-r['z_lower_m']),rtol=1e-9,atol=1e-14):raise ValueError('Layer thickness normalization mismatch')
    return rows,meta


def obtain_layers(case, config, args, out):
    """Reuse a complete verified cache or rebuild a missing pair from the dump."""
    path=(args.layers_csv or out/'layers.csv').expanduser().resolve()
    meta_path=path.with_name(path.stem+'_metadata.json')
    rebuild=getattr(args,'rebuild_layers',False)
    for candidate in [path,meta_path]:
        if candidate.exists() and not candidate.is_file():
            raise ValueError(f'Layer cache must be a file, not a directory: {candidate}')
    if not rebuild and path.is_file() and meta_path.is_file():
        print(f'Using verified layer cache: {path}',flush=True)
        rows,meta=load_layers(path,case,config,args)
        return rows,meta,path,'reused'
    missing=[str(p) for p in [path,meta_path] if not p.is_file()]
    if rebuild:
        print('Rebuilding layer statistics (--rebuild-layers).',flush=True)
    else:
        print('Layer cache is not complete. Missing: '+', '.join(missing),flush=True)
        print('Extracting from the original particle dump; this is expected on the first run.',flush=True)
    source=case/args.dump
    if not source.is_file():
        raise FileNotFoundError(
            f'Cannot build layer statistics: original dump is missing: {source}. '
            f'Copy {args.dump} into the case or supply a complete CSV/metadata pair with --layers-csv.')
    out.mkdir(parents=True,exist_ok=True)
    rows,meta=extract_layers(case,config,args,out)
    actual=out/'layers.csv'
    print(f'Layer cache created: {actual} and {out / "layers_metadata.json"}',flush=True)
    return rows,meta,actual,'rebuilt'


def wind_heights(case, config, args):
    _,centers,_,_=height_setup(config,args); times=[];values=[]; current=None;zs=[];us=[]
    def finish():
        if current is None:return
        if not np.isfinite(zs+us).all() or np.any(np.diff(zs)<=0):raise ValueError("Invalid wind profile")
        if np.min(centers)<zs[0] or np.max(centers)>zs[-1]:raise ValueError("Requested height outside saved profile centers")
        times.append(current);values.append(np.interp(centers,zs,us))
    with (case/'transport_profiles.csv').open(newline='') as f:
        for r in csv.DictReader(f):
            t=float(r['time'])
            if not np.isfinite(t):raise ValueError("Nonfinite profile time")
            if current is not None and t!=current:
                finish()
                if t<=current:raise ValueError("Rolled-back wind profiles")
                zs=[];us=[]
            current=t;zs.append(float(r['z']));us.append(float(r['U']))
    finish()
    return np.asarray(times),np.asarray(values)


def style():
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Arial','Liberation Sans','DejaVu Sans'],
        'font.size':8.5,'axes.labelsize':8.5,'xtick.labelsize':7.5,'ytick.labelsize':7.5,'legend.fontsize':7.5,
        'text.color':INK,'axes.labelcolor':INK,'xtick.color':SECONDARY,'ytick.color':SECONDARY,
        'axes.edgecolor':'#A8B4BD','axes.linewidth':0.6,'axes.titleweight':'medium',
        'axes.facecolor':'white','figure.facecolor':'white','lines.antialiased':True,
        'legend.frameon':False,'legend.handlelength':2.5,'legend.columnspacing':1.6,
        'pdf.fonttype':42,'ps.fonttype':42,'svg.fonttype':'none','path.simplify':False})
    return plt


def header(fig, title, subtitle='', right=''):
    fig.text(0.105,0.97,title,ha='left',va='top',fontsize=10.5,fontweight='semibold',color=INK)
    if subtitle:fig.text(0.105,0.92,subtitle,ha='left',va='top',fontsize=7.5,color=SECONDARY)
    if right:fig.text(0.975,0.967,right,ha='right',va='top',fontsize=7.5,color=SECONDARY)


def height_colors(n):
    from matplotlib import colormaps
    return [colormaps['Blues'](x) for x in np.linspace(0.55,0.90,n)]


def range_limits(arrays, zero=False):
    finite=[np.asarray(a)[np.isfinite(a)] for a in arrays]
    finite=[a for a in finite if len(a)]
    if not finite:return (0.,1.)
    lo=min(float(a.min()) for a in finite);hi=max(float(a.max()) for a in finite)
    if zero:lo=min(0.,lo);hi=max(0.,hi)
    pad=(hi-lo)*0.1 if hi>lo else max(abs(hi)*0.1,0.05)
    return (lo if zero and lo==0 else lo-pad,hi+pad)


def decorate(ax, config, limits=None):
    from matplotlib.ticker import MaxNLocator,NullLocator
    ax.tick_params(which='major',direction='out',top=False,right=False,length=3,width=0.6,pad=4)
    ax.xaxis.set_minor_locator(NullLocator());ax.yaxis.set_minor_locator(NullLocator())
    ax.xaxis.set_major_locator(MaxNLocator(nbins=5,steps=[1,2,2.5,5,10]))
    ax.yaxis.set_major_locator(MaxNLocator(nbins=4,steps=[1,2,2.5,5,10]))
    ax.spines['top'].set_visible(False);ax.spines['right'].set_visible(False)
    ax.grid(axis='y',color=GRID,lw=0.5);ax.set_axisbelow(True)
    if limits:
        ax.set_xlim(*limits)
        start=config['periodic']['start']
        if limits[0]<start<limits[1]:ax.axvline(start,color='#B5C0C8',lw=0.65,ls=(0,(3,3)),zorder=0)


def save(fig, name, args, out):
    import matplotlib.pyplot as plt
    for fmt in args.formats:
        opts={'pil_kwargs':{'compression':'tiff_lzw'}} if fmt=='tiff' else {}
        fig.savefig(out/(name+'.'+fmt),dpi=args.dpi,facecolor='white',**opts)
    plt.close(fig)
    print('Saved figure:',name,flush=True)


def global_plot(d, config, args, out):
    plt=style();fig,ax=plt.subplots(figsize=(180/25.4,94/25.4));wind=ax.twinx()
    fig.subplots_adjust(left=0.105,right=0.88,bottom=0.17,top=0.76)
    header(fig,'Wind forcing and sediment transport',forcing_name(config)+' and simulated particle flux',
           f'Monodisperse | {config["dm"]*1e6:g} '+r'$\mu$m')
    # Flux is a native window average located at the window CENTER.
    line,=ax.plot(d['center'],d[args.flux]*1e3,color=COLORS[0],lw=0.8,label='Mass flux')
    wline,=wind.plot(d['time'],d[forcing_key(config)],color=WIND,lw=0.85,alpha=0.65,ls=(0,(4,3)),label=forcing_name(config))
    ax.set(xlabel=r'Time, $t$ (s)',ylabel=r'Mass flux, $Q$'+'\n'+r'($10^{-3}$ kg m$^{-1}$ s$^{-1}$)')
    wind.set_ylabel(forcing_axis(config),color=WIND)
    decorate(ax,config,args.time_range or [0,d['time'][-1]])
    wind.spines['top'].set_visible(False);wind.spines['left'].set_visible(False)
    wind.spines['right'].set_color('#C1C9CF');wind.tick_params(axis='y',colors=SECONDARY,length=3,width=0.6)
    from matplotlib.ticker import MaxNLocator
    wind.yaxis.set_major_locator(MaxNLocator(nbins=3,steps=[1,2,2.5,5,10]))
    # Keep the wind behind the transport trace, with independent physical units.
    ax.set_zorder(wind.get_zorder()+1);ax.patch.set_visible(False)
    limits=args.time_range or [0,d['time'][-1]]
    mask=(d['center']>=limits[0])&(d['center']<=limits[1])
    ax.set_ylim(*range_limits([d[args.flux][mask]*1e3],zero=True))
    fig.legend([line,wline],[line.get_label(),wline.get_label()],loc='lower left',
               bbox_to_anchor=(0.10,0.78),ncol=2,borderaxespad=0)
    save(fig,'forcing_flux',args,out)


def phase_plot(report, averaged, spec, config, args, out):
    plt=style();fig=plt.figure(figsize=(180/25.4,94/25.4))
    grid=fig.add_gridspec(1,2,width_ratios=[2.15,1],left=0.105,right=0.975,bottom=0.18,top=0.73,wspace=0.67)
    axes=[fig.add_subplot(grid[0,0]),fig.add_subplot(grid[0,1])]
    header(fig,'Response to periodic forcing',
           f'{report["window_start_s"]:g}–{report["window_end_s"]:g} s | {report["complete_cycles"]} complete cycles',
           f'Fundamental lag  {report["forcing_frequency_lag_deg"]:.1f}°  |  {report["forcing_frequency_lag_s"]:.3f} s')
    phase=np.array([r['phase_deg'] for r in averaged]);mean=np.array([r['Q_mean'] for r in averaged])*1e3
    sd=np.array([r['Q_cycle_sd'] for r in averaged])*1e3
    ax=axes[0];wind=ax.twinx()
    ax.fill_between(phase,mean-sd,mean+sd,color=COLORS[0],alpha=0.13,lw=0)
    line,=ax.plot(phase,mean,color=COLORS[0],lw=1.3,label='Flux mean ± cycle SD')
    wline,=wind.plot(phase,[r['air_pressure_U' if config.get('wind_driver')=='pressure' else 'ustar'] for r in averaged],color=WIND,ls=(0,(4,3)),lw=0.85,alpha=0.8,label='External forcing')
    ax.set(xlabel=r'Phase, $\theta$ (deg)',ylabel=r'Mass flux, $Q$'+'\n'+r'($10^{-3}$ kg m$^{-1}$ s$^{-1}$)',xlim=(0,360))
    wind.set_ylabel(forcing_axis(config),fontsize=8)
    wind.spines['top'].set_visible(False);wind.spines['left'].set_visible(False)
    wind.spines['right'].set_color('#C1C9CF');wind.tick_params(axis='y',colors=SECONDARY,labelsize=7)
    from matplotlib.ticker import MaxNLocator
    wind.yaxis.set_major_locator(MaxNLocator(nbins=3,steps=[1,2,2.5,5,10]))
    fig.legend([line,wline],[line.get_label(),wline.get_label()],loc='lower left',bbox_to_anchor=(0.10,0.79),ncol=2,borderaxespad=0)
    ax=axes[1];f,p=spec;T=report['forcing_period_s'];take=(f>0)&(f<=5/T)
    scale=p[take].max()
    normalized=p[take]/scale if scale>0 else p[take]
    ax.fill_between(f[take],0,normalized,color=COLORS[0],alpha=0.08,lw=0)
    ax.plot(f[take],normalized,color=COLORS[0],lw=1.1)
    ax.axvline(1/T,color='#9AA8B4',ls=(0,(3,3)),lw=0.7,zorder=0)
    ax.set(xlabel='Frequency (Hz)',ylabel='Relative PSD',xlim=(0,5/T),ylim=(0,1.18))
    period=report['flux_spectrum']['dominant_period_s']
    if np.isfinite(period):ax.text(0.97,0.93,f'T = {period:.2f} s',transform=ax.transAxes,ha='right',fontsize=8,color=COLORS[0])
    for a,title in zip(axes,['a   Phase-resolved response','b   Frequency content']):
        decorate(a,config);a.set_title(title,loc='left',fontsize=8.5,pad=9,color=INK)
    axes[0].set_xticks([0,90,180,270,360])
    save(fig,'period_phase',args,out)


def heights_overlay_plot(rows, meta, wt, wu, config, args, out):
    plt=style();fig,axes=plt.subplots(3,1,sharex=True,figsize=(180/25.4,170/25.4),layout='constrained')
    reference='z' if args.height_reference=='domain' else 'z-z_b'
    colors=height_colors(len(args.heights_mm))
    for j,h in enumerate(args.heights_mm):
        rs=[r for r in rows if abs(r['height_mm']-h)<1e-9];t=np.array([r['time_s'] for r in rs])
        if not np.all(np.diff(t)>0):raise ValueError('Nonmonotonic cached layer data')
        color=colors[j];ls=['-','--','-.',':'][j%4]
        label=rf'${reference}={h:g}$ mm'
        axes[0].plot(wt,wu[:,j],color=color,ls=ls,lw=0.9,label=label)
        key='Q_kg_m_s' if args.layer_flux=='integrated' else 'q_kg_m2_s'
        factor=1e3 if args.layer_flux=='integrated' else 1
        axes[1].plot(t,np.array([r[key] for r in rs])*factor,color=color,ls=ls,lw=0.75)
        key='Vx_m_s' if args.particle_velocity=='streamwise' else 'speed_m_s'
        velocity=np.array([r[key] for r in rs]);velocity[np.array([r['N'] for r in rs])<args.min_particles]=np.nan
        axes[2].plot(t,velocity,color=color,ls=ls,lw=0.75,marker='.',markersize=1.8)
    axes[0].set_ylabel(r'Wind speed, $U$ (m s$^{-1}$)')
    axes[1].set_ylabel(r'Layer flux, $Q_j$'+'\n'+r'($10^{-3}$ kg m$^{-1}$ s$^{-1}$)' if args.layer_flux=='integrated' else r'Flux density, $q_x$'+'\n'+r'(kg m$^{-2}$ s$^{-1}$)')
    axes[2].set_ylabel((r'Particle velocity, $V_x$' if args.particle_velocity=='streamwise' else r'Particle speed, $\langle|v|\rangle_m$')+'\n'+r'(m s$^{-1}$)')
    axes[2].set_xlabel(r'Time, $t$ (s)')
    limits=args.time_range or [0,max(r['time_s'] for r in rows)]
    for ax,tag in zip(axes,['(a)','(b)','(c)']):
        decorate(ax,config,limits);ax.text(0.015,0.92,tag,transform=ax.transAxes,fontweight='bold',bbox=dict(facecolor='white',edgecolor='none',pad=1))
    axes[0].legend(loc='lower center',bbox_to_anchor=(0.5,1.02),ncol=min(4,len(args.heights_mm)),frameon=False)
    save(fig,'height_resolved',args,out)


def height_cycle_figure(series, config, args, out):
    """A compact comparison plate: response curves plus sampling support."""
    from matplotlib.ticker import PercentFormatter
    plt=style();fig,axes=plt.subplots(2,2,sharex=True,figsize=(180/25.4,139/25.4))
    fig.subplots_adjust(left=0.105,right=0.975,bottom=0.11,top=0.77,wspace=0.38,hspace=0.42)
    colors=height_colors(len(series));s0=series[0]
    reference='height above settled bed' if args.height_reference=='bed' else 'height above domain floor'
    header(fig,'Height-resolved cycle response',
           f'{s0["window"][0]:g}–{s0["window"][1]:g} s | {s0["cycles"]} cycles | {reference}',
           f'Layer thickness  {args.thickness_mm:g} mm')
    handles=[]
    for j,s in enumerate(series):
        color=colors[j];marker=['o','s','^','D','v','P'][j%6]
        for ax,key,xkey in [(axes[0,0],'U','tw'),(axes[0,1],'Q','t'),(axes[1,0],'V','t'),(axes[1,1],'occupancy','t')]:
            x=np.asarray(s[xkey]);y=np.asarray(s[key])
            if len(x) and abs(x[0])<1e-6:x=np.r_[x,360.];y=np.r_[y,y[0]]
            line,=ax.plot(x,y,color=color,lw=1.05,marker=marker,markersize=2.7,
                         markerfacecolor='white',markeredgewidth=0.65,markevery=2,
                         label=f'{s["height"]:g} mm')
            if key=='U':handles.append(line)
    labels=[r'$U$ (m s$^{-1}$)',
            r'$Q_j$ ($10^{-3}$ kg m$^{-1}$ s$^{-1}$)' if args.layer_flux=='integrated' else r'$q_x$ (kg m$^{-2}$ s$^{-1}$)',
            r'$V_x$ (m s$^{-1}$)' if args.particle_velocity=='streamwise' else r'$\langle|v|\rangle_m$ (m s$^{-1}$)',
            'Occupied frames (%)']
    titles=['a   Actual wind speed','b   Layer mass flux','c   Particle velocity','d   Particle occupancy']
    for ax,title,label,key in zip(axes.flat,titles,labels,['U','Q','V','occupancy']):
        decorate(ax,config);ax.set_xlim(0,360);ax.set_xticks([0,90,180,270,360])
        ax.set_title(title,loc='left',fontsize=8.5,pad=9);ax.set_ylabel(label)
        if key=='occupancy':
            ax.set_ylim(0,1.08);ax.set_yticks([0,0.25,0.5,0.75,1])
            ax.yaxis.set_major_formatter(PercentFormatter(xmax=1,decimals=0,symbol=''))
        else:ax.set_ylim(*range_limits([s[key] for s in series],zero=True))
    fig.legend(handles,[h.get_label() for h in handles],loc='lower left',bbox_to_anchor=(0.10,0.83),
               ncol=min(6,len(handles)),borderaxespad=0)
    fig.supxlabel(r'Forcing phase, $\theta$ (deg)',fontsize=8.5,y=0.025)
    save(fig,'height_phase_average',args,out)


def height_facets(series, config, args, out, phase=False):
    """Raw samples in a quiet, consistently scaled small-multiple layout."""
    if phase:return height_cycle_figure(series,config,args,out)
    plt=style();n=len(series);colors=height_colors(n)
    fig,axes=plt.subplots(3,n,sharex=True,sharey='row',squeeze=False,figsize=(180/25.4,145/25.4))
    fig.subplots_adjust(left=0.105,right=0.975,bottom=0.10,top=0.83,wspace=0.22,hspace=0.30)
    reference='height above settled bed' if args.height_reference=='bed' else 'height above domain floor'
    dt=np.median(np.diff(series[0]['t']))
    header(fig,'Height-resolved transport',f'Fixed {reference} | layer thickness {args.thickness_mm:g} mm | sampling interval {dt:g} s','Raw time series')
    limits=args.time_range or [0,series[0]['end']]
    for j,s in enumerate(series):
        axes[0,j].set_title(f'{s["height"]:g} mm',fontsize=8.5,pad=9,color=colors[j],fontweight='semibold')
        for row,key,xkey in [(0,'U','tw'),(1,'Q','t'),(2,'V','t')]:
            ax=axes[row,j];x=np.asarray(s[xkey]);y=np.asarray(s[key])
            if row==2:ax.plot(x,y,ls='none',marker='.',markersize=1.8,color=colors[j],alpha=0.65)
            else:ax.plot(x,y,color=colors[j],lw=0.65 if row==1 else 0.8)
            decorate(ax,config,limits);ax.set_xticks(np.linspace(limits[0],limits[1],3))
            if not np.isfinite(y).any():ax.text(0.5,0.5,'No valid samples',transform=ax.transAxes,ha='center',va='center',fontsize=7,color=SECONDARY)
    flux_label=(r'Layer flux, $Q_j$'+'\n'+r'($10^{-3}$ kg m$^{-1}$ s$^{-1}$)') if args.layer_flux=='integrated' else (r'Flux density, $q_x$'+'\n'+r'(kg m$^{-2}$ s$^{-1}$)')
    velocity_label=(r'Particle velocity, $V_x$' if args.particle_velocity=='streamwise' else r'Particle speed, $\langle|v|\rangle_m$')+'\n'+r'(m s$^{-1}$)'
    for row,(key,label) in enumerate(zip(['U','Q','V'],[r'Wind speed, $U$'+'\n'+r'(m s$^{-1}$)',flux_label,velocity_label])):
        values=[]
        for s in series:
            t=np.asarray(s['tw'] if key=='U' else s['t']);y=np.asarray(s[key])
            values.append(y[(t>=limits[0])&(t<=limits[1])])
        axes[row,0].set_ylim(*range_limits(values,zero=True));axes[row,0].set_ylabel(label)
        axes[row,0].text(0.04,0.94,['a','b','c'][row],transform=axes[row,0].transAxes,
                         fontsize=8.5,fontweight='semibold',va='top',color=INK)
    fig.supxlabel(r'Time, $t$ (s)',fontsize=8.5,y=0.025)
    save(fig,'height_resolved',args,out)


def height_phase_statistics(rows, meta, wt, wu, config, args, out):
    """Equal-cycle means for U/Q; mass-pooled velocity, including empty Q=0.

    No temporal interpolation or filtering. Native samples are assigned to
    phase bins. Phase coordinates are mean observed sample phases, avoiding a
    half-bin display shift for coarse, phase-locked particle snapshots.
    """
    T=float(config['periodic']['period']);origin=float(config['periodic']['start'])
    particle_dt=float(meta['cadence_s']);wind_dt=float(np.median(np.diff(wt)))
    available=min(int(np.floor(T/particle_dt+1e-7)),int(np.floor(T/wind_dt+1e-7)))
    bins=args.height_phase_bins or min(20,available)
    latest=min(max(r['time_s'] for r in rows),wt[-1])
    lo,hi=args.analysis_window or (origin+args.discard_cycles*T,latest)
    lo=max(lo,origin,min(r['time_s'] for r in rows),wt[0]);hi=min(hi,latest)
    begin=origin+math.ceil((lo-origin)/T-1e-8)*T
    end=origin+math.floor((hi-origin)/T+1e-8)*T
    cycles=int(round((end-begin)/T))
    if cycles<3 or available<4:
        json_write(out/'height_phase_metadata.json',dict(status='unavailable',
            reason='Need >=3 complete cycles and >=4 native samples per forcing cycle',
            native_samples_per_cycle=available,complete_cycles=max(0,cycles)))
        print('Height phase figure skipped: insufficient complete cycles or temporal resolution.',flush=True)
        return None
    if bins>available or bins<4:
        raise ValueError(f'--height-phase-bins must be between 4 and {available}; no upsampling allowed')
    def assignment(t):
        t=np.asarray(t);take=(t>=begin-1e-9)&(t<end-1e-9)
        offset=(t[take]-begin)/T
        cycle=np.floor(offset+1e-8).astype(int)
        fraction=np.maximum(0.,offset-cycle)
        bi=np.minimum(bins-1,np.floor(fraction*bins+1e-8).astype(int))
        return take,cycle*bins+bi,fraction,bi
    def cycle_means(index,values):
        count=np.bincount(index,minlength=cycles*bins).reshape(cycles,bins)
        sums=np.bincount(index,weights=values,minlength=cycles*bins).reshape(cycles,bins)
        return np.divide(sums,count,out=np.full_like(sums,np.nan),where=count>0),count
    def mean_sd(a):
        mean=np.full(bins,np.nan);sd=np.full(bins,np.nan)
        for b in range(bins):
            v=a[:,b];v=v[np.isfinite(v)]
            if len(v):mean[b]=v.mean()
            if len(v)>1:sd[b]=v.std(ddof=1)
        return mean,sd
    def coordinates(frac,bi):
        count=np.bincount(bi,minlength=bins)
        return np.divide(np.bincount(bi,weights=frac,minlength=bins),count,
                         out=(np.arange(bins)+0.5)/bins,where=count>0)*360
    wtake,wi,wfrac,wbin=assignment(wt);wind_phase=coordinates(wfrac,wbin)
    table=[];series=[]
    for j,h in enumerate(args.heights_mm):
        rs=[r for r in rows if abs(r['height_mm']-h)<1e-9]
        t=np.array([r['time_s'] for r in rs]);take,index,frac,bi=assignment(t)
        selected=[r for r,ok in zip(rs,take) if ok]
        q=np.array([r['Q_kg_m_s'] for r in selected]);mass=np.array([r['M_kg_m2'] for r in selected])
        n=np.array([r['N'] for r in selected]);eligible=n>=args.min_particles
        qcycles,count=cycle_means(index,q);qmean,qsd=mean_sd(qcycles)
        ucycles,wcount=cycle_means(wi,wu[wtake,j]);umean,usd=mean_sd(ucycles)
        # Equal cycle weighting; empty or excluded samples contribute zero mass.
        mcycles,_=cycle_means(index,np.where(eligible,mass,0.))
        pqcycles,_=cycle_means(index,np.where(eligible,q,0.))
        speed=np.array([r['speed_m_s'] for r in selected])
        speed_momentum=np.zeros_like(mass)
        speed_momentum[eligible]=mass[eligible]*speed[eligible]
        pscycles,_=cycle_means(index,speed_momentum)
        vx=np.full(bins,np.nan);vmag=np.full(bins,np.nan)
        for b in range(bins):
            valid=np.isfinite(mcycles[:,b]);den=mcycles[valid,b].sum()
            if den>0:
                vx[b]=pqcycles[valid,b].sum()/den;vmag[b]=pscycles[valid,b].sum()/den
        phases=coordinates(frac,bi)
        occupancy=np.bincount(bi,weights=(n>0),minlength=bins)/np.maximum(1,np.bincount(bi,minlength=bins))
        sample_count=np.bincount(bi,minlength=bins)
        eligible_count=np.bincount(bi,weights=eligible,minlength=bins)
        for b in range(bins):
            table.append(dict(height_mm=h,phase_deg=phases[b],wind_phase_deg=wind_phase[b],
                U_mean_m_s=umean[b],U_cycle_sd_m_s=usd[b],Q_mean_kg_m_s=qmean[b],Q_cycle_sd_kg_m_s=qsd[b],
                q_mean_kg_m2_s=qmean[b]/(args.thickness_mm/1000),Vx_mass_pooled_m_s=vx[b],speed_mass_pooled_m_s=vmag[b],
                occupancy_fraction=occupancy[b],particle_samples=int(sample_count[b]),velocity_samples=int(eligible_count[b]),
                particle_cycles_observed=int(np.sum(count[:,b]>0)),wind_cycles_observed=int(np.sum(wcount[:,b]>0))))
        series.append(dict(height=h,tw=wind_phase,t=phases,U=umean,occupancy=occupancy,cycles=cycles,window=[begin,end],
            Q=qmean*1e3 if args.layer_flux=='integrated' else qmean/(args.thickness_mm/1000),
            V=vx if args.particle_velocity=='streamwise' else vmag))
    write_csv(out/'height_phase_average.csv',list(table[0]),table)
    json_write(out/'height_phase_metadata.json',dict(status='complete',window_start_s=begin,window_end_s=end,
        complete_cycles=cycles,phase_bins=bins,particle_cadence_s=particle_dt,wind_cadence_s=wind_dt,
        effective_bin_width_deg=360/bins,min_particles_for_velocity=args.min_particles,
        method='U and Q: equal-cycle means; V: sum of eligible cycle-mean particle momentum / sum of eligible cycle-mean particle mass.',
        notes=['Q includes empty samples as zero; velocity remains undefined if pooled mass is zero.',
               'Phase coordinates use observed mean sample phases; no temporal interpolation.',
               'Cycle SD is descriptive variability, not a confidence interval. SD is exported, not shaded in the clean figure.',
               'Occupancy fraction and contributing samples/cycles are exported for sparse layers.']))
    return series


def heights_plot(rows, meta, wt, wu, config, args, out):
    series=[]
    for j,h in enumerate(args.heights_mm):
        rs=[r for r in rows if abs(r['height_mm']-h)<1e-9]
        t=np.array([r['time_s'] for r in rs])
        if not np.all(np.diff(t)>0):raise ValueError('Nonmonotonic cached layer data')
        velocity=np.array([r['Vx_m_s'] if args.particle_velocity=='streamwise' else r['speed_m_s'] for r in rs])
        velocity[np.array([r['N'] for r in rs])<args.min_particles]=np.nan
        series.append(dict(height=h,t=t,tw=wt,end=max(r['time_s'] for r in rows),U=wu[:,j],V=velocity,
            Q=np.array([r['Q_kg_m_s']*1e3 if args.layer_flux=='integrated' else r['q_kg_m2_s'] for r in rs])))
    if args.height_layout=='facets':height_facets(series,config,args,out)
    else:heights_overlay_plot(rows,meta,wt,wu,config,args,out)
    phase_series=height_phase_statistics(rows,meta,wt,wu,config,args,out)
    if phase_series is not None:height_facets(phase_series,config,args,out,phase=True)
    windrows=[dict(time_s=float(t),height_mm=h,U_m_s=float(wu[i,j])) for i,t in enumerate(wt) for j,h in enumerate(args.heights_mm)]
    write_csv(out/'wind_at_heights.csv',['time_s','height_mm','U_m_s'],windrows)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('case',type=Path)
    p.add_argument('--tasks',nargs='+',choices=['global','phase','heights','extract'],default=['global','phase','heights'])
    p.add_argument('--flux',choices=FLUXES,default='Q_salt_fixed')
    p.add_argument('--analysis-window',nargs=2,type=float,metavar=('START','END'))
    p.add_argument('--discard-cycles',type=int,default=5)
    p.add_argument('--phase-bins',type=int,default=100)
    p.add_argument('--heights-mm',nargs='+',type=float,default=[0.5,1.5,3,5])
    p.add_argument('--thickness-mm',type=float,default=0.5)
    p.add_argument('--height-reference',choices=['bed','domain'],default='bed')
    p.add_argument('--layer-flux',choices=['integrated','density'],default='integrated')
    p.add_argument('--particle-velocity',choices=['streamwise','speed'],default='streamwise')
    p.add_argument('--min-particles',type=int,default=1)
    p.add_argument('--height-layout',choices=['facets','overlay'],default='facets',help='One height per column (default), or legacy overlapping curves')
    p.add_argument('--height-phase-bins',type=int,help='Adaptive by default: <=20 and no more than native samples per cycle')
    p.add_argument('--dump',default='grains.dump',help='grains.dump (0.05 s) or motion.dump (0.005 s; much larger)')
    p.add_argument('--layers-csv',type=Path,help='Optional cache CSV; if it or its metadata is missing, extract to the output directory automatically')
    p.add_argument('--rebuild-layers',action='store_true',help='Re-extract layers from the dump instead of reusing a cache (use after changing layer settings)')
    p.add_argument('--time-range',nargs=2,type=float,help='Plot limits only; does not change phase-analysis window')
    p.add_argument('--outdir',type=Path)
    p.add_argument('--formats',nargs='+',choices=['pdf','svg','png','tiff'],default=['pdf','svg','png'])
    p.add_argument('--dpi',type=int,default=600)
    args=p.parse_args();case=args.case.expanduser().resolve()
    numeric=args.heights_mm+[args.thickness_mm]
    if not np.isfinite(numeric).all() or args.thickness_mm<=0 or len(set(args.heights_mm))!=len(args.heights_mm):p.error('Invalid heights/thickness')
    for window in [args.analysis_window,args.time_range]:
        if window and (not np.isfinite(window).all() or window[0]<0 or window[1]<=window[0]):p.error('Require 0 <= START < END')
    if args.phase_bins<4 or args.discard_cycles<0 or args.min_particles<1 or args.dpi<150:p.error('Invalid sampling/plot settings')
    if args.height_phase_bins is not None and args.height_phase_bins<4:p.error('--height-phase-bins must be >=4')
    if (case/'INVALID_CASE.json').exists():
        raise ValueError(f'INVALID CASE: top contact in {case}')
    config=json.loads((case/'config.json').read_text())
    if config['diameter_min']!=config['diameter_max']:p.error('This script requires monodisperse particles')
    if config['periodic']['period']<=0 or config['periodic']['start']<0:p.error('Invalid forcing configuration')
    out=(args.outdir or case/'mono_analysis').resolve();out.mkdir(parents=True,exist_ok=True)
    d,error=read_transport(case,config,args.flux)
    manifest=dict(case=str(case),flux=args.flux,flux_definition=FLUXES[args.flux],transport_sha256=sha(case/'transport.csv'),
        script_sha256=sha(Path(__file__).resolve()),numpy_version=np.__version__,figure_theme='blue tonal / open axes / publication plate',
        config_sha256=sha(case/'config.json'),forcing_error_m_s=error,options=vars(args),
        notes=['No extra smoothing/decimation; flux plotted at native window centers.',
               'Wind u* is external command; U(z,t) is actual mean wind at a fixed height.',
               'Layer quantities are instantaneous dump samples; no-particle velocity is undefined.',
               'Phase is relative to the imposed-frequency sine; dominant PSD peak may be a harmonic.',
               'Layer wind is vertically interpolated at centers; particle flux averages a finite layer.'])
    manifest['options']={k:str(v) if isinstance(v,Path) else v for k,v in vars(args).items()}
    if 'global' in args.tasks:global_plot(d,config,args,out)
    if 'phase' in args.tasks:
        report,avg,spec=phase_analysis(d,config,args,out);phase_plot(report,avg,spec,config,args,out)
    if 'heights' in args.tasks or 'extract' in args.tasks:
        rows,meta,cache_path,cache_action=obtain_layers(case,config,args,out)
        manifest['layer_metadata']=meta
        manifest['layers_cache_path']=str(cache_path);manifest['layers_cache_action']=cache_action
        manifest['layers_csv_sha256']=sha(cache_path)
        if 'heights' in args.tasks:
            wt,wu=wind_heights(case,config,args);heights_plot(rows,meta,wt,wu,config,args,out)
            manifest['wind_profiles_sha256']=sha(case/'transport_profiles.csv')
    captions = {
        'forcing_flux': f"External friction velocity and {FLUXES[args.flux]} versus transport time. Flux is the native output-window average plotted at its window center. No additional smoothing is applied. The two vertical axes have different units.",
        'period_phase': "(a) Phase-averaged mass flux and prescribed friction velocity over complete forcing cycles. The shaded band is the standard deviation between cycles, not a confidence interval. (b) Linearly detrended, Hann-windowed flux power spectral density, normalized by its plotted maximum. The dashed line marks the prescribed forcing frequency. Reported lag is the forcing-frequency harmonic phase lag, not the separation between waveform peaks.",
        'height_resolved': f"Rows show actual mean wind speed, signed instantaneous layer flux, and mass-weighted particle {'streamwise velocity' if args.particle_velocity=='streamwise' else 'speed magnitude'}. {'Each column is a different height; y-axis scales are shared within each row. Velocity is shown as unconnected samples.' if args.height_layout=='facets' else 'Each color identifies one height.'} Layers have thickness {args.thickness_mm:g} mm. Heights are referenced to {'the fixed post-settling p99 surface' if args.height_reference=='bed' else 'the domain floor'}. Native sampling is retained without smoothing. Empty-layer velocity is undefined.",
        'height_phase_average': "Phase-averaged height-resolved response: (a) actual wind speed, (b) layer mass flux or flux density, (c) mass-weighted particle velocity or speed, and (d) the fraction of sampled frames containing at least one mobile particle in each layer. Blue shades and marker shapes identify fixed heights. U and Q are equal-cycle means in native phase bins. Q includes zero-flux empty samples. Velocity is computed from pooled eligible particle momentum and mass, rather than an unweighted average of sparse instantaneous velocities; eligibility is controlled by min-particles. Coordinates are mean observed sample phases; periodic closure repeats the first phase for display only. No temporal interpolation or smoothing is applied. The analysis window, native phase resolution, occupancy and sample counts are exported in the accompanying data."
    }
    for name,caption in captions.items():
        if config.get('wind_driver')=='pressure':
            caption=caption.replace('External friction velocity',forcing_name(config)).replace('prescribed friction velocity',forcing_name(config).lower())
        if {'forcing_flux':'global','period_phase':'phase','height_resolved':'heights','height_phase_average':'heights'}[name] in args.tasks:
            (out/(name+'_caption.txt')).write_text(caption+'\n',encoding='utf-8')
    json_write(out/'analysis_manifest.json',manifest)
    print('Analysis finished:',out,flush=True)


if __name__=='__main__':
    main()
