#!/usr/bin/env python3
"""生成单个 DEM 算例的 LAMMPS 输入文件；只依赖 Python 标准库。

使用顺序：先执行 new 生成初态和沉降输入，完成沉降后再执行 finish。
finish 会依据实际沉降床面生成有风输运和 checkpoint 续算输入。
"""
import subprocess,sys
import argparse,hashlib,json,math,pathlib,random,shutil,statistics
# 运行脚本与编译包是相邻目录；哈希记录同时覆盖两边的项目源码。
ROOT=pathlib.Path(__file__).resolve().parent
PROJECT_ROOT=ROOT.parent
PACKAGE_ROOT=PROJECT_ROOT/'build_package'
SOURCE_FILES=[PROJECT_ROOT/'run_local.py',PACKAGE_ROOT/'build.sh',PACKAGE_ROOT/'tools/air_calibrate.cpp',ROOT/'calibrate_upper.py',PACKAGE_ROOT/'vendor/lammps/src/GRANULAR/pair_granular.h',
              PACKAGE_ROOT/'vendor/lammps/src/GRANULAR/pair_granular.cpp',*sorted((PACKAGE_ROOT/'src').glob('*.cpp')),
              *sorted((PACKAGE_ROOT/'src').glob('*.h')),
              *(ROOT/name for name in ('prepare.py','run.sh','analyze.py','analyze_motion.py','analyze_branches.py','diagnostics/mesh65.py','diagnostics/settle651.py','diagnostics/validity652.py','diagnostics/shelter_checks.py','diagnostics/upper_checks.py','check_periodic.py','diagnostics/__init__.py','diagnostics/branch_events.py','diagnostics/motion_profiles.py'))]

# dm 是名义直径，后两项是各类颗粒直径相对 dm 的下/上界。
GRAIN_PRESETS={'poly200':(2e-4,.8,1.2),
               'mono200':(2e-4,1.,1.),
               'poly300':(3e-4,260/300,340/300),
               'mono300':(3e-4,1.,1.),
               'poly700':(7e-4,660/700,740/700),
               'mono700':(7e-4,1.,1.)}
# poly 组以 15 μm 的名义直径标准差确定对数宽度；截断后实际标准差略小。
GRAIN_NOMINAL_STD_M=15e-6

def truncated_log_mean(mu,sigma,lo,hi):
    """返回截断后 d/dm 的期望；mu、sigma 均以 ln(d/dm) 定义。"""
    normal=statistics.NormalDist()
    a=(math.log(lo)-mu)/sigma;b=(math.log(hi)-mu)/sigma
    return math.exp(mu+.5*sigma*sigma)*(normal.cdf(b-sigma)-normal.cdf(a-sigma))/(normal.cdf(b)-normal.cdf(a))

def grain_distribution(dm,lo,hi):
    """按颗粒数定义分布，并校准截断后的算术平均直径为 dm。"""
    if lo==hi:
        return dict(kind='monodisperse',weighting='number',sigma_ln=0.,mu_ln_ratio=0.,
                    mean_diameter_target_m=dm,nominal_diameter_std_m=0.)
    sigma=math.sqrt(math.log1p((GRAIN_NOMINAL_STD_M/dm)**2))
    left=math.log(lo)-4*sigma;right=math.log(hi)+4*sigma
    for _ in range(64):
        mid=(left+right)/2
        if truncated_log_mean(mid,sigma,lo,hi)<1:left=mid
        else:right=mid
    return dict(kind='truncated_lognormal',weighting='number',sigma_ln=sigma,
                mu_ln_ratio=(left+right)/2,log_variable='ln(d/dm)',
                nominal_diameter_std_m=GRAIN_NOMINAL_STD_M,
                mean_definition='arithmetic mean after truncation',
                mean_diameter_target_m=dm,sampling='conditional_inverse_cdf')

def grain_diameter_sampler(r,grain):
    """条件逆 CDF 抽样，不把超界颗粒夹到端点；mono 保留原随机数消耗。"""
    dm=grain['dm'];distribution=grain['grain_distribution']
    if distribution['kind']=='monodisperse':return lambda:r.uniform(1.,1.)*dm
    mu=distribution['mu_ln_ratio'];sigma=distribution['sigma_ln']
    normal=statistics.NormalDist()
    lower=normal.cdf((math.log(grain['diameter_min']/dm)-mu)/sigma)
    upper=normal.cdf((math.log(grain['diameter_max']/dm)-mu)/sigma)
    def sample():
        while True:
            probability=lower+(upper-lower)*r.random()
            diameter=dm*math.exp(mu+sigma*normal.inv_cdf(probability))
            if grain['diameter_min']<=diameter<=grain['diameter_max']:return diameter
    return sample

def grain_sample_statistics(sizes,dm):
    """初始床颗粒的按个数统计；sigma_ln_sample 是截断后的实际离散度。"""
    return dict(count=len(sizes),mean_m=statistics.fmean(sizes),std_m=statistics.pstdev(sizes),
                min_m=min(sizes),max_m=max(sizes),
                sigma_ln_sample=statistics.pstdev(math.log(d/dm) for d in sizes))

def add_grain_arguments(parser):
    """poly 采用名义直径标准差 15 μm 的截断对数正态；mono 与注入颗粒固定直径。"""
    parser.add_argument('--grain-preset',choices=GRAIN_PRESETS,default='poly200',
                        help='poly200: 160-240 um (default); mono200: 200 um; poly300: 260-340 um; '
                             'mono300: 300 um; poly700: 660-740 um; mono700: 700 um; '
                             'poly: truncated lognormal, nominal diameter std 15 um '
                             '(sigma_ln approx 0.0749/0.0500/0.0214 for 200/300/700 um); '
                             'injected grains use the nominal diameter')

def grain_settings(a):
    """按粒径联动几何、接触截断与邻居 skin；输入输出仍采用 SI 单位。"""
    preset=getattr(a,'grain_preset','poly200')
    dm,lo,hi=GRAIN_PRESETS[preset]
    return dict(grain_preset=preset,dm=dm,diameter_min=lo*dm,diameter_max=hi*dm,
                grain_distribution=grain_distribution(dm,lo,hi),
                pair_cutoff=hi*dm,neighbor_skin=.6*dm,impact_overlap=1.25*dm)

def add_motion_arguments(parser):
    """单算例与扫描共用的运动诊断选项；诊断逐步进行，every 只控制写盘。"""
    parser.add_argument('--no-motion',action='store_true',help='disable passive motion diagnostics')
    parser.add_argument('--motion-every','--motion-count-every',type=int,default=10000,help='instantaneous state-count interval, in steps')
    parser.add_argument('--motion-dump-every',type=int,help='full trajectory interval in DEM steps (periodic default: 5 ms); 0 disables it')
    parser.add_argument('--motion-dump-window',type=float,nargs=2,metavar=('START_S','END_S'),help='save full motion frames in this transport time interval')
    parser.add_argument('--motion-events',choices=('compact','full','off'),help='periodic default compact; full retains micro events')
    parser.add_argument('--motion-hop-dm',type=float,default=1.,help='saltation minimum rise / individual diameter')
    parser.add_argument('--motion-speed',type=float,default=.01,help='rest/creep speed boundary, m/s')
    parser.add_argument('--motion-vz',type=float,default=.01,help='minimum upward launch/downward impact speed, m/s')
    parser.add_argument('--motion-memory',type=float,default=.002,help='impact/rebound attribution window, seconds')
    parser.add_argument('--motion-min-flight',type=float,default=.0001,help='minimum resolved flight duration, seconds')
    parser.add_argument('--motion-criteria',choices=('v3','legacy'),help='default v3 for periodic or extended runs')
    parser.add_argument('--origin-model',choices=('evidence','legacy'),help='default evidence for motion v3')
    parser.add_argument('--origin-chain-s',type=float,help='max delay for A to B to C, default min(0.2 ms, memory), 0 disables relay')
    parser.add_argument('--origin-approach',type=float,default=.01,help='minimum normal approach and incoming speed in m/s')
    parser.add_argument('--origin-work-factor',type=float,default=1.,help='wind work threshold in units of 0.5 m speed_min^2')
    parser.add_argument('--motion-support-cos',type=float,default=.15)
    parser.add_argument('--motion-support-on',type=float,default=.05,help='minimum upward support / mg for acquisition')
    parser.add_argument('--motion-support-off',type=float,default=.02,help='minimum upward support / mg for retention')
    parser.add_argument('--motion-support-fraction',type=float,default=.9)
    parser.add_argument('--motion-gap-s',type=float,help='bridge gaps strictly shorter than this, default min(0.1 ms, flight threshold)')
    parser.add_argument('--motion-gap-dm',type=float,default=.1)
    parser.add_argument('--motion-creep-window',type=float,help='window in s, default 0.005 in v3 or 0.02 in legacy')
    parser.add_argument('--motion-creep-net-dm',type=float,help='minimum horizontal net displacement / grain diameter per window')
    parser.add_argument('--motion-creep-coherence',type=float,default=.7,help='minimum horizontal net displacement / path length')
    parser.add_argument('--motion-creep-depth-dm',type=float,default=1.5,help='maximum depth below settled reference / grain diameter (proxy)')

def motion_settings(a):
    """固定本次运行的判据；这些是可做敏感性检验的操作性定义。"""
    result=dict(enabled=not a.no_motion,every=a.motion_every,hop_dm=a.motion_hop_dm,
                speed_m_s=a.motion_speed,vz_m_s=a.motion_vz,memory_s=a.motion_memory,
                min_flight_s=a.motion_min_flight,creep_window_s=a.motion_creep_window,
                creep_net_dm=a.motion_creep_net_dm,creep_coherence=a.motion_creep_coherence,
                creep_depth_dm=a.motion_creep_depth_dm,schema=2)
    periodic=getattr(a,'gust_amplitude',0)>0 or getattr(a,'wind_driver',None)=='pressure'
    extended=periodic or a.motion_events is not None
    criteria=a.motion_criteria or ('v3' if extended else 'legacy')
    v3=criteria=='v3'
    extended=extended or v3
    result['criteria']=criteria
    if result['creep_window_s'] is None:result['creep_window_s']=.005 if v3 else .02
    if result['creep_net_dm'] is None:result['creep_net_dm']=.25 if v3 else .5
    if v3:
        gap=min(.0001,a.motion_min_flight) if a.motion_gap_s is None else a.motion_gap_s
        if not (0<=a.motion_support_cos<=1 and 0<=a.motion_support_off<=a.motion_support_on
                and math.isfinite(a.motion_support_on) and 0<a.motion_support_fraction<=1
                and 0<=gap<=a.motion_min_flight and gap<result['creep_window_s']
                and 0<=a.motion_gap_dm and math.isfinite(a.motion_gap_dm)):
            raise ValueError('Invalid contact force, direction, occupancy or gap parameters')
        result.update(support_cos=a.motion_support_cos,support_on=a.motion_support_on,
                      support_off=a.motion_support_off,support_fraction=a.motion_support_fraction,
                      gap_s=gap,gap_dm=a.motion_gap_dm,
                      profile_edges_dm=[-1.5,-1,0,.5,1,2,3,5,10,20,40,60,100],
                      profile_reference='settled_surface_p99',slip_cuts=[.2,.8])
    origin=a.origin_model or ('evidence' if v3 else 'legacy')
    if origin=='evidence':
        chain=min(.0002,a.motion_memory) if a.origin_chain_s is None else a.origin_chain_s
        if not v3 or not (0<=chain<=a.motion_memory and (chain==0 or chain>=a.dt)
                          and math.isfinite(a.origin_approach) and a.origin_approach>0
                          and math.isfinite(a.origin_work_factor) and a.origin_work_factor>0):
            raise ValueError('Origin evidence requires motion v3 and valid chain, approach and work thresholds')
        result.update(origin_model=origin,origin_schema=4,origin_chain_s=chain,
                      origin_approach=a.origin_approach,origin_work_factor=a.origin_work_factor)
    else:result['origin_model']='legacy'
    trace=a.motion_dump_every
    if trace is None:
        if not math.isfinite(a.dt) or a.dt<=0:
            raise ValueError('dt must be positive and finite')
        trace=max(1,math.floor(.005/a.dt+.5)) if periodic else a.motion_every
    if trace<0:
        raise ValueError('motion-dump-every must be nonnegative')
    if a.motion_dump_window:
        lo,hi=a.motion_dump_window
        if not (trace>0 and math.isfinite(hi) and 0<=lo<hi):
            raise ValueError('motion-dump-window requires enabled frames and finite 0 <= START < END')
    result.update(dump_every=trace,dump_window=a.motion_dump_window)
    if extended:
        result.update(event_schema=3,event_mode=a.motion_events or 'compact',branch_every=1000)
    if result['every']<1 or any(not math.isfinite(result[k]) or result[k]<=0 for k in
           ('hop_dm','speed_m_s','vz_m_s','memory_s','min_flight_s',
            'creep_window_s','creep_net_dm','creep_coherence','creep_depth_dm')):
        raise ValueError('Motion interval and thresholds must be finite and positive')
    if result['memory_s']<result['min_flight_s'] or result['min_flight_s']<a.dt:
        raise ValueError('Require motion-memory >= motion-min-flight >= dt')
    if result['creep_window_s']<a.dt or result['creep_coherence']>1:
        raise ValueError('Require creep-window >= dt and 0 < creep-coherence <= 1')
    return result

def periodic_settings(a):
    """背景摩阻风速、正弦振幅、周期与绝对输运起始时刻，均为 SI 单位。"""
    result=dict(amplitude=getattr(a,'gust_amplitude',0.),
                period=getattr(a,'gust_period',2.),start=getattr(a,'gust_start',0.))
    if (not math.isfinite(a.ustar) or not all(math.isfinite(v) for v in result.values())
        or not 0<=result['amplitude']<a.ustar or result['period']<=0 or result['start']<0):
        raise ValueError('Require finite ustar>gust-amplitude>=0, gust-period>0, gust-start>=0')
    pressure=getattr(a,'wind_driver','stress')=='pressure'
    B=getattr(a,'pressure_amplitude',None)
    if pressure:
        if result['amplitude'] or B is None or not math.isfinite(B) or B<=0:
            raise ValueError('Pressure driver requires --pressure-amplitude B>0 and zero gust amplitude')
        result['pressure_amplitude']=B
    elif B is not None:raise ValueError('--pressure-amplitude requires --wind-driver pressure')
    return result

def add_periodic_arguments(parser):
    parser.add_argument('--wind-driver',choices=('pressure','stress'),default='stress',
                        help='pressure gradient or V6.3 top stress (legacy CLI default)')
    parser.add_argument('--pressure-amplitude',type=float,help='B in m/s, external velocity perturbation')
    parser.add_argument('--target-ref-amplitude',type=float,
                        help='optional clean reference U first harmonic in m/s at constant cycle mean top stress')
    parser.add_argument('--dem-top-m',type=float,help='particle upper boundary above box origin, m')
    parser.add_argument('--air-cells',type=int,choices=(518,1036),
                        help='V6.5 area coupling, 0.30 m top, default 518, refinement 1036')
    parser.add_argument('--air-top-m',type=float,help='stress forcing plane above box origin, m')
    parser.add_argument('--wind-ref-m',type=float,help='fixed probe height above initial air floor, m (default 0.010)')
    parser.add_argument('--gust-amplitude',type=float,default=0.,
                        help='sinusoidal friction-velocity amplitude in m/s; 0 keeps constant wind')
    parser.add_argument('--gust-period',type=float,default=2.,help='sinusoidal period in seconds')
    parser.add_argument('--gust-start',type=float,default=0.,
                        help='absolute transport time in seconds at which the sinusoid starts; settling is excluded')

def generate(a):
    """创建全新算例目录，写入颗粒初态、配置和沉降阶段输入。"""
    motion=motion_settings(a)
    periodic=periodic_settings(a)
    pressure='pressure_amplitude' in periodic
    strength=periodic.get('pressure_amplitude',periodic['amplitude'])
    grain=grain_settings(a);dm=grain['dm']
    startup=getattr(a,'startup','impact')
    bed_drag=getattr(a,'bed_drag',None) or ('exposed' if startup=='fluid' else 'center')

    # Explicit --wind-alpha selects the archived filtered model. Never silently
    # reinterpret an old alpha as the Newton step length.
    requested=getattr(a,'wind_solver',None)
    solver=requested or ('legacy' if a.wind_alpha is not None else 'unsteady' if strength>0 else 'coupled')
    surface=getattr(a,'bed_surface',None) or ('sliced' if solver!='legacy' and not a.fixed_bed else 'grid')
    if not getattr(a,'bed_drag',None) and surface=='sliced' and solver!='legacy':
        bed_drag='sheltered'
    if getattr(a,'air_boundary',None) not in (None,'dynamic_offset') or (
            getattr(a,'air_boundary',None) is not None and bed_drag!='sheltered'):
        raise ValueError('Only dynamic_offset is supported for sheltered drag')
    controls=[getattr(a,k,None) for k in ('air_offset_dm','shelter_dm','shelter_strips')]
    if bed_drag=='sheltered':
        if surface!='sliced' or solver=='legacy':
            raise ValueError('Sheltered drag needs sliced coupled/unsteady')
        offset,reach,strips=[x if x is not None else default for x,default in zip(controls,(0.,1.5,12))]
        mode='dynamic_offset'
        if not (-.5<=offset<=.5 and 0<=reach<=3 and isinstance(strips,int) and 4<=strips<=128):
            raise ValueError('Require air offset [-.5,.5]d, shelter [0,3]d, 4 to 128 strips')
    elif any(x is not None for x in controls):
        raise ValueError('Air offset and shelter controls require --bed-drag sheltered')
    if a.fixed_bed and surface!='grid':
        raise ValueError('Sliced and interpolated beds require a dynamic bed')
    spacing=getattr(a,'bed_dz_dm',None)
    threshold=getattr(a,'bed_phi',None)
    if surface!='sliced' and (spacing is not None or threshold is not None):
        raise ValueError('--bed-dz-dm and --bed-phi require --bed-surface sliced')
    spacing=.125 if spacing is None else spacing
    threshold=.10 if threshold is None else threshold
    if not .025<=spacing<=.5 or not 0<threshold<1:
        raise ValueError('Require bed spacing in [0.025,0.5] d and 0 < bed phi < 1')
    if solver!='legacy' and a.wind_alpha is not None:
        raise ValueError('--wind-alpha only applies to --wind-solver legacy')
    tol=getattr(a,'wind_tol',None)
    limit=getattr(a,'wind_max_evals',None)
    if solver=='legacy' and (tol is not None or limit is not None):
        raise ValueError('Iteration controls require --wind-solver coupled or unsteady')
    tol=1e-6 if tol is None else tol
    limit=40 if limit is None else limit
    if solver not in ('legacy','coupled','unsteady') or not 0<tol<1 or not 2<=limit<=1000:
        raise ValueError('Invalid solver, tolerance (0,1) or evaluation limit [2,1000]')
    upper=solver=='unsteady' and bed_drag=='sheltered'
    if pressure and (not upper or periodic['period']<4*a.dt*1000):
        raise ValueError('Pressure requires sheltered unsteady and at least 4 output samples per period')
    dem_top,air_top,ref_height=[getattr(a,k,None) for k in ('dem_top_m','air_top_m','wind_ref_m')]
    if not upper and any(x is not None for x in (dem_top,air_top,ref_height)):
        raise ValueError('V6.3 upper boundary needs unsteady sheltered wind')
    target=getattr(a,'target_ref_amplitude',None)
    if target is not None and (not upper or not math.isfinite(target) or target<=0 or strength<=0):
        raise ValueError('Target needs positive U amplitude and periodic driving')
    default_top=(120 if a.preset=='smoke' else 1000)*dm
    dem_top=default_top if dem_top is None else dem_top
    cells=getattr(a,'air_cells',None)
    if air_top is None and (cells is not None or (upper and a.preset=='paper')):air_top=.30
    air_top=default_top if air_top is None else air_top
    if upper and air_top==.30 and cells is None:cells=518
    if cells and getattr(a,'dem_top_m',None) is None:dem_top=air_top
    if cells is not None:
        if not (cells in (518,1036) and upper and air_top==.30 and dem_top==air_top):
            raise ValueError('--air-cells requires 518 or 1036, unsteady sheltered, coincident 0.30 m DEM and air tops')
        if a.dz_dm is not None and a.dz_dm!=1:
            raise ValueError('V6.5 uses fixed cell faces. Remove --dz-dm and select --air-cells')
    ref_height=.01 if ref_height is None else ref_height
    if upper and (not all(math.isfinite(x) and x>0 for x in (dem_top,air_top,ref_height))
            or air_top<=max(100*dm,ref_height) or dem_top<15*dm):
        raise ValueError('Invalid V6.3 heights. Air must cover fixed probe and 100d above the bed.')
    out=pathlib.Path(a.out).resolve()
    out.mkdir(parents=True,exist_ok=False)
    smoke=a.preset=='smoke'
    # smoke 缩小颗粒数和计算域，仅检查运行链路；paper 使用正式扫描配置。
    # 长度、时间、质量和力均采用 SI 单位。
    c=dict(preset=a.preset,seed=a.seed,ustar=a.ustar,**grain,rho_p=2650.,rho_air=1.225,mu_air=1.8702e-5,
           Lx=(24 if smoke else 200)*dm,Ly=8*dm,Lz=dem_top,
           N_mobile=a.particles if a.particles is not None else (240 if smoke else 30000),
           dt=a.dt,kn=157.,kt=52.,friction=.3,restitution=a.restitution,
           contact_status='restitution is reconstruction choice; SI damping mapping unresolved',
           settle_seconds=a.settle if a.settle is not None else (.08 if smoke else .5),
           transport_seconds=a.seconds if a.seconds is not None else (.02 if smoke else 10.),
           wind_every=a.wind_every,wind_solver=solver,
           wind_alpha=(.1 if a.wind_alpha is None else a.wind_alpha) if solver=='legacy' else None,
           wind_tol=tol if solver!='legacy' else None,wind_max_evals=limit if solver!='legacy' else None,
           dz=(.0001*518/cells if cells else dm*a.dz_dm),
           dynamic_bed=not a.fixed_bed,z0=dm/30,
           startup=startup,bed_drag=bed_drag,bed_surface=surface,
           n_impactors=0 if startup=='fluid' else (4 if smoke else 20),impact_vx=1.,impact_vz=-1.,
           output_steps=1000,dump_steps=1000 if smoke else 100000,restart_steps=200000,
           checkpoint_mode=getattr(a,'checkpoint_mode',None) or ('rolling' if strength>0 else 'history'),
           motion=motion,periodic=periodic,
           interpretation='exploratory DEM-plus-mean-wind test of normalized flux peak; not a validated physical reproduction')
    if surface=='sliced':
        c['bed_model']=dict(version=6,dz_dm=spacing,phi=threshold,confirm_dm=.5,
                            sampling='wind_update_endpoint',method='sphere_slices')
    if bed_drag=='sheltered':
        c['bed_model'].update(version=6.2,role='diagnostic_phi_and_half_bulk_feedback')
        c['air_boundary']=mode
        c['shelter']=dict(version=2,air_reference=mode,air_offset_dm=offset,
                          reach_dm=reach,strips=strips,axis='+x',combination='max_opacity_union')
    if solver=='unsteady':
        c['air_model']=dict(version=5,top='prescribed_stress_rho_ustar_squared',bottom=mode if bed_drag=='sheltered' else 'no_slip_at_h0',
                            integrator='backward_euler',exchange='accumulated_drag_impulse',
                            air_dt=c['dt']*c['wind_every'],kappa=0.4,initial='clean_air_equilibrium')
    if upper:
        c['wind_driver']='pressure' if pressure else 'stress'
        c['upper']=dict(version=64,dem_top_m=dem_top,air_top_m=air_top,ref_height_m=ref_height,
                        calibration='parallel_clean_column_fixed_initial_floor',
                        waveform='constant_top_pressure_kick' if pressure else 'squared_sine_exact_impulse')
        if target is not None:
            c['pilot_request']=dict(target=target,base=c['ustar'],amplitude=strength)
        c['air_model'].update(version=6.4,top='constant_rho_ustar_squared' if pressure else 'exact_mean_prescribed_stress_rho_ustar_squared')
        if cells:
            c['upper'].update(version=65,lid_rule='sphere_surface',lid_action='abort_first_contact',
                              invalid_marker='INVALID_CASE.json',air_cells=cells,mesh='smooth_300mm',dz_m=None,
                              dz_min_m=.0001*518/cells,dz_max_m=.002*518/cells)
            c['air_model'].update(version=6.5,drag_sampling='visible_area_mean',
                                  reaction='visible_area_overlap',mesh='smooth_300mm')
    if c['N_mobile']<1 or c['ustar']<=0 or c['dt']<=0 or not 0<c['restitution']<1:
        raise ValueError('particles, ustar, dt positive; restitution in (0,1)')
    if c['wind_every']<1 or c['output_steps']%c['wind_every'] or (solver=='legacy' and not 0<c['wind_alpha']<=1) or not (math.isfinite(c['dz']) and c['dz']>0):
        raise ValueError('wind_every must divide 1000; alpha in (0,1]; dz positive')
    # 用最小颗粒的接触时间约束 dt，避免输入时间步明显过大。
    mmin=c['rho_p']*math.pi*c['diameter_min']**3/6
    tc=math.sqrt(mmin/2/157)*math.sqrt(math.pi**2+math.log(c['restitution'])**2)
    if c['dt']>tc/20:raise ValueError(f'dt must be <= {tc/20:g} s (tc/20)')
    r=random.Random(a.seed);dm=c['dm'];Lx,Ly=c['Lx'],c['Ly'];atoms=[]
    sample_diameter=grain_diameter_sampler(r,c)
    # type 1 是冻结的粗糙底层；球体可互相重叠，但 LAMMPS 排除 type 1-1 接触力。
    # 该床面几何是本实现的重建选择，并非作者原始输入。
    nx=round(Lx/(.9*dm));ny=round(Ly/(.9*dm))
    for iy in range(ny):
        for ix in range(nx):
            atoms.append((1,sample_diameter(),((ix+.5+.5*(iy%2))*Lx/nx)%Lx,
                          (iy+.5)*Ly/ny,(.5+r.uniform(-.08,.08))*dm))
    c['N_fixed']=len(atoms);c['hbase']=.8*dm
    # type 2 是可动床颗粒；同一种子在不同风速下复用相同初始排布。
    nx=int(Lx/(1.4*dm));ny=int(Ly/(1.4*dm));layer=nx*ny
    slots=list(range(math.ceil(c['N_mobile']/layer)*layer));r.shuffle(slots)
    for cell in slots[:c['N_mobile']]:
        iz,rem=divmod(cell,layer);iy,ix=divmod(rem,nx)
        atoms.append((2,sample_diameter(),((ix+.5+r.uniform(-.04,.04))*Lx/nx)%Lx,
                      ((iy+.5+r.uniform(-.04,.04))*Ly/ny)%Ly,(2.5+1.4*iz+r.uniform(-.04,.04))*dm))
    if max(p[4]+p[1]/2 for p in atoms)>c['Lz']-10*dm:raise ValueError('initial pour too tall')
    if cells:
        # Only the gravity stage uses the compact box. No particle remapping.
        top=max(z+d/2 for _,d,_,_,z in atoms)
        nsteps=round(c['settle_seconds']/c['dt'])
        if nsteps<20:raise ValueError('Too few settling steps to test the tail')
        cap=min(c['Lz'],math.ceil((top+max(20*dm,.25*top))/dm)*dm)
        stride=max(1,min(round(.001/c['dt']),nsteps//20))
        c['settling_control']=dict(version=651,pour_top_m=top,box_top_m=cap,
            steps=nsteps,stride=stride,tail_steps=min(nsteps//4,round(.02/c['dt'])),
            rms_limit_mps=.005,mean_z_range_d=.02,surface_range_d=.1)
    c['grain_sample_statistics']={name:grain_sample_statistics([p[1] for p in atoms if p[0]==kind],dm)
                                  for kind,name in ((1,'fixed_bed'),(2,'mobile_bed'))}
    # initial.data 为 LAMMPS atom_style sphere 的初始颗粒文件。
    with (out/'initial.data').open('w',newline='\n') as f:
        f.write(f'Kamath-inspired reconstruction; seed {a.seed}\n\n{len(atoms)} atoms\n3 atom types\n\n0 {Lx:.17g} xlo xhi\n0 {Ly:.17g} ylo yhi\n0 {c["Lz"]:.17g} zlo zhi\n\nAtoms # sphere\n\n')
        for i,(t,d,x,y,z) in enumerate(atoms,1):f.write(f'{i} {t} {d:.17g} 2650 {x:.17g} {y:.17g} {z:.17g}\n')
    c['initial_sha256']=hashlib.sha256((out/'initial.data').read_bytes()).hexdigest()
    (out/'config.json').write_text(json.dumps(c,indent=2)+'\n')
    # 接触参数用于沉降；后续从 restart 读取接触历史，不重新定义 pair_style。
    pair=f'pair_style granular\npair_coeff * * hooke {c["kn"]} {c["restitution"]} tangential linear_history {c["kt"]} 1.0 {c["friction"]} damping coeff_restitution cutoff {c["pair_cutoff"]:.17g}\n'
    common=f'neighbor {c["neighbor_skin"]:.17g} bin\nneigh_modify delay 0 every 1 check yes exclude type 1 1\ncomm_modify vel yes\n'
    compact=c.get('settling_control')
    shrink=monitor=''
    ceiling='fix top mobile wall/reflect zhi EDGE units box'
    precision=''
    if compact:
        shrink=f"change_box all z final 0 {compact['box_top_m']:.17g} units box"
        ceiling='# Empty headroom only. Escaped grains invalidate the bed.'
        precision=' format float %.17g'
        stride=compact['stride']
        monitor=f"""variable v2 atom vx*vx+vy*vy+vz*vz
variable tip atom z+radius
compute settle_mean mobile reduce ave v_v2 z
compute settle_peak mobile reduce max v_v2 v_tip
fix watch mobile ave/time {stride} 1 {stride} c_settle_mean[1] c_settle_mean[2] c_settle_peak[1] c_settle_peak[2] file settling_history.dat format " %.17g" """
    base=f'''units si
atom_style sphere
boundary p p f
newton off
processors * 1 1
read_data initial.data
{shrink}
group bed type 1
group mobile type 2 3
{pair}{common}fix integrate mobile nve/sphere
fix gravity mobile gravity 9.81 vector 0 0 -1
fix immobile bed freeze
{ceiling}
{monitor}
timestep {c['dt']}
compute ke_mobile mobile ke
thermo 10000
thermo_style custom step time atoms c_ke_mobile
thermo_modify lost error
run {round(c['settle_seconds']/c['dt'])}
# Keep contact history indexed by the neighbor list from the last step.
write_restart settled.restart noinit
write_dump all custom settled.dump id type diameter x y z vx vy vz modify sort id{precision}
'''
    (out/'in.settle.lmp').write_text(base)
    # 有风输运输入需等待实际沉降高度，因此此阶段只写沉降输入及溯源文件。
    (out/'common.contact.lmp').write_text(pair+common)
    (out/'SOURCE_HASHES.json').write_text(json.dumps({p.relative_to(PROJECT_ROOT).as_posix():hashlib.sha256(p.read_bytes()).hexdigest() for p in SOURCE_FILES},indent=2)+'\n')
    return out

def shelter_input(c,skin):
    if c.get('bed_drag')!='sheltered':return '',''
    s=c['shelter'];offset,reach,k=s['air_offset_dm'],s['reach_dm'],s['strips']
    if not (c['bed_surface']=='sliced' and c['wind_solver'] in ('unsteady','coupled')
            and s['version']==2 and -.5<=offset<=.5 and 0<=reach<=3 and isinstance(k,int) and 4<=k<=128):
        raise ValueError('Invalid shelter configuration. Use the original version to continue older simulations.')
    diam=max(c['dm'],c['diameter_max'])
    cutoff=math.hypot(reach*c['dm'],diam)+skin+1e-8*c['dm']
    if (c.get('air_boundary')!='dynamic_offset' or s.get('air_reference')!='dynamic_offset'
            or c.get('air_model',{}).get('bottom','dynamic_offset')!='dynamic_offset'):
        raise ValueError('Only dynamic_offset is supported. Start a new case from the settled bed.')
    motion=c.get('motion',{})
    stride=motion.get('dump_every',motion.get('every',0)) if motion.get('enabled') else 0
    ref=s.get('half_reference_override',0.)
    suffix=f" boundary dynamic_offset {ref:.17g} {stride}"
    return f" {offset:.17g} {reach:.17g} {k} {diam:.17g}"+suffix, f" cutoff {cutoff:.17g}" if reach else ''

def finish(out):
    """读取 settled.dump，检查沉降门槛，再生成输运与续算输入。"""
    out=pathlib.Path(out)
    if (out/'INVALID_CASE.json').exists():
        raise ValueError('INVALID CASE: cannot regenerate transport in a failed directory')
    c=json.loads((out/'config.json').read_text())
    # 配置驱动输运和续算输入；旧配置缺少此项时仍按恒定风生成。
    driver=c.get('periodic',dict(amplitude=0.,period=2.,start=0.))
    if (not all(math.isfinite(driver[k]) for k in ('amplitude','period','start'))
        or not math.isfinite(c['ustar']) or not 0<=driver['amplitude']<c['ustar']
        or driver['period']<=0 or driver['start']<0):
        raise ValueError('Invalid periodic driver in config.json')
    pressure=c.get('wind_driver')=='pressure'
    if pressure!=('pressure_amplitude' in driver) or (pressure and (driver['amplitude']!=0 or
            not math.isfinite(driver['pressure_amplitude']) or driver['pressure_amplitude']<=0
            or c.get('upper',{}).get('version') not in (64,65) or driver['period']<4*c['dt']*c['output_steps'])):
        raise ValueError('Invalid V6.4 pressure configuration')
    suffix=upper_suffix=solver_suffix=''
    startup=c.get('startup','impact')
    drag=c.get('bed_drag','center')
    surface=c.get('bed_surface','grid')
    if (startup not in ('fluid','impact') or (startup=='fluid')!=(c['n_impactors']==0)
        or drag not in ('center','exposed','sheltered') or surface not in ('grid','interpolated','sliced')
        or (not c['dynamic_bed'] and surface!='grid')):
        raise ValueError('Inconsistent startup or near-bed configuration')
    if (drag=='sheltered')!=('shelter' in c):raise ValueError('Inconsistent shelter configuration')
    extra,comm=shelter_input(c,c.get('neighbor_skin',.6*c['dm']))
    if (drag,surface)!=('center','grid'):
        args=''
        if surface=='sliced':
            b=c['bed_model']
            if b['version']!=(6.2 if drag=='sheltered' else 6) or not .025<=b['dz_dm']<=.5 or not 0<b['phi']<1:
                raise ValueError('Invalid V6 bed settings')
            args=f" {b['dz_dm']:.17g} {b['phi']:.17g}"
        suffix=f' nearbed {drag} {surface}'+args+extra+suffix
    # 兼容复制过来的旧版 200 μm 配置，其文件中尚未记录这些联动参数。
    solver=c.get('wind_solver','legacy')
    if solver in ('unsteady','coupled'):
        if c.get('wind_alpha') is not None or not 0<c['wind_tol']<1 or not 2<=c['wind_max_evals']<=1000:
            raise ValueError('Invalid coupled wind settings')
        solver_suffix=f" {solver} {c['wind_tol']:.17g} {c['wind_max_evals']}"
        alpha_slot=1.0  # unused compatibility slot for the original fix syntax
    elif solver=='legacy':
        alpha_slot=c['wind_alpha']
    else:raise ValueError('Unknown solver')
    skin=c.get('neighbor_skin',.6*c['dm'])
    overlap=c.get('impact_overlap',1.25*c['dm'])
    # settled.dump 只有一帧；第 9 行是 ITEM: ATOMS 后的列名。
    lines=(out/'settled.dump').read_text().splitlines();header=lines[8].split()[2:]
    rows=[dict(zip(header,map(float,l.split()))) for l in lines[9:]]
    mobile=[p for p in rows if p['type']==2];bed=[p for p in rows if p['type']==1]
    rms=math.sqrt(sum(p['vx']**2+p['vy']**2+p['vz']**2 for p in mobile)/len(mobile))
    # 用移动颗粒上表面高度的 99% 分位数代表沉降后的床面，排除极少数离群颗粒。
    zs=sorted(p['z']+p['diameter']/2 for p in mobile)
    report=dict(rms_speed=rms,settled_gate_passed=rms<.005,
                mobile_surface_p99=zs[int(.99*(len(zs)-1))],mobile_surface_max=max(zs),
                fixed_surface_mean=sum(p['z']+p['diameter']/2 for p in bed)/len(bed),
                nominal_delta_dm=15*c['N_mobile']/30000*(200*8*(c['dm']**2)/(c['Lx']*c['Ly'])))
    report['measured_p99_depth_dm']=(report['mobile_surface_p99']-report['fixed_surface_mean'])/c['dm']
    if 'settling_control' in c:
        from diagnostics.settle651 import check_bed
        report.update(check_bed(out,c,lines,bed,mobile,report))
    (out/'settling.json').write_text(json.dumps(report,indent=2)+'\n')
    # 未达到速度门槛时停止，避免把仍在沉降的床层当成输运初态。
    if not report['settled_gate_passed']:
        raise RuntimeError('Bed not settled. Check settling.json and increase --settle in a NEW case.')
    h0=max(c['hbase'],report['mobile_surface_p99']-.5*c['dm'])
    # 动态床面模式以粗糙底层为下界；C++ fix 随后按连续低速颗粒层更新 h0。
    # 固定床面模式则使用这里由沉降结果确定的 h0。
    zseed=report['mobile_surface_max']+10*c['dm']
    # 主通量 Q_salt_fixed 使用固定统计高度，避免动态 h0 改变统计口径。
    if drag=='sheltered':
        ref=report['mobile_surface_p99']+c['shelter']['air_offset_dm']*c['dm']
        c['shelter']['p99_plus_offset_m']=ref
    c['saltation_zcut']=report['mobile_surface_p99']+0.5*c['dm']
    wall='fix top mobile wall/reflect zhi EDGE units box'
    if 'upper' in c:
        b=c['upper']
        if b['version'] in (64,65) and c.get('wind_driver') not in ('pressure','stress'):
            raise ValueError('Missing V6.4 driver')
        if (solver!='unsteady' or drag!='sheltered' or b['version'] not in (63,64,65) or
            b['dem_top_m']!=c['Lz'] or b['waveform']!=('constant_top_pressure_kick' if pressure else 'squared_sine_exact_impulse')):
            raise ValueError('Invalid periodic driver or geometry')
        ref=c['shelter']['p99_plus_offset_m']
        zref=ref+b['ref_height_m']
        lid=b['air_top_m']
        if not all(math.isfinite(x) and x>0 for x in (lid,b['ref_height_m'],c['dz'])):
            raise ValueError('Invalid air grid')
        graded=b['version']==65
        if graded:
            n=b['air_cells']
            if (lid!=.30 or n not in (518,1036) or b['mesh']!='smooth_300mm' or c['Lz']>lid
                    or c['air_model'].get('reaction')!='visible_area_overlap' or c['dz']!=.0001*518/n):
                raise ValueError('Inconsistent V6.5 geometry or coupling')
        else:n=math.ceil(lid/c['dz']-1e-10)
        last_center=lid-(.001*518/n if graded else .5*lid/n)
        if not 2<=n<=1000000 or max(zref,ref+100*c['dm'],report['mobile_surface_max'])>last_center:
            raise ValueError('Air column must resolve reference, grains and 100d probes')
        if c['n_impactors'] and zseed+2*c['dm']>=min(c['Lz'],last_center):
            raise ValueError('Impactors beyond resolved domain')
        b.update(z_ref_m=zref,initial_floor_m=ref,air_cells=n,dz_m=None if graded else lid/n)
        if 'pilot_request' in c:
            if (out/'transport.csv').exists():
                raise ValueError('Cannot re-calibrate a started case')
            req=c['pilot_request']
            if 'pilot_result' not in c:
                # Use this bed's measured height. A failed calibration stops before transport.
                (out/'config.json').write_text(json.dumps(c,indent=2)+'\n')
                raw=subprocess.check_output([sys.executable,str(ROOT/'calibrate_upper.py'),'--case',str(out),
                    '--ustar',str(req['base']),'--pressure-amplitude' if pressure else '--gust-amplitude',str(req['amplitude']),
                    '--target-ref-amplitude',str(req['target'])],text=True)
                c['pilot_result']=json.loads(raw)
            fit=c['pilot_result']
            if ((graded and fit.get('air_cells')!=n) or fit.get('wind_driver','stress')!=c.get('wind_driver','stress') or fit['period_s']!=driver['period'] or fit['z_ref_m']!=zref or fit['air_top_m']!=lid or
                abs(fit['U_ref_A1_mps']-req['target'])>.001*req['target'] or
                not math.isclose(fit['mean_top_Pa'],c['rho_air']*(req['base']**2+(0. if pressure else .5*req['amplitude']**2)))):
                raise ValueError('Inconsistent reference calibration')
            c['ustar']=fit['ustar']
            driver['amplitude']=fit['gust_amplitude']
            if pressure:driver['pressure_amplitude']=fit['pressure_amplitude']
            report['pilot_result']=fit
        upper_suffix=f" upper{b['version']} {lid:.17g} {zref:.17g}"
        if graded:
            if b.get('lid_action')!='abort_first_contact' or b.get('lid_rule')!='sphere_surface':
                raise ValueError('Regenerate this case with V6.5.2 before transport')
            if c['Lz']!=lid or 'settling_control' not in c:
                raise ValueError('V6.5.2 requires the unified lid and a checked settling history')
            upper_suffix=f" upper652 {lid:.17g} {zref:.17g} {n}"
        wall='# The wind fix handles the upper boundary. upper652 aborts on first surface contact.'
    if pressure:
        suffix+=f" pressure {driver['pressure_amplitude']:.17g} {driver['period']:.17g} {driver['start']:.17g}"
    elif driver['amplitude']>0:
        suffix+=f" sine {driver['amplitude']:.17g} {driver['period']:.17g} {driver['start']:.17g}"
    suffix+=upper_suffix+solver_suffix
    (out/'config.json').write_text(json.dumps(c,indent=2)+'\n')
    initial=f'''read_restart settled.restart
neighbor {skin:.17g} bin
neigh_modify delay 0 every 1 check yes exclude type 1 1
comm_modify vel yes
fix restore_bed bed freeze
fix restore_motion mobile nve/sphere
# 在插入冲击颗粒前，先恢复 granular 接触历史。
run 0
unfix restore_motion
unfix restore_bed
reset_timestep 0
'''
    if 'settling_control' in c:
        initial+=f"change_box all z final 0 {c['Lz']:.17g} units box\n"
    if c['n_impactors']>0:
        initial+=f'''region impact block 0 {c['Lx']} 0 {c['Ly']} {zseed} {zseed+2*c['dm']} units box
create_atoms 3 random {c['n_impactors']} {c['seed']+31} impact overlap {overlap:.17g} maxtry 10000
set type 3 diameter {c['dm']}
set type 3 density {c['rho_p']}
group impactors type 3
velocity impactors set {c['impact_vx']} 0 {c['impact_vz']}
'''
    initial+='group mobile type 2 3\n'
    for cont in (False,True):
        # 普通输运从 settled.restart 开始；续算从指定 checkpoint/final.restart 开始。
        pre='variable restartfile index final.restart\nvariable moresteps index 1000000\nread_restart ${restartfile}\n' if cont else initial
        # pair 参数由 restart 恢复；再次发出 pair_style 会破坏接触历史。
        motion=c.get('motion',{'enabled':False})
        motion_fix=motion_dump=''
        if motion['enabled']:
            if motion.get('schema',1)!=2:
                raise ValueError('Schema-1 motion case: create a new case for schema-2 criteria; do not regenerate old production inputs')
            motion_fix=(f"fix motion mobile aeolian/motion wind {report['mobile_surface_p99']:.17g} "
                        f"{motion['hop_dm']} {motion['speed_m_s']} {motion['vz_m_s']} "
                        f"{motion['memory_s']} {motion['min_flight_s']} {motion['every']} {c['dm']} motion "
                        f"{motion['creep_window_s']} {motion['creep_net_dm']} {motion['creep_coherence']} {motion['creep_depth_dm']}\n")
            if motion.get('event_schema')==3:
                motion_fix=motion_fix.rstrip()+f" branch {c['saltation_zcut']:.17g} {motion['branch_every']} {motion['event_mode']}\n"
            v3=motion.get('criteria')=='v3'
            if v3:
                fields=('support_cos','support_on','support_off','support_fraction','gap_s','gap_dm')
                motion_fix=motion_fix.rstrip()+' motion_v3 '+' '.join(str(motion[k]) for k in fields)+'\n'
                if motion.get('origin_model')=='evidence':
                    params=('origin_chain_s','origin_approach','origin_work_factor')
                    motion_fix=motion_fix.rstrip()+' evidence_v4 '+' '.join(str(motion[k]) for k in params)+'\n'
            columns=list(range(1,19))
            if v3:columns.extend([61,62,63,65,66,69])
            shelter_columns=' f_wind[1] f_wind[2] f_wind[3]' if drag=='sheltered' else ''
            # Original raw columns stay in the same order.
            dump_every=motion.get('dump_every',motion['every'])
            motion_dump=(f"dump motion_trace all custom {dump_every} motion.dump "
                         "id type diameter xu yu z vx vy vz omegax omegay omegaz "
                         + ' '.join(f'f_motion[{i}]' for i in columns)+shelter_columns+'\n'
                         'dump_modify motion_trace sort id append yes format float %.17g\n')
            names=('state','origin','contacts','support','takeoff_step','rise_m','impact_step','partner_id',
                   'drag_x_N','drag_z_N','contact_x_N','contact_z_N','air_steps',
                   'creep_net_dm','creep_coherence','creep_window_s','creep_ready','creep_near_bed')
            if v3:names+=('geom_support','support_mg','contact_slip','gap_candidate','bed_supported_steps','support_fraction')
            if shelter_columns:names+=('clear_fraction','effective_fraction','wind_sample_z_m')
            motion_dump+=''.join(f'dump_modify motion_trace colname {13+i} {name}\n' for i,name in enumerate(names))
            if not dump_every:
                motion_dump=''
            elif motion.get('dump_window'):
                lo,hi=motion['dump_window']
                first=math.ceil(lo/c['dt']-1e-8);last=math.floor(hi/c['dt']+1e-8)
                motion_dump=f'variable skip_trace equal "(step<{first})||(step>{last})"\n'+motion_dump+'dump_modify motion_trace skip v_skip_trace\n'
        checkpoints='checkpoint.A.restart checkpoint.B.restart' if c.get('checkpoint_mode')=='rolling' else 'checkpoint.*.restart'
        text=f'''units si
atom_style sphere
boundary p p f
newton off
processors * 1 1
{pre}neighbor {skin:.17g} bin
neigh_modify delay 0 every 1 check yes exclude type 1 1
comm_modify vel yes{comm}
fix integrate mobile nve/sphere
fix gravity mobile gravity 9.81 vector 0 0 -1
# wind 必须位于 freeze 前，才能记录固定床颗粒的接触反力。
fix wind mobile kamath/wind {c['ustar']} {c['rho_air']} {c['mu_air']} {c['dm']} {h0 if not c['dynamic_bed'] else c['hbase']} {c['dz']} {c['wind_every']} {alpha_slot} {c['output_steps']} {int(c['dynamic_bed'])} {c['z0']} transport {c['saltation_zcut']}{suffix}
{motion_fix}fix immobile bed freeze
{wall}
timestep {c['dt']}
thermo {c['dump_steps']}
thermo_style custom step time atoms ke
thermo_modify lost error
    # 所有轨迹帧写入同一个 grains.dump；续算时在文件末尾追加。
    dump grains all custom {c['dump_steps']} grains.dump id type diameter xu y z vx vy vz
    dump_modify grains sort id append yes
{motion_dump}restart {c['restart_steps']} {checkpoints}
run {'${moresteps}' if cont else round(c['transport_seconds']/c['dt'])}
# Do not reorder MPI atoms before serializing the granular neighbor history.
write_restart final.restart noinit
'''
        (out/('in.continue.lmp' if cont else 'in.transport.lmp')).write_text(text)
    return report

def reuse_settled(out, source):
    """复用已沉降的同一床层，校验初态和接触参数后生成有风输入。"""
    out=pathlib.Path(out).resolve();source=pathlib.Path(source).resolve()
    if (out/'INVALID_CASE.json').exists():
        raise ValueError('INVALID CASE: cannot prepare a failed directory')
    c=json.loads((out/'config.json').read_text());old=json.loads((source/'config.json').read_text())
    settle_keys=('seed','dm','rho_p','Lx','Ly','Lz','N_mobile','dt','kn','kt',
                 'friction','restitution','settle_seconds','N_fixed','hbase','initial_sha256','settling_control')
    mismatched=[key for key in settle_keys if c.get(key)!=old.get(key)]
    # Historical Windows beds may have a CRLF initial file. Verify its
    # original digest before accepting an otherwise byte-identical LF file.
    if mismatched==['initial_sha256'] and (source/'initial.data').is_file():
        raw=(source/'initial.data').read_bytes()
        fresh=(out/'initial.data').read_bytes()
        if (hashlib.sha256(raw).hexdigest()==old['initial_sha256'] and
                hashlib.sha256(fresh).hexdigest()==c['initial_sha256'] and
                raw.replace(b'\r\n',b'\n')==fresh.replace(b'\r\n',b'\n')):
            c['settled_source_initial_sha256']=old['initial_sha256']
            mismatched=[]
    if mismatched:raise ValueError(f'Settled bed differs from this case: {mismatched}')
    previous=json.loads((source/'settling.json').read_text())
    if not previous['settled_gate_passed']:
        raise ValueError('Source bed did not pass its settling gate')
    names=['settled.restart','settled.dump']
    if 'settling_control' in c:
        names.append('settling_history.dat')
        for name in names:
            if hashlib.sha256((source/name).read_bytes()).hexdigest()!=previous['sha256'][name]:
                raise ValueError('Source bed changed after settling: '+name)
    for name in names:
        shutil.copy2(source/name,out/name)
    c['settled_source_restart_sha256']=hashlib.sha256((out/'settled.restart').read_bytes()).hexdigest()
    (out/'config.json').write_text(json.dumps(c,indent=2)+'\n')
    return finish(out)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);sub=p.add_subparsers(dest='command',required=True)
    g=sub.add_parser('new');g.add_argument('out');g.add_argument('--preset',choices=['paper','smoke'],default='paper')
    g.add_argument('--checkpoint-mode',choices=('rolling','history'),help='alternate two periodic checkpoints or keep every numbered checkpoint')
    g.add_argument('--seed',type=int,default=20261007);g.add_argument('--ustar',type=float,default=.30)
    g.add_argument('--particles',type=int);g.add_argument('--seconds',type=float);g.add_argument('--settle',type=float)
    g.add_argument('--dt',type=float,default=5e-7);g.add_argument('--restitution',type=float,default=.55)
    g.add_argument('--wind-every',type=int,default=20);g.add_argument('--wind-alpha',type=float,help='legacy filter only, implies --wind-solver legacy')
    g.add_argument('--wind-solver',choices=('unsteady','coupled','legacy'),help='default unsteady for periodic runs, coupled for constant forcing. --wind-alpha selects legacy')
    g.add_argument('--wind-tol',type=float,help='relative stress residual, default 1e-6')
    g.add_argument('--wind-max-evals',type=int,help='maximum evaluations including line search, default 40')
    g.add_argument('--dz-dm',type=float,default=1);g.add_argument('--fixed-bed',action='store_true')
    g.add_argument('--startup',choices=('impact','fluid'),default='impact',
                   help='impact injects projectiles, fluid starts from the settled bed without injection')
    g.add_argument('--bed-drag',choices=('center','exposed','sheltered'),
                   help='default sheltered for sliced coupled/unsteady, exposed and center reproduce prior cases')
    g.add_argument('--air-offset-dm',type=float,help='P99 reference offset in d, default 0')
    g.add_argument('--shelter-dm',type=float,help='upstream reach in d, default 1.5, 0 disables screening')
    g.add_argument('--shelter-strips',type=int,help='projection strips, default 12, range 4 to 128')
    g.add_argument('--bed-surface',choices=('sliced','grid','interpolated'),
                   help='sliced by default for dynamic coupled/unsteady. Other choices reproduce old cases')
    g.add_argument('--bed-dz-dm',type=float,help='independent bed mesh spacing in d, default .125')
    g.add_argument('--bed-phi',type=float,help='volume fraction for the bed interface, default .1')
    add_grain_arguments(g)
    add_motion_arguments(g)
    add_periodic_arguments(g)
    f=sub.add_parser('finish');f.add_argument('out')
    r=sub.add_parser('reuse-settled');r.add_argument('out');r.add_argument('source')
    a=p.parse_args()
    if a.command=='new':print(generate(a))
    elif a.command=='finish':print(json.dumps(finish(a.out),indent=2))
    else:print(json.dumps(reuse_settled(a.out,a.source),indent=2))
