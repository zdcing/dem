"""Clean-air pilot. No DEM, no editing of config files, no feedback controller."""
import argparse,json,math,subprocess,sys
from pathlib import Path

def tune(evaluate,u,a,target,pressure=False):
    # Only search the requested forcing envelope. Preserve mean top traction
    # rho*(u^2 + a^2/2) for stress, rho*u^2 for pressure.
    high=evaluate(u,a)
    if target is None:return high
    if not 0<target<=high['U_ref_A1_mps']:
        raise ValueError('Target must be positive and within the pilot envelope. Maximum tested U_ref amplitude = '+str(high['U_ref_A1_mps']))
    lo,hi=0.,a
    left,right=0.,high['U_ref_A1_mps']
    if right==target:return high
    for i in range(18):
        x=lo+(hi-lo)*(target-left)/(right-left)
        row=evaluate(u if pressure else math.sqrt(u*u+.5*(a*a-x*x)),x)
        val=row['U_ref_A1_mps']
        if abs(val-target)<=.001*target:return row
        if not left<val<right:raise ValueError('Non-monotone or unresolved calibration')
        if val<target:lo,left=x,val
        else:hi,right=x,val
    raise ValueError('Target not converged')

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--wind-driver',choices=('pressure','stress'))
    p.add_argument('--pressure-amplitude',type=float,help='external velocity perturbation amplitude B, m/s')
    p.add_argument('--case',type=Path,help='finished V6.3/V6.4 input directory, uses measured initial geometry')
    p.add_argument('--floor-m',type=float,help='required without --case, absolute initial air floor')
    for opt in ('air-top-m','wind-ref-m','ustar','gust-amplitude','target-ref-amplitude','max-dt'):
        p.add_argument('--'+opt,type=float)
    p.add_argument('--air-cells',type=int,choices=[518,1036])
    p.add_argument('--periods',nargs='+',type=float)
    p.add_argument('--exe',type=Path,default=Path(__file__).resolve().parents[1]/'build_package/build'/('air_calibrate.exe' if sys.platform=='win32' else 'air_calibrate'))
    a=p.parse_args()
    if a.case:
        from diagnostics.validity652 import require_valid
        require_valid(a.case)
        c=json.loads((a.case/'config.json').read_text())
        b=c['upper']
        if a.floor_m is not None:p.error('Use the measured floor from --case or supply --floor-m alone')
        h=b['initial_floor_m']
    else:
        if a.floor_m is None:p.error('Supply --case or --floor-m')
        h=a.floor_m
        c=dict(dm=.0002,dz=.0002,rho_air=1.225,mu_air=1.8702e-5,z0=.0002/30,wind_tol=1e-6,
               wind_max_evals=40,ustar=.412,periodic=dict(amplitude=.103,period=1.))
        b=dict(air_top_m=.2,ref_height_m=.01)
    driver=a.wind_driver or c.get('wind_driver','stress')
    pressure=driver=='pressure'
    if a.case and driver!=c.get('wind_driver','stress'):p.error('Use a matching case or --floor-m')
    if pressure and a.gust_amplitude is not None or not pressure and a.pressure_amplitude is not None:
        p.error('Use only the amplitude corresponding to the selected driver')
    if pressure and not a.case:
        b['air_top_m']=.30
        c['ustar']=math.sqrt(.412**2+.5*.103**2)
    H=a.air_top_m if a.air_top_m is not None else b['air_top_m']
    cells=b['air_cells'] if b.get('version')==65 else None
    if a.case and a.air_cells is not None and cells!=a.air_cells:p.error('Use the mesh stored in the case')
    if not a.case:
        if a.air_cells is not None and a.air_top_m is None:H=.30
        cells=a.air_cells or (518 if H==.30 else None)
    if cells and H!=.30:p.error('V6.5 requires air top 0.30 m')
    ref=a.wind_ref_m if a.wind_ref_m is not None else b['ref_height_m']
    u=a.ustar if a.ustar is not None else c['ustar']
    A=a.gust_amplitude if a.gust_amplitude is not None else c['periodic']['amplitude']
    if pressure:
        A=a.pressure_amplitude if a.pressure_amplitude is not None else c['periodic'].get('pressure_amplitude',.1)
    # The stress transfer at high frequency is sensitive to the diffusion time step.
    # Use a finer grid in time for target matching than for exploratory scans.
    default_dt=.000125 if a.target_ref_amplitude is not None else .0005
    maxdt=a.max_dt if a.max_dt is not None else default_dt
    if not a.exe.is_file():p.error('Build first using build_package/build.sh')
    for T in a.periods or [c['periodic']['period']]:
        def evaluate(base,amp):
            args=[H,c['dz'],h,h+ref,c['dm'],c['rho_air'],c['mu_air'],c['z0'],T,base,amp,maxdt,c['wind_tol'],c['wind_max_evals']]
            if pressure:args.append('pressure')
            if cells:args.append(cells)
            result=subprocess.run([str(a.exe.resolve()),*map(str,args)],capture_output=True,text=True)
            if result.returncode:raise ValueError(result.stderr or 'Check heights, resolution, positive period, dt, and 0 <= amplitude < base')
            m,ur,lag,wall,u5,dt,k,err=map(float,result.stdout.split())
            return dict(period_s=T,air_cells=cells or math.ceil(H/c['dz']-1e-10),wind_driver=driver,ustar=base,gust_amplitude=0. if pressure else amp,
                        pressure_amplitude=amp if pressure else 0.,
                        mean_top_Pa=c['rho_air']*(base**2+(0. if pressure else .5*amp**2)),
                        floor_m=h,air_top_m=H,z_ref_m=h+ref,U_ref_mean_mps=m,U_ref_A1_mps=ur,
                        U_ref_lag_deg=lag if ur>1e-12 else None,wall_A1_Pa=wall,U_5d_A1_mps=u5,
                        dt_s=dt,cycles=int(k),end_profile_change_mps=err,target_ref_A1_mps=a.target_ref_amplitude)
        print(json.dumps(tune(evaluate,u,A,a.target_ref_amplitude,pressure),allow_nan=False),flush=True)
if __name__=='__main__':main()
