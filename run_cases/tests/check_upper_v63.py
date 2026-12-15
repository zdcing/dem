"""Exercise the real top reflection and a partial-window restart, independently of DEM contacts."""
import argparse,csv,tempfile,subprocess,math,sys,json
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from diagnostics import upper_checks

def check(exe,pressure=False):
    with tempfile.TemporaryDirectory() as temp:
        root=Path(temp)
        def run(folder,script,ok=True):
            folder.mkdir(exist_ok=True)
            (folder/'in.test').write_text(script)
            p=subprocess.run([str(exe),'-in','in.test'],cwd=folder,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
            if (p.returncode==0)!=ok:raise RuntimeError(p.stdout[-1300:])
            return p.stdout
        d=.0002
        atoms=[]
        for i in range(36):
            for k in range(14):
                z=(.5+(i+.5)/36+k)*d
                atoms.append(f'{len(atoms)+1} 1 {d} 2650 {(i%6+.5)*d} {(i//6+.5)*d} {z}')
        # One mobile particle, one reflection at the shared top plane.
        atoms.append(f'{len(atoms)+1} 2 {d} 2650 .0006 .0006 .0299989')
        (root/'bed').write_text('\n'.join(['lid test\n',f'{len(atoms)} atoms','2 atom types\n',
            '0 .0012 xlo xhi','0 .0012 ylo yhi','0 .03 zlo zhi\n','Atoms # sphere\n',*atoms])+'\n')
        start='units si\natom_style sphere\nboundary p p f\nnewton off\n'
        init=start+'read_data ../bed\ngroup mobile type 2\nvelocity mobile set .1 0 1\n'
        body="""timestep 5e-7
fix integrate mobile nve/sphere
fix wind mobile kamath/wind .412 1.225 1.8702e-5 .0002 .00033 .0002 20 1 100 1 .000006666666666666667 transport .0031 nearbed sheltered sliced .125 .1 0 0 12 .0002 boundary dynamic_offset 0 0 sine .103 .002 .000013 upper63 .03 .013 unsteady 1.e-6 40
"""
        if pressure:body=body.replace('sine .103','pressure .103').replace('upper63','upper64')
        base=root/'base';split=root/'split'
        run(base,init+body+'run 600\n')
        run(split,init+body+'run 57\nwrite_restart state\n')
        resume=start+'read_restart state\n'+body+'run 543\n'
        assert b'height differs' in run(split,resume.replace('.03 .013 ','.03 .014 '),False)
        if pressure:
            assert b'wind driver differs' in run(split,resume.replace('pressure .103','sine .103'),False)
            assert b'Periodic driver differs' in run(split,resume.replace('pressure .103','pressure .100'),False)
        run(split,resume)
        def rows(folder):
            with (folder/'transport.csv').open() as f:return [{k:float(v) for k,v in r.items()} for r in csv.DictReader(f)]
        a,b=rows(base),rows(split)
        assert len(a)==len(b)==6
        c=dict(periodic=dict(amplitude=0 if pressure else .103,start=.000013,period=.002),ustar=.412,rho_air=1.225)
        for r,s in zip(a,b):
            assert abs(r['air_J_top']-upper_checks.impulse(c,r['time'],r['window_s']))<1e-15
            if pressure:
                U=lambda t:.103*math.sin(2*math.pi*max(t-.000013,0)/.002)
                du=U(r['time'])-U(r['time']-r['window_s'])
                assert abs(du-r['air_dU_pressure'])<1e-14
                for k in ('air_J_pressure','air_dU_pressure','clean_J_pressure','air_abs_J_pressure','air_J_pressure_geometry'):
                    assert abs(r[k]-s[k])<1e-14,k
            assert r['clean_U_ref']==s['clean_U_ref']
            # Verlet re-evaluates velocity-dependent drag after a restart. Compare
            # column momentum against the solver's integrated stress error scale.
            assert abs(r['air_momentum_end']-s['air_momentum_end'])<1e-6*r['air_J_top']
            for k in ('N_top_reflect','z_max','z_Q99','Q_top_fraction','air_U_ref'):
                assert abs(r[k]-s[k])<1e-12,(k,r[k],s[k])
        assert sum(r['N_top_reflect'] for r in a)==1 and a[0]['N_near_top']==100
        assert a[0]['Q_top_fraction']==1 and a[0]['top_clearance']>0
        assert b'Drag sample above air top' in run(root/'low',init+body.replace(' .03 .013 ',' .026 .013 ')+'run 20\n',False)
        return dict(pressure=pressure,max_momentum_restart_diff=max(abs(r['air_momentum_end']-s['air_momentum_end']) for r,s in zip(a,b)),
                    reflections=1,near_top_steps=a[0]['N_near_top'],restart_step=57,
                    changed_reference_rejected=True,missing_coverage_rejected=True,
                    max_J_error=max(abs(r['air_J_top']-upper_checks.impulse(c,r['time'],r['window_s'])) for r in a))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--lmp',type=Path,required=True)
    p.add_argument('--pressure',action='store_true')
    a=p.parse_args()
    print(json.dumps(check(a.lmp.resolve(),a.pressure),indent=2))
