"""Translate a prescribed thick array of spheres. No mobile grains, no DEM inference."""
import argparse,csv,json,math,subprocess,tempfile
from pathlib import Path
def check(lmp,upper=False,pressure=False):
    d=.0002;N=6;layers=14
    with tempfile.TemporaryDirectory(prefix='aeo-translate-') as tmp:
        base=Path(tmp)
        lines=['moving reference bed\n',f'{N*N*layers} atoms','2 atom types\n',f'0 {N*d} xlo xhi',
               f'0 {N*d} ylo yhi',f'0 {100*d} zlo zhi\n','Atoms # sphere\n']
        tops=[]
        for i in range(N*N):
            for k in range(layers):
                z=(.5+(i+.5)/N**2+k)*d
                lines.append(f'{i*layers+k+1} 1 {d} 2650 {(i%N+.5)*d} {(i//N+.5)*d} {z}')
                tops.append(z+d/2)
        ref=sorted(tops)[int(.99*(len(tops)-1))]
        (base/'bed.data').write_text('\n'.join(lines)+'\n')
        result={}
        mode='dynamic_offset'
        prefix=base/mode;prefix.mkdir()
        script=f"""units si
atom_style sphere
boundary p p f
newton off
read_data ../bed.data
group mobile type 2
timestep 5e-7
fix drive all move wiggle 0 0 {d*.25} .002 units box
fix wind mobile kamath/wind .412 1.225 1.8702e-5 {d} {1.65*d} {d} 20 1 20 1 {d/30} transport {ref+.5*d} nearbed sheltered sliced .125 .1 0 0 12 {d} boundary {mode} 0 0 sine .103 .002 0 unsteady 1.e-6 40
thermo 8000
run 8000
"""
        if pressure:
            script=script.replace('sine .103 .002 0 unsteady','pressure .10 .002 .0005 upper64 .04 .013 unsteady')
        elif upper:script=script.replace(' unsteady ', ' upper63 .04 .013 unsteady ')
        (prefix/'in.test').write_text(script)
        p=subprocess.run([str(lmp),'-in','in.test'],cwd=prefix,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
        if p.returncode:raise RuntimeError(p.stdout[-1300:])
        # Restart with a displaced bed, seven DEM steps into an air update.
        split=prefix/'resume';split.mkdir()
        def restart_run(text):
            (split/'in.test').write_text(text)
            proc=subprocess.run([str(lmp),'-in','in.test'],cwd=split,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
            if proc.returncode:raise RuntimeError(proc.stdout[-1000:])
        restart_run(script.replace('../bed.data','../../bed.data').replace('run 8000','run 917\nwrite_restart state.restart'))
        restart_run(script.replace('read_data ../bed.data','read_restart state.restart').replace('run 8000','run 7083'))
        with (split/'transport.csv').open() as f:continued=[{k:float(v) for k,v in r.items()} for r in csv.DictReader(f)]
        with (prefix/'transport.csv').open() as f:rows=[{k:float(v) for k,v in r.items()} for r in csv.DictReader(f)]
        assert len(rows)==len(continued)==400
        if upper or pressure:
            assert all(a['clean_U_ref']==b['clean_U_ref'] and a['N_top_reflect']==0
                       for a,b in zip(rows,continued))
        assert all(x['step']==y['step'] and x['h_half_initial']==y['h_half_initial'] for x,y in zip(rows,continued))
        differences={k:max(abs(x[k]-y[k]) for x,y in zip(rows,continued))
                     for k in ('h_air','air_momentum_end','air_J_remap','air_J_wall','air_J_top')}
        assert max(differences.values())<1.e-11,differences
        h=rows[0]['h_half_initial']
        peak=0.;motion=0.;prev=rows[0]['h_air_start'];crossings=0
        for r in rows:
            t=r['time'];shift=.25*d*math.sin(2*math.pi*t/.002)
            delta=r['h0_half_bulk']-h
            expected=ref+delta
            assert abs(r['h_air']-expected)<1e-13 and r['h_air_force']==prev
            assert r['bulk_reliable']==1 and r['air_J_grains']==0 and r['air_weak_updates']==0
            crossings+=int(prev/d)!=int(r['h_air']/d);prev=r['h_air']
            peak=max(peak,abs(delta-shift)/d)
            motion=max(motion,abs(r['h_air']-rows[0]['h_air_start'])/d)
        net=rows[-1]['air_momentum_end']-rows[0]['air_momentum_start']
        rhs=sum(r['air_J_top']-r['air_J_wall']+r['air_J_swept'] for r in rows)
        if pressure:
            # Reconstruct every kick using the true end-of-step height.
            for r,s in zip(rows,continued):
                t=r['time'];dt=r['window_s']
                def U(x):return .1*math.sin(2*math.pi*max(x-.0005,0.)/.002)
                du=U(t)-U(t-dt)
                assert abs(r['air_J_pressure']-1.225*(.04-r['h_air'])*du)<1e-14
                assert abs(r['air_J_pressure']-s['air_J_pressure'])<1e-14
                assert abs(r['joint_budget_residual'])<1e-10
            rhs+=sum(r['air_J_pressure'] for r in rows)
            # Last full cycle. Phase offset makes the moving-height correlation nonzero.
            cycle=rows[-200:]
            J=sum(r['air_J_pressure'] for r in cycle)
            geometry=sum(r['air_J_pressure_geometry'] for r in cycle)
            J_clean=sum(r['clean_J_pressure'] for r in cycle)
            assert abs(J+1.225*math.pi*.1*.25*d)<.002*abs(J)
            assert abs(J-geometry)<1e-13 and abs(J_clean)<1e-13
        err=abs(net-rhs)/sum(r['air_J_top'] for r in rows)
        result[mode]=dict(resume_max_diff=differences,updates=len(rows),h_reference=ref,h_half_initial=h,
            peak_height_error_d=peak,peak_motion_d=motion,cell_crossings=crossings,
            cumulative_relative_error=err,net_remap=sum(r['air_J_remap'] for r in rows))
        if pressure:result[mode].update(last_cycle_J_pressure=J,last_cycle_geometry=geometry,
            last_cycle_J_clean=J_clean)
        assert peak<.01 and err<1e-6, result
        assert abs(motion-.25)<.01 and result[mode]['net_remap']<0
        assert result['dynamic_offset']['cell_crossings']==4,result
        return result
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--lmp',required=True,type=Path);p.add_argument('--report',type=Path)
    p.add_argument('--upper',action='store_true')
    p.add_argument('--pressure',action='store_true')
    args=p.parse_args();data=json.dumps(check(args.lmp.resolve(),args.upper,args.pressure),indent=2)+'\n'
    if args.report:args.report.write_text(data)
    print(data)
