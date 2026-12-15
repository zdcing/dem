"""V6.5.2 strict lid tests. The filename is kept for existing build scripts."""
from pathlib import Path
import json,argparse,csv,subprocess,tempfile

def check(exe,n,diameter,mpi=False):
    with tempfile.TemporaryDirectory() as td:
        work=Path(td)
        d=.0002
        atoms=[]
        for i in range(36):
            for k in range(14):
                z=(.5+(i+.5)/36+k)*d
                atoms.append(f'{len(atoms)+1} 1 {d} 2650 {(i%6+.5)*d} {(i//6+.5)*d} {z}')
        cap=.30-diameter/2
        def bed(gap=1.1e-6,second=None):
            rows=atoms+[f'505 2 {diameter} 2650 .0003 .0006 {cap-gap:.17g}']
            if second is not None:
                rows.append(f'506 2 {diameter} 2650 .0009 .0006 {cap-second:.17g}')
            (work/'bed').write_text('\n'.join(['shared lid\n',f'{len(rows)} atoms','2 atom types\n',
                '0 .0012 xlo xhi','0 .0012 ylo yhi','0 .30 zlo zhi\n','Atoms # sphere\n',*rows])+'\n')
        bed()
        common='units si\natom_style sphere\nboundary p p f\nnewton off\nprocessors * 1 1\n'
        init=common+'read_data ../bed\ngroup mobile type 2\nvelocity mobile set .1 0 1\n'
        body=f"""timestep 5e-7
fix integrate mobile nve/sphere
fix wind mobile kamath/wind .412 1.225 1.8702e-5 .0002 .00033 .0001 20 1 100 1 .000006666666666666667 transport .0031 nearbed sheltered sliced .125 .1 0 0 12 .00025 boundary dynamic_offset 0 0 pressure .103 .002 .000013 upper652 .30 .013 {n} unsteady 1.e-6 40
"""
        def run(name,script,fail=False):
            path=work/name
            path.mkdir(exist_ok=True)
            (path/'test.in').write_text(script)
            prefix=['mpiexec','-n','2'] if mpi else []
            res=subprocess.run([*prefix,str(exe),'-in','test.in','-nonbuf'],cwd=path,
                               stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=90)
            marker=path/'INVALID_CASE.json'
            if bool(res.returncode)!=fail or marker.exists()!=fail:
                raise RuntimeError((name,res.returncode,res.stdout[-1800:]))
            if fail:
                assert not (path/'finished').exists()
                return json.loads(marker.read_text())
        finish='run 200\nwrite_restart finished noinit\n'
        if mpi or (n==518 and diameter==.0002):
            bed(second=1.02e-6)
            r=run('simultaneous',init+body+finish,True)
            assert r['step']==3 and r['contacts_this_step']==2 and r['particle_id']==506,r
            assert r['owner_rank']==int(mpi) and abs(r['contact_time_s']-1.02e-6)<1e-9,r
            print('PASS simultaneous contact',r,flush=True)
            if mpi:return
            bed(second=1.1e-6)
            tie=run('tie',init+body+finish,True)
            assert tie['particle_id']==505 and tie['contacts_this_step']==2,tie
            bed(60.1e-6)
            late=run('late',init+body.replace('pressure .103','sine .103')+finish,True)
            assert 100<late['step']<200 and late['driver']=='stress' and 0<=late['phase_cycles']<1
            with (work/'late/transport.csv').open() as f:assert len(list(csv.DictReader(f)))==1
            bed()
        r=run('whole',init+body+'dump trace mobile custom 1 trace.dump id z vx vz\ndump_modify trace flush yes\n'+finish,True)
        assert r['status']=='INVALID' and r['reason']=='particle_top_contact'
        assert r['step']==3 and r['particle_id']==505 and r['contacts_this_step']==1
        assert r['stage']=='verlet_drift' and r['air_cells']==n and r['diameter_m']==diameter
        assert abs(r['step_time_s']-1.5e-6)<1e-16 and abs(r['contact_time_s']-1.1e-6)<1e-9
        assert abs(r['position_at_contact_m'][2]-cap)<1e-14 and r['velocity_mps'][2]>0
        assert abs(r['overshoot_m']-4e-7)<1e-9 and r['phase_cycles'] is None
        assert r['Q_all_instant_kg_m_s']>0 and r['driver']=='pressure'
        assert (work/'whole/trace.dump').read_text().count('ITEM: TIMESTEP')==3
        run('split',init+body+'run 2\nwrite_restart state noinit\n')
        resume=common+'read_restart state\n'+body+finish
        b=run('split',resume,True)
        assert b['step']==3 and abs(r['contact_time_s']-b['contact_time_s'])<1e-12
        assert run('split',resume,True)==b
        assert 'blocks restart' in (work/'split/log.lammps').read_text()
        run('away',init.replace('.1 0 1','.1 0 -1')+body+finish)
        with (work/'away/transport.csv').open() as f:rows=list(csv.DictReader(f))
        assert len(rows)==2 and all(float(row['N_top_reflect'])==0 and float(row['top_clearance'])>0 for row in rows)
        bed(0.)
        t=run('initial',init+body+finish,True)
        assert t['step']==0 and t['stage']=='initial_or_restart',t
        print('PASS first contact, restart, receding and initial tangent',n,diameter)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--lmp',type=Path,required=True)
    p.add_argument('--mpi',action='store_true',help='Two-rank simultaneous failure only, in a separate allocation')
    args=p.parse_args()
    if args.mpi:check(args.lmp.resolve(),518,.0002,True)
    else:
        for n in (518,1036):
            for d in (.00016,.0002,.00024):check(args.lmp.resolve(),n,d)
