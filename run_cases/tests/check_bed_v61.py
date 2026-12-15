"""Replay a settled 200 um bed across V6 / dynamic_offset controls, no production outputs."""
import argparse,csv,hashlib,math,subprocess,sys,tempfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
def run(args,cwd):
    p=subprocess.run(list(map(str,args)),cwd=cwd,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
    if p.returncode:raise RuntimeError(p.stdout[-1800:].decode(errors='replace'))
def replay(exe,bed,report,steps,solver):
    if steps<20 or steps%20:raise ValueError("steps must be a multiple of 20")
    with tempfile.TemporaryDirectory() as tmp:
        base=Path(tmp)
        result=[]
        settings=[('sheltered',p,0.,1.5,12) for p in (.1,.05,.15,.3023689086646725)]
        settings+=[('sheltered',.10,0.,1.5,k) for k in (6,24,48,96)]
        settings+=[('sheltered',.10,0.,r,12) for r in (0,1,2)]
        settings+=[('sheltered',.10,z,1.5,12) for z in (-.10,.10)]
        settings+=[('exposed',p,0,0,0) for p in (.05,.10,.15,.3023689086646725)]
        # One physical initial state. Rebuild inputs via the actual public CLI.
        for i,(drag,phi,off,reach,strips) in enumerate(settings):
            case=base/str(i)
            args=[sys.executable,ROOT/'prepare.py','new',case,'--preset','paper','--grain-preset','mono200',
                  '--seed',20261007,'--settle',.5,'--seconds',steps*5e-7,'--dt',5e-7,'--ustar',.412,
                  '--gust-amplitude',.103,'--gust-start',5,'--gust-period',1,'--startup','fluid',
                  '--bed-drag',drag,'--bed-surface','sliced','--bed-phi',phi,'--wind-solver',solver,'--wind-every',20]
            if drag=='sheltered':args+=['--air-offset-dm',off,'--shelter-dm',reach,'--shelter-strips',strips]
            run(args,base)
            run([sys.executable,ROOT/'prepare.py','reuse-settled','.',bed],case)
            text=[]
            for line in (case/'in.transport.lmp').read_text(encoding='utf8').splitlines():
                if line.startswith('fix wind '):
                    words=line.split()
                    assert words[12]=='1000'
                    words[12]=str(steps)
                    line=' '.join(words)
                if line.startswith('fix motion ') or line.strip().startswith(('dump ','dump_modify ','restart ','write_restart ')):continue
                text.append(line)
                if line.startswith('run ') and line!='run 0':break
            (case/'in.test').write_text('\n'.join(text)+'\n')
            run([exe,'-in','in.test'],case)
            with (case/'transport.csv').open() as f:row=next(csv.DictReader(f))
            assert float(row['bed_phi_upper'])<phi<=float(row['bed_phi_lower'])
            if solver=='unsteady':assert abs(float(row['air_exchange_residual']))<1.e-12
            if drag=='sheltered':
                assert 0<float(row['A_effective_m2'])<=float(row['A_clear_m2'])
                if not reach:assert float(row['blocked_fraction'])==0
                if 0<i<4:
                    for key in ('drag_mean','N_exposed','Q_all','N_effective','A_effective_m2','h_air','h0_half_bulk'):
                        assert row[key]==result[0][key],key
            print(drag,phi,off,reach,strips,row['N_exposed'],row['drag_mean'],row.get('blocked_fraction'),flush=True)
            result.append(dict(drag=drag,phi=phi,offset_dm=off,reach_dm=reach,strips=strips,solver=solver,
                               settled_sha256=hashlib.sha256((case/'settled.restart').read_bytes()).hexdigest(),**row))
        with report.open('w',newline='') as f:
            w=csv.DictWriter(f,fieldnames=result[0]);w.writeheader();w.writerows(result)
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('lmp','settled-from','report'):p.add_argument('--'+k,required=True,type=Path)
    p.add_argument('--steps',type=int,default=20)
    p.add_argument('--solver',choices=('coupled','unsteady'),default='unsteady')
    a=p.parse_args()
    replay(a.lmp.resolve(),a.settled_from.resolve(),a.report.resolve(),a.steps,a.solver)
