"""Short same-bed runs for dynamic_offset. Use an existing paper bed."""
from pathlib import Path
import argparse,csv,hashlib,json,subprocess,sys,tempfile
ROOT=Path(__file__).resolve().parents[1]
def invoke(cmd,cwd):
    p=subprocess.run(list(map(str,cmd)),cwd=cwd,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
    if p.returncode:raise RuntimeError(p.stdout[-1600:].decode(errors='replace'))
    return p.stdout.decode('utf8')

def check(lmp,bed,steps,solver,grain,report):
    if steps%1000 or steps<1000:raise ValueError('Positive multiple of 1000 steps required')
    result={}
    with tempfile.TemporaryDirectory(prefix='v62-') as tmp:
        mode='dynamic_offset'
        case=Path(tmp)/mode
        opts=[sys.executable,ROOT/'prepare.py','new',case,'--preset',grain,'--grain-preset','mono200',
            '--seed',20261007,'--ustar',.412,'--dt',5e-7,'--seconds',steps*5e-7,'--gust-amplitude',.103,
            '--wind-solver',solver,'--wind-every',20]
        if grain=='paper':opts+=['--settle',.5,'--gust-start',5,'--gust-period',1,'--startup','fluid']
        else:opts+=['--settle',.08,'--gust-start',.002,'--gust-period',.004,'--startup','impact']
        invoke(opts,tmp)
        invoke([sys.executable,ROOT/'prepare.py','reuse-settled','.',bed],case)
        invoke([lmp,'-in','in.transport.lmp'],case)
        with (case/'transport.csv').open() as f:rows=[{k:float(v) for k,v in r.items()} for r in csv.DictReader(f)]
        assert len(rows)==steps//1000
        frames=[json.loads(invoke([sys.executable,ROOT/'check_shelter.py','.', '--step',k],case)) for k in sorted({0,steps//10000*10000})]
        qc=json.loads(invoke([sys.executable,ROOT/'check_periodic.py','.'],case))
        first,last=rows[0],rows[-1]
        if grain=='smoke':
            assert any(r['air_travel_d']>0 for r in rows)
            if solver=='unsteady':assert any(r['air_abs_J_remap']>0 for r in rows)
        result[mode]=dict(solver=solver,bed_sha256=hashlib.sha256((case/'settled.restart').read_bytes()).hexdigest(),
             steps=steps,initial_air_m=first['h_air_start'],initial_half_m=first['h_half_initial'],
             first_drag_pa=first['drag_mean'],first_effective=first['N_effective'],last_Q_all=last['Q_all'],
             frames=frames,qc=qc,peak_excursion_d=max(abs(r['h_air']-first['h_air_start'])/.0002 for r in rows))
        print(mode,first['h_air_start'],first['drag_mean'],result[mode]['peak_excursion_d'],flush=True)
        assert qc['boundary']['mode']==mode
        assert abs(first['h_air_start']-first['h_reference'])<1e-13
    report.write_text(json.dumps(result,indent=2)+'\n',encoding='utf8')
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('lmp','settled-from','report'):p.add_argument('--'+k,required=True,type=Path)
    p.add_argument('--steps',type=int,default=1000)
    p.add_argument('--solver',default='unsteady',choices=('unsteady','coupled'))
    p.add_argument('--preset',default='paper',choices=('paper','smoke'))
    a=p.parse_args()
    check(a.lmp.resolve(),a.settled_from.resolve(),a.steps,a.solver,a.preset,a.report)
