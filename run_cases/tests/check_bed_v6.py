"""Optional 20-step same-bed replay. Uses a compatible, already settled paper bed."""
import argparse,csv,hashlib,json,subprocess,sys,tempfile
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
def run(cmd,cwd):
    job=subprocess.run(list(map(str,cmd)),cwd=cwd,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
    if job.returncode:raise RuntimeError(job.stdout[-1800:].decode(errors='replace'))

def replay(lmp,source,report):
    cases=[(k,.125,.1) for k in (1,.9,.8,.75,.65,.6,.55,.5,.45,.4,1/3,.25,.2,.125,1.2,1.5,2)]
    cases+=[(1,k,p) for k in (.25,.125,.0625) for p in (.05,.1,.15) if (k,p)!=(.125,.1)]
    with tempfile.TemporaryDirectory(prefix='aeolmp-bed-') as tmp:
        base=Path(tmp)
        case=base/'template'
        script=ROOT/'prepare.py'
        run([sys.executable,script,'new',case,'--preset','paper','--grain-preset','mono200','--seed',20261007,
             '--settle',.5,'--seconds',.01,'--dt',5e-7,'--ustar',.412,'--gust-amplitude',.103,'--gust-start',5,
             '--gust-period',1,'--startup','fluid','--bed-drag','exposed','--bed-surface','sliced',
             '--wind-solver','unsteady','--wind-every',20],base)
        run([sys.executable,script,'reuse-settled','.',source],case)
        print('settled SHA256',hashlib.sha256((case/'settled.restart').read_bytes()).hexdigest())
        lines=(case/'in.transport.lmp').read_text(encoding='utf8').splitlines()
        results=[]
        for idx,(k,spacing,phi) in enumerate(cases):
            folder=base/str(idx)
            folder.mkdir()
            text=[]
            for line in lines:
                if line.startswith('read_restart '):line='read_restart ../template/settled.restart'
                if line.startswith('fix wind '):
                    args=line.split()
                    assert args[19]=='sliced' and args[12]=='1000'
                    args[9]=str(k*.0002)
                    args[12]='20'
                    args[20:22]=[str(spacing),str(phi)]
                    line=' '.join(args)
                if line.startswith('fix motion ') or line.strip().startswith(('dump ','dump_modify ','restart ','write_restart ')):continue
                if line.startswith('run ') and line!='run 0':
                    text.append('run 20')
                    break
                text.append(line)
            (folder/'in.replay').write_text('\n'.join(text)+'\n',encoding='utf8')
            run([lmp,'-in','in.replay'],folder)
            with (folder/'transport.csv').open() as fh:row=next(csv.DictReader(fh))
            results.append(dict(dz_dm=k,bed_dz_dm=spacing,bed_phi=phi,**row))
            assert float(row['bed_phi_lower'])>=phi>float(row['bed_phi_upper'])
            assert 0<int(float(row['N_exposed']))<30000
        with report.open('w',newline='') as f:
            w=csv.DictWriter(f,fieldnames=results[0]);w.writeheader();w.writerows(results)
        air=results[:17]
        heights=[float(r['h0']) for r in air]
        assert max(heights)-min(heights)<1.e-8
        assert len({r['N_exposed'] for r in air})==1
        print('17 air spacings, 9 bed mesh/threshold combinations passed')
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--lmp',required=True,type=Path)
    p.add_argument('--settled-from',required=True,type=Path)
    p.add_argument('--report',required=True,type=Path)
    a=p.parse_args()
    replay(a.lmp.resolve(),a.settled_from.resolve(),a.report.resolve())
