"""Exact air-only continuation through a partial air step, without colliding grains."""
import argparse
from pathlib import Path
import subprocess
import tempfile

INIT="""units si
atom_style sphere
boundary p p f
newton off
"""
BOX="""region domain block 0 .0048 0 .0016 0 .024 units box
create_box 2 domain
create_atoms 1 single .001 .0008 .0001 units box
set type 1 diameter .0002 density 2650
group mobile type 2
"""
BODY="""neighbor .00012 bin
comm_modify vel yes
fix integrate mobile nve/sphere
fix wind mobile kamath/wind .412 1.225 1.8702e-5 .0002 .00036 .0002 20 1 1000 0 .000006666666666666667 transport .00046 sine .103 .004 .002 unsteady 1e-6 40
timestep .0000005
thermo 100000
"""

def check(exe,sliced=False):
    def run(folder,script,expected=True):
        (folder/'in.test').write_text(script)
        p=subprocess.run([str(exe),'-in','in.test'],cwd=folder,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
        if (p.returncode==0)!=expected:
            raise RuntimeError(p.stdout[-1800:].decode(errors='replace'))
        return p.stdout
    with tempfile.TemporaryDirectory(prefix='aeolmp-air-') as temp:
        base=Path(temp)/'base'
        split=Path(temp)/'split'
        base.mkdir()
        split.mkdir()
        body=BODY
        if sliced:
            # Stationary roughness sphere in a large cell. A deliberately low
            # threshold makes the synthetic cap intersect the measurement grid.
            body=body.replace('.00036','.00008').replace('1000 0','1000 1').replace(
                '.00046 sine','.00046 nearbed exposed sliced .125 .001 sine')
        run(base,INIT+BOX+body+'run 105000\n')
        run(split,INIT+BOX+body+'run 17507\nwrite_restart air.restart\n')
        resume=INIT+'read_restart air.restart\n'+body+'run 87493\n'
        error=run(split,resume.replace('unsteady','coupled'),False)
        assert b'Cannot change wind solver' in error,error[-800:]
        if sliced:
            for replacement in ('.25 .001','.125 .002'):
                err=run(split,resume.replace('.125 .001',replacement),False)
                assert b'Sliced bed resolution or threshold differs' in err,err[-800:]
        run(split,resume)
        for name in ('transport.csv','transport_profiles.csv'):
            assert (base/name).read_bytes()==(split/name).read_bytes(),name
        print('V6 sliced' if sliced else 'Fixed bed', 'Air-only continuation: scalar and profile outputs identical through step 105000. Solver change rejected.')

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--lmp',type=Path,required=True)
    exe=p.parse_args().lmp.resolve()
    check(exe)
    check(exe,True)
