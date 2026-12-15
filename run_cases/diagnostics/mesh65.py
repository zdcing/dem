"""Read the same face table as LAMMPS; validate cut cells and vertically integrated momentum."""
import csv
import math
from functools import lru_cache
from pathlib import Path

@lru_cache(None)
def faces(n):
    if n not in (518,1036):
        raise ValueError('V6.5 requires 518 or 1036 cells')
    header=Path(__file__).resolve().parents[2]/'build_package/src/grid518.h'
    values=header.read_text().split('grid518[]={',1)[1].split('}',1)[0]
    z=tuple(map(float,values.split(',')))
    if len(z)!=519 or z[0]!=0. or z[-1]!=.30 or not all(a<b for a,b in zip(z,z[1:])):
        raise ValueError('Invalid V6.5 grid table')
    if n==518:return z
    return tuple(x for a,b in zip(z,z[1:]) for x in (a,a+.5*(b-a)))+(z[-1],)

def check_profiles(case,c,expected):
    b=c['upper']
    n=b['air_cells']
    z=faces(n)
    worst=0.
    with (case/'transport_profiles.csv').open(newline='') as f:
        records=csv.DictReader(f)
        for step,(h,p) in expected.items():
            terms=[]
            for i in range(n):
                row=next(records,None)
                if not row or int(row['step'])!=step:
                    raise ValueError('Missing or out-of-order V6.5 air cells')
                lo,hi,u=map(float,(row['z_lo'],row['z_hi'],row['U']))
                low=h if z[i]<=h<z[i+1] else z[i]
                if not (abs(lo-low)<1e-13 and abs(hi-z[i+1])<1e-13 and lo<hi and
                        abs(float(row['h_air'])-h)<1e-13 and math.isfinite(u)):
                    raise ValueError(f'Invalid air cell {i} at step {step}')
                terms.append(max(0.,hi-max(lo,h))*c['rho_air']*u)
            diff=abs(math.fsum(terms)-p)
            if not diff<1.e-11+1.e-11*abs(p):
                raise ValueError(f'Air profile momentum differs at step {step}')
            worst=max(worst,diff)
        if next(records,None) is not None:
            raise ValueError('Extra V6.5 profile rows')
    return dict(cells=n,profiles=len(expected),max_momentum_error_Pa_s=worst,
                reaction=c['air_model']['reaction'])
