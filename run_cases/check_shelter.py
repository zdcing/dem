"""Cross-check one raw frame independently of the LAMMPS neighbour decomposition."""
import argparse,csv,json,math
from pathlib import Path

def projection(x,y,z,r,others,box,air,reach,n):
    if z+r<=air:return 0.,0.,0.,False
    floor=max(-r,air-z)
    theta=math.acos(max(-1,min(1,floor/r)))
    area=theta-math.cos(theta)*math.sin(theta)
    if theta<1e-3:area=(2/3)*theta**3*(1-theta**2/5)
    clear=area/math.pi
    center=z+2*r*math.sin(theta)**3/(3*area)
    spans=[]
    edge=False
    for X,Y,Z,R in others:
        dx=(x-X)%box[0]
        if not 0<dx<reach:continue
        dy=(Y-y+box[1]/2)%box[1]-box[1]/2
        if math.hypot(dy,Z-z)>=r+R:continue
        edge |= X>x or abs(Y-y)>box[1]/2
        a=min(r+R,2*reach/3)
        t=max(0.,(dx-a)/(reach-a))
        spans.append((dy,Z-z,R,(1-t)**2*(1+2*t)))
    if not spans:return clear,clear,center,edge
    raw=free=moment=raw_moment=0.
    for k in range(n):
        h=floor+(r-floor)*(k+.5)/n
        half=math.sqrt(max(0.,r*r-h*h))
        # Partition at all projected edges. Evaluate opacity at segment midpoints.
        cuts={-half,half};intervals=[]
        for dy,dz,R,w in spans:
            width=math.sqrt(max(0.,R*R-(h-dz)**2))
            lo,hi=max(-half,dy-width),min(half,dy+width)
            if hi>lo:
                cuts.update((lo,hi));intervals.append((lo,hi,w))
        cuts=sorted(cuts)
        u=sum((b-a)*(1-max((w for lo,hi,w in intervals if lo<(a+b)/2<hi),default=0.))
              for a,b in zip(cuts,cuts[1:]))
        raw+=2*half;raw_moment+=2*half*h
        free+=u;moment+=u*h
    if free<=1.e-13*raw:return clear,0.,0.,edge
    return clear,clear*free/raw,max(z+floor+.001*(r-floor)/n,min(z+r,center+moment/free-raw_moment/raw)),edge

def check(case,step=0):
    from diagnostics.validity652 import require_valid
    require_valid(case)
    c=json.loads((case/'config.json').read_text())
    s=c['shelter'];box=c['Lx'],c['Ly']
    if 'air_boundary' in c:
        with (case/'transport_boundary.csv').open() as f:
            item=next((r for r in csv.DictReader(f) if int(r['step'])==step),None)
        if item is None:raise ValueError('Missing trajectory boundary record')
        air=float(item['h_air_force'])
        if not 0<=air<c['Lz']:raise ValueError('Invalid force boundary')
    else:air=s['h_air']
    with (case/'motion.dump').open() as f:
        while True:
            line=f.readline()
            if not line:raise ValueError('Requested trajectory frame not found')
            if not line.startswith('ITEM: TIMESTEP'):raise ValueError('Invalid dump header')
            current=int(next(f));next(f);count=int(next(f))
            for _ in range(4):next(f)
            head=next(f).split()[2:]
            if current==step:break
            for _ in range(count):next(f)
        cols=[head.index(k) for k in ('id','type','xu','yu','z','diameter','clear_fraction','effective_fraction','wind_sample_z_m')]
        rows=[]
        for _ in range(count):
            row=next(f).split()
            i,t,x,y,z,d,a,b,h=(float(row[k]) for k in cols)
            rows.append((int(i),int(t),x%box[0],y%box[1],z,d/2,a,b,h))
    if count!=c['N_fixed']+c['N_mobile']+c['n_impactors'] or len(set(r[0] for r in rows))!=count:
        raise ValueError('Particle count or unique IDs inconsistent')
    others=[r[2:6] for r in rows if r[4]+r[5]>air]
    largest=height=0.;edges=0;active=0
    for i,t,x,y,z,r,a,b,h in rows:
        if not all(math.isfinite(v) for v in (x,y,z,r,a,b,h)):raise ValueError('Nonfinite trajectory data')
        A,B,H,edge=projection(x,y,z,r,others,box,air,s['reach_dm']*c['dm'],s['strips']) if t!=1 else (0.,0.,0.,False)
        largest=max(largest,abs(A-a),abs(B-b));height=max(height,abs(H-h))
        edges+=edge;active+=B>0
        if largest>2.e-9 or height>1.e-8*c['dm']:raise ValueError(f'Bad projection for grain {i}: {(A,B,H)} vs {(a,b,h)}')
    return dict(step=step,h_air_force=air,particles=count,effective=active,periodic_candidates=edges,
                max_fraction_error=largest,max_sample_height_error_m=height)
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('case',type=Path);p.add_argument('--step',type=int,default=0)
    a=p.parse_args();print(json.dumps(check(a.case,a.step),indent=2))
