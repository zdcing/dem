"""V6.5.1. Reject incomplete gravity runs or drifting beds before adding wind."""
import hashlib
import math

def check_bed(folder,c,lines,bed,mobile,report):
    s=c['settling_control']
    stop=s['steps']
    cap=s['box_top_m']
    if (s['version']!=651 or c['Lz']!=.30 or c['upper'].get('lid_rule')!='sphere_surface'
            or not s['pour_top_m']<cap<=c['Lz'] or int(lines[1])!=stop
            or len(bed)!=c['N_fixed'] or len(mobile)!=c['N_mobile']
            or int(lines[3])!=len(mobile)+len(bed) or len(lines)!=9+int(lines[3])):
        raise ValueError('Settling count, box or final step mismatch')
    for line,L in zip(lines[5:8],(c['Lx'],c['Ly'],cap)):
        lo,hi=map(float,line.split())
        if lo!=0 or not abs(hi-L)<1e-13:raise ValueError('Settling box dimensions changed')
    if (len({r['id'] for r in bed+mobile})!=int(lines[3]) or
        any(not all(math.isfinite(x) for x in r.values()) or not r['diameter']>0 for r in bed+mobile)):
        raise ValueError('Invalid settled particle record')
    files=('settled.dump','settled.restart','settling_history.dat')
    if not (folder/'settled.restart').stat().st_size:raise ValueError('Empty settled restart')
    rows=[]
    for line in (folder/'settling_history.dat').read_text().splitlines():
        if not line.strip() or line.startswith('#'):continue
        step,v2,z,vmax2,top=map(float,line.split())
        if not (step==len(rows)*s['stride'] and step<=stop and all(map(math.isfinite,(v2,z,vmax2,top)))
                and 0<=v2<=vmax2+1.e-15 and 0<z<top<cap):
            raise ValueError('Invalid settlement sample or missing interval')
        rows.append((int(step),math.sqrt(v2),z,math.sqrt(vmax2),top))
    if not rows or rows[-1][0]!=stop-stop%s['stride']:
        raise ValueError('Incomplete settling history')
    final=(stop,report['rms_speed'],math.fsum(p['z'] for p in mobile)/len(mobile),
           max(math.sqrt(sum(p[k]**2 for k in ('vx','vy','vz'))) for p in mobile),report['mobile_surface_max'])
    if rows[-1][0]==stop:
        if any(not math.isclose(x,y,rel_tol=1e-8,abs_tol=1e-12) for x,y in zip(final,rows[-1])):
            raise ValueError('Settling history does not match the final frame')
    else:rows.append(final)
    tail=[r for r in rows if r[0]>=stop-s['tail_steps']]
    if len(tail)<5:raise ValueError('Need at least five settling samples')
    def span(i):
        x=[r[i] for r in tail]
        return (max(x)-min(x))/c['dm']
    rms=max(r[1] for r in tail)
    clearance=cap-max(r[4] for r in rows)
    checks=dict(rms=rms<s['rms_limit_mps'],mean_height=span(2)<=s['mean_z_range_d'],
                highest_surface=span(4)<=s['surface_range_d'],headroom=clearance>=c['diameter_max'])
    return dict(settled_gate_passed=all(checks.values()),checks=checks,
                box_top_m=cap,transport_top_m=c['Lz'],min_sampled_clearance_m=clearance,
                tail_samples=len(tail),tail_duration_s=(stop-tail[0][0])*c['dt'],
                tail_max_rms_mps=rms,tail_peak_speed_mps=max(r[3] for r in tail),
                tail_mean_height_span_d=span(2),tail_highest_surface_span_d=span(4),
                sha256={k:hashlib.sha256((folder/k).read_bytes()).hexdigest() for k in files})

