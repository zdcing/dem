"""V6: find complete transport excursions independently of forcing-cycle edges."""
import math
from bisect import bisect_left


def excursions(times, q, onset, period, discard, origin, width, half):
    """An event is a contiguous trough / peak / trough on the filtered series.

    The period is a scale for rejecting noise, not a time-bin boundary.
    Adjacent events share a trough. Incomplete end events are never wrapped.
    """
    first=bisect_left(times,onset)
    if len(times)-first<3:return []
    candidates=[]
    # Positive-to-negative turning points including flat tops. Resolve equal
    # maxima deterministically. Avoid O(N^2) on an exactly constant signal.
    i=first+1
    while i<len(q)-1:
        if q[i]>q[i-1]:
            j=i
            while j+1<len(q) and q[j+1]==q[i]:j+=1
            if j+1<len(q) and q[j]>q[j+1]:candidates.append((i+j)//2)
            i=j
        i+=1
    # Non-maximum suppression over half a forcing period.
    sep=max(2,math.ceil(.5*period/width-1.e-8))
    occupied=bytearray(len(q))
    peaks=[]
    for i in sorted(candidates,key=lambda i:-q[i]):
        if occupied[i]:continue
        peaks.append(i)
        a,b=max(first,i-sep+1),min(len(q),i+sep)
        occupied[a:b]=bytes([1])*(b-a)
    peaks.sort()
    def trough(a,b):
        minimum=min(q[a:b])
        # Midpoint of a contiguous plateau only. Do not average unrelated valleys.
        i=q.index(minimum,a,b)
        j=i
        while j+1<b and q[j+1]==minimum:j+=1
        return (i+j)//2
    if not peaks:return []
    valleys=[trough(first,peaks[0])]
    valleys.extend(trough(x+1,y) for x,y in zip(peaks,peaks[1:]))
    valleys.append(trough(peaks[-1]+1,len(q)))
    events=[]
    for j,peak in enumerate(peaks):
        l,r=valleys[j:j+2]
        top=q[peak]
        # Only the common range of the two sides is matchable.
        base=max(q[l],q[r])
        amp=top-base
        row=dict(event_id=j+1,cycle=math.floor((times[peak]-origin)/period)+1,
                 peak_s=times[peak],peak_phase=((times[peak]-onset)/period)%1,
                 left_s=times[l],right_s=times[r],left_Q=q[l],right_Q=q[r],
                 peak_Q=top,base_Q=base,quality='single_peak',indices=(l,peak,r))
        if l<=first or r>=len(times)-1 or l<first+half or r>=len(times)-half:
            row['quality']='incomplete_edge'
        elif times[l]+width/2<onset+discard*period-1.e-10:
            row['quality']='discarded_transient'
        elif top<=0 or amp<=max(1.e-15,abs(top)*1.e-10):
            row['quality']='flat_or_no_positive_flux'
        elif min(peak-l,r-peak)<2:
            row['quality']='below_resolution'
        elif not .5*period-1.e-10<=times[r]-times[l]<=1.5*period+1.e-10:
            row['quality']='irregular_duration'
        else:
            # A second near-maximum separated by a real dip is ambiguous.
            # Do not penalize tiny fluctuations around the same broad crest.
            for a,b in ((l,peak),(r,peak)):
                crest=False
                for i in range(a,b,1 if a<b else -1):
                    if q[i]>=top-.05*amp:crest=True
                    elif crest and q[i]<top-.10*amp:
                        row['quality']='multiple_near_peaks'
                        break
        events.append(row)
    return events


def level_crossing(t,q,peak,target,rising):
    """Count directed crossings; multiple crossings are flagged, never cherry-picked."""
    hits=[]
    for i in (range(peak) if rising else range(peak,len(q)-1)):
        a,b=q[i],q[i+1]
        if (a<target<=b if rising else a>=target>b):
            hits.append(t[i]+(target-a)*(t[i+1]-t[i])/(b-a))
    return (hits[0] if len(hits)==1 else None),len(hits)
