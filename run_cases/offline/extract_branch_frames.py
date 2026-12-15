#!/usr/bin/env python3
"""Reduce an archived motion.dump to a small fixed-plane frame table. Requires numpy and pyarrow."""
import argparse
import csv
import hashlib
import json
import math
import mmap
import os
from pathlib import Path
from tempfile import NamedTemporaryFile

import numpy as np
import pyarrow as pa
from pyarrow import csv as arrow_csv

import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from analyze_branches import ORIGINS, flight_thresholds

STATES=('rest','creep','short_flight','saltation','unknown_air','bed_activity')
MARK=b'ITEM: TIMESTEP'
COLUMNS=('id','type','diameter','z','vx','vz','state','origin','takeoff_step')


def extract(folder,out,start_s=None,end_s=None,flight_path=None):
    from diagnostics.validity652 import require_valid
    require_valid(folder)
    cfg=json.loads((folder/'config.json').read_text(encoding='utf-8-sig'))
    dt,cut=cfg['dt'],cfg['saltation_zcut']
    area=cfg['Lx']*cfg['Ly']
    levels=flight_thresholds(flight_path) if flight_path else None
    trace=folder/'motion.dump'
    if out.resolve() in {trace.resolve(),(folder/'motion_flights.csv').resolve()}:
        raise ValueError('Output must be a new frame-table path')
    if start_s is not None and end_s is not None and start_s>=end_s:raise ValueError('Empty time range')
    out.parent.mkdir(parents=True,exist_ok=True)
    options=arrow_csv.ConvertOptions(include_columns=list(COLUMNS),
                                     column_types={k:pa.float64() for k in COLUMNS})
    parse=arrow_csv.ParseOptions(delimiter=' ')
    previous={};prior_step=None;count=0
    tmp=None
    try:
        with trace.open('rb') as f,mmap.mmap(f.fileno(),0,access=mmap.ACCESS_READ) as data,NamedTemporaryFile(
                mode='w',encoding='utf-8',newline='',dir=out.parent,delete=False) as dest:
            tmp=Path(dest.name);writer=None;pos=0
            while pos<len(data):
                data.seek(pos)
                if data.readline().strip()!=MARK:raise ValueError(f'Broken dump header near byte {pos}')
                step=int(data.readline())
                if prior_step is not None and step<=prior_step:raise ValueError('Repeated or reversed frame')
                prior_step=step;t=step*dt
                if end_s is not None and t>end_s+1e-10:break
                if data.readline().strip()!=b'ITEM: NUMBER OF ATOMS':raise ValueError('Missing atom count')
                n=int(data.readline())
                for _ in range(4):data.readline()
                header=data.readline().split()
                if header[:2]!=[b'ITEM:',b'ATOMS']:raise ValueError('Missing atom columns')
                begin=data.tell();pos=data.find(MARK,begin)
                if pos<0:pos=len(data)
                if start_s is not None and t<start_s-1e-10:continue
                names=[k.decode('ascii') for k in header[2:]]
                table=arrow_csv.read_csv(pa.BufferReader(data[begin:pos]),read_options=arrow_csv.ReadOptions(column_names=names),
                                         parse_options=parse,convert_options=options)
                if len(table)!=n:raise ValueError(f'Incomplete frame {step}')
                kind=table['type'].to_numpy();z=table['z'].to_numpy()
                mask=(kind!=1)&(z>cut)
                def values(key):return table[key].to_numpy()[mask]
                ids=values('id').astype(np.int64);height=z[mask]-cut
                mass=(math.pi*cfg['rho_p']/(6*area))*values('diameter')**3
                px=mass*values('vx');vz=values('vz');state=values('state');origin=values('origin')
                current=dict(zip(ids,px))
                if len(current)!=len(ids):raise ValueError('Duplicate mobile ID above cutoff')
                stay=current.keys()&previous.keys()
                enter=current.keys()-previous.keys();leave=previous.keys()-current.keys()
                row=dict(step=step,time=t,N_layer=len(ids),M_layer=mass.sum(),Q_layer=px.sum(),
                         Q_up=px[vz>0].sum(),Q_down_or_level=px[vz<=0].sum(),Q_type3=px[kind[mask]==3].sum(),
                         Q_height_0_2mm=px[height<.002].sum(),Q_height_2_12mm=px[(height>=.002)&(height<.012)].sum(),
                         Q_height_ge12mm=px[height>=.012].sum(),
                         delta_stay=sum(current[i]-previous[i] for i in stay),
                         delta_enter=sum(current[i] for i in enter),delta_leave=-sum(previous[i] for i in leave),
                         n_in=len(enter),n_out=len(leave))
                for k,key in enumerate(STATES):row['Q_'+key]=px[state==k].sum()
                airborne=(state==2)|(state==3)|(state==4)
                for k,key in enumerate(ORIGINS):row['Q_origin_'+key]=px[airborne&(origin==k)].sum()
                row['Q_supported']=px[~airborne].sum()
                by_takeoff={}
                for born,momentum in zip(values('takeoff_step')[airborne],px[airborne]):
                    born=int(born)
                    if not 0<=born<=step:raise ValueError(f'Invalid takeoff step at frame {step}')
                    by_takeoff[born]=by_takeoff.get(born,0.)+float(momentum)
                row['air_flux_by_takeoff_step']=json.dumps(sorted(by_takeoff.items()),separators=(',',':'))
                if levels is not None:
                    hops=np.array([levels.get((int(i),int(born)),(0,-1)) for i,born in zip(ids,values('takeoff_step'))],
                                  dtype=np.int64).reshape(-1,2)
                    for k,label in enumerate(('0p5d','1d','2d'),1):
                        row['Q_final_hop_'+label]=px[(hops[:,0]>=k)&(step<hops[:,1])&((state==2)|(state==3)|(state==4))].sum()
                if writer is None:
                    writer=csv.DictWriter(dest,fieldnames=list(row));writer.writeheader()
                writer.writerow(row);previous=current;count+=1
        if count==0:raise ValueError('No frames in requested interval')
        os.replace(tmp,out)
        meta=dict(source=str(trace.resolve()),config_sha256=hashlib.sha256((folder/'config.json').read_bytes()).hexdigest(),
                  frames=count,cutoff_m=cut,dt=dt,final_hops=bool(flight_path),first_requested_s=start_s,last_requested_s=end_s)
        out.with_suffix('.json').write_text(json.dumps(meta,indent=2)+'\n',encoding='utf-8')
    finally:
        if tmp:tmp.unlink(missing_ok=True)
    return count


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('case',type=Path)
    p.add_argument('--out',type=Path,required=True);p.add_argument('--start-s',type=float);p.add_argument('--end-s',type=float)
    p.add_argument('--final-hops',action='store_true',help='resolve flight height thresholds using the archived completed-flight table')
    a=p.parse_args()
    print('Frames:',extract(a.case,a.out,a.start_s,a.end_s,a.case/'motion_flights.csv' if a.final_hops else None))

