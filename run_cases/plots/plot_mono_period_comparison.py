#!/usr/bin/env python3
# 三组单粒径周期风对比，运行示例：
# python3 plots/plot_mono_period_comparison.py runs/mono200_sine runs/mono200_sine_T2_A05 runs/mono200_sine_T3_A05
# python3 plots/plot_mono_period_comparison.py runs/mono200_sine runs/mono200_sine_T2_A05 runs/mono200_sine_T3_A05 --time-range 15 20 --stem mono_periods_last5s
# python3 plots/plot_mono_period_comparison.py runs/mono200_sine runs/mono200_sine_T2_A05 runs/mono200_sine_T3_A05 --phase-average
# python3 plots/plot_mono_period_comparison.py runs/mono200_sine runs/mono200_sine_T2_A05 runs/mono200_sine_T3_A05 --phase-average --quantity velocity
# python3 plots/plot_mono_period_comparison.py runs/mono200_sine runs/mono200_sine_T2_A05 runs/mono200_sine_T3_A05 --quantity actual-wind --wind-height-mm 1.5
# --phase-window 5 20 指定原始时间区间；各组仅采用其中完整的驱动周期。
# 与 analyze_mono_transport.py 放在同一目录。只读取 config.json 和 transport.csv。
from __future__ import annotations
import argparse
import csv
import json
import math
from pathlib import Path
from types import SimpleNamespace
import numpy as np
from matplotlib.ticker import MaxNLocator
import analyze_mono_transport as mono


def actual_wind_comparison(cases,args,out):
    settings=SimpleNamespace(height_reference=args.wind_height_reference,
                             heights_mm=[args.wind_height_mm],thickness_mm=0.)
    all_rows=[]
    for case in cases:
        t,u=mono.wind_heights(case['path'],case['config'],settings)
        ref,centers,_,_=mono.height_setup(case['config'],settings)
        case.update(wind_t=t,actual_wind=u[:,0],reference_z=ref,absolute_z=float(centers[0]))
        for time_value,speed in zip(t,u[:,0]):
            all_rows.append(dict(case=case['path'].name,period_s=case['config']['periodic']['period'],
                time_s=float(time_value),height_mm=args.wind_height_mm,reference_z_m=ref,
                absolute_z_m=float(centers[0]),U_m_s=float(speed)))
    limits=args.time_range or [0.,min(c['wind_t'][-1] for c in cases)]
    if not np.isfinite(limits).all() or limits[0]<0 or limits[1]<=limits[0]:raise ValueError('Invalid time range')
    selected=[]
    for case in cases:
        mask=(case['wind_t']>=limits[0])&(case['wind_t']<=limits[1])
        if not mask.any():raise ValueError('No saved wind profiles within time range')
        selected.append(case['actual_wind'][mask])
    plt=mono.style();fig,axes=plt.subplots(len(cases),1,sharex=True,sharey=True,squeeze=False,
                                         figsize=(180/25.4,(48+34*len(cases))/25.4));axes=axes[:,0]
    fig.subplots_adjust(left=0.12,right=0.97,bottom=0.10,top=0.83,hspace=0.36)
    ref=cases[0]['config'];reference='settled bed' if args.wind_height_reference=='bed' else 'domain floor'
    subtitle=f'h = {args.wind_height_mm:g} mm above {reference} | z = {cases[0]["absolute_z"]*1000:.3f} mm'
    mono.header(fig,'Actual wind speed at a fixed height',subtitle,
                f'Monodisperse | {ref["dm"]*1e6:g} '+r'$\mu$m')
    ylimits=mono.range_limits(selected,zero=True)
    for i,(ax,case) in enumerate(zip(axes,cases)):
        ax.plot(case['wind_t'],case['actual_wind'],color=mono.COLORS[0],lw=0.95)
        mono.decorate(ax,case['config'],limits);ax.set_ylim(*ylimits)
        ax.set_title(f'{chr(97+i)}   T = {case["config"]["periodic"]["period"]:g} s',loc='left',fontsize=8.5,pad=8)
        ax.set_title('Actual mean wind, U(z,t)',loc='right',fontsize=7.5,pad=8,color=mono.SECONDARY)
    axes[-1].set_xlabel(r'Time, $t$ (s)')
    fig.supylabel(r'Actual wind speed, $U$ (m s$^{-1}$)',x=0.025,fontsize=8.5)
    for suffix in args.formats:fig.savefig(out/(args.stem+'.'+suffix),dpi=600,facecolor='white')
    plt.close(fig)
    mono.write_csv(out/(args.stem+'.csv'),list(all_rows[0]),all_rows)
    mono.json_write(out/(args.stem+'_metadata.json'),dict(quantity='actual horizontal mean wind speed U(z,t)',
        height_mm=args.wind_height_mm,height_reference=args.wind_height_reference,time_range_s=limits,
        method='Linear interpolation between saved vertical profile centers; no time interpolation, smoothing, or extrapolation.',
        cases=[dict(case=str(c['path']),period_s=c['config']['periodic']['period'],absolute_height_m=c['absolute_z'],
        saved_profiles=len(c['wind_t']),nominal_profile_interval_s=float(np.median(np.diff(c['wind_t']))),
        profiles_sha256=mono.sha(c['path']/'transport_profiles.csv'),config_sha256=mono.sha(c['path']/'config.json')) for c in cases]))
    (out/(args.stem+'_caption.txt')).write_text(
        f'Actual horizontally averaged wind speed at a fixed height {args.wind_height_mm:g} mm above the {reference} '
        'for monodisperse cases with different external forcing periods. Values are vertically interpolated between saved profile centers. '
        'All panels have identical axis ranges. No temporal interpolation or smoothing is applied; lines connect saved samples only. '
        'The vertical dashed line marks periodic forcing onset. U is a local mean wind speed, distinct from the prescribed forcing signal.\n',encoding='utf-8')
    print('Saved:',out/(args.stem+'.png'))


def pooled_velocity(q,m):
    """Mass-pool cycle-bin means; never turn an empty population into V=0."""
    q=np.asarray(q,dtype=float);m=np.asarray(m,dtype=float)
    if not np.isfinite(q).all() or not np.isfinite(m).all() or np.any(m<0):raise ValueError('Invalid phase mass/momentum')
    if np.any((m==0)&(abs(q)>1e-15)):raise ValueError('Nonzero flux with zero mass')
    total=m.sum(axis=0)
    mean=np.divide(q.sum(axis=0),total,out=np.full_like(total,np.nan),where=total>0)
    individual=np.divide(q,m,out=np.full_like(q,np.nan),where=m>0)
    difference=np.where(m>0,individual-mean,0.)
    variance=np.divide(np.sum(m*difference**2,axis=0),total,out=np.full_like(total,np.nan),where=total>0)
    return mean,np.sqrt(variance),np.sum(m>0,axis=0)


def velocity_comparison(cases,args,out):
    mass_key={'Q_salt_fixed':'M_salt_fixed','Q_above_h0':'M_above_h0'}[args.flux]
    summaries=[];table=[]
    for case in cases:
        cfg=case['config'];d=case['data'];g=cfg['periodic'];T=g['period'];origin=g['start'];bins=args.phase_bins
        with (case['path']/'transport.csv').open(newline='') as f:
            source=list(csv.DictReader(f))
        mass=np.array([float(r[mass_key]) for r in source])
        if len(mass)!=len(d['time']):raise ValueError('Input changed while reading')
        lo,hi=args.phase_window or [origin+args.discard_cycles*T,d['time'][-1]]
        lo=max(lo,origin,d['time'][0]-d['window_s'][0]);hi=min(hi,d['time'][-1])
        begin=origin+math.ceil((lo-origin)/T-1e-9)*T;end=origin+math.floor((hi-origin)/T+1e-9)*T
        n=int(round((end-begin)/T))
        if n<3:raise ValueError('Need >=3 complete cycles for velocity averaging')
        if T/(np.median(d['window_s'])*bins)<2:raise ValueError('Too many phase bins for native output')
        qq=[];mm=[];occupied=[]
        for k in range(n):
            take=(d['center']>=begin+k*T)&(d['center']<begin+(k+1)*T)
            phase=(d['center'][take]-begin-k*T)/T
            index=np.minimum(bins-1,np.floor(phase*bins).astype(int))
            weights=d['window_s'][take]
            duration=np.bincount(index,weights=weights,minlength=bins)
            if np.any(duration==0):raise ValueError('Empty phase bins')
            qq.append(np.bincount(index,weights=d[args.flux][take]*weights,minlength=bins)/duration)
            mm.append(np.bincount(index,weights=mass[take]*weights,minlength=bins)/duration)
            occupied.append(np.bincount(index,weights=(mass[take]>0)*weights,minlength=bins)/duration)
        qq=np.asarray(qq);mm=np.asarray(mm)
        v,sd,contributors=pooled_velocity(qq,mm)
        phases=(np.arange(bins)+0.5)*360/bins;availability=np.mean(occupied,axis=0)
        case.update(phases=phases,velocity=v,availability=availability,contributors=contributors)
        window=dict(case=case['path'].name,period_s=T,start_s=begin,end_s=end,cycles=n)
        case['velocity_window']=window;summaries.append(window)
        for j in range(bins):
            table.append(dict(case=case['path'].name,period_s=T,phase_deg=phases[j],Vx_mass_weighted_m_s=v[j],
                weighted_between_cycle_sd_m_s=sd[j],Q_phase_mean_kg_m_s=qq[:,j].mean(),M_phase_mean_kg_m2=mm[:,j].mean(),
                nonempty_window_fraction=availability[j],contributing_cycles=int(contributors[j]),total_cycles=n))
    plt=mono.style();colors=mono.height_colors(len(cases));ref=cases[0]['config']
    fig,axes=plt.subplots(2,1,sharex=True,figsize=(180/25.4,127/25.4),gridspec_kw={'height_ratios':[3,1]})
    fig.subplots_adjust(left=0.105,right=0.88,bottom=0.12,top=0.77,hspace=0.27)
    ax,availability_ax=axes;wind=ax.twinx();handles=[]
    mono.header(fig,'Cycle-averaged particle velocity','Mass-weighted streamwise velocity | same particle selection as the flux plot')
    for i,case in enumerate(cases):
        v=case['velocity'];phase=case['phases'];w=case['velocity_window'];ls=['-','--','-.',':'][i%4]
        line,=ax.plot(phase,v,color=colors[i],lw=1.2,ls=ls,label=f'T = {w["period_s"]:g} s (n = {w["cycles"]})')
        sparse=(case['contributors']>0)&(case['contributors']<3)
        ax.plot(phase[sparse],v[sparse],ls='none',marker='o',mfc='white',mec=colors[i],ms=3,mew=0.7)
        availability_ax.plot(phase,case['availability']*100,color=colors[i],ls=ls,lw=1)
        handles.append(line)
    theta=np.linspace(0,360,1001);u=mono.forcing_wave(ref,np.radians(theta))
    wline,=wind.plot(theta,u,color=mono.WIND,lw=0.85,ls=(0,(4,3)),alpha=0.7,label='External forcing')
    handles.append(wline)
    for a in axes:mono.decorate(a,ref);a.set_xlim(0,360);a.set_xticks([0,90,180,270,360])
    ax.set_ylabel(r'Particle velocity, $V_x$ (m s$^{-1}$)')
    ax.set_ylim(*mono.range_limits([c['velocity'] for c in cases],zero=True))
    wind.set_ylabel(mono.forcing_axis(ref));wind.set_ylim(*mono.range_limits([u]))
    wind.spines['top'].set_visible(False);wind.spines['left'].set_visible(False);wind.spines['right'].set_color('#C1C9CF')
    wind.yaxis.set_major_locator(MaxNLocator(nbins=3));wind.tick_params(axis='y',colors=mono.SECONDARY,length=3,width=0.6)
    availability_ax.set_ylim(0,105);availability_ax.set_yticks([0,50,100])
    availability_ax.set_ylabel('Non-empty\nwindows (%)',fontsize=7.5)
    availability_ax.set_xlabel(r'Forcing phase, $\theta$ (deg)')
    fig.legend(handles,[h.get_label() for h in handles],loc='lower left',bbox_to_anchor=(0.10,0.82),ncol=min(4,len(handles)),borderaxespad=0)
    for suffix in args.formats:fig.savefig(out/(args.stem+'.'+suffix),dpi=600,facecolor='white')
    plt.close(fig)
    mono.write_csv(out/(args.stem+'.csv'),list(table[0]),table)
    mono.json_write(out/(args.stem+'_metadata.json'),dict(quantity='mass-weighted streamwise particle velocity',flux=args.flux,mass=mass_key,
        windows=summaries,phase_bins=args.phase_bins,
        definition='V_phase = mean_cycle(Q_phase) / mean_cycle(M_phase); not the arithmetic mean of Q/M.',
        empty_bins='undefined velocity (NaN); no zero filling or temporal interpolation',
        open_markers='Fewer than 3 contributing cycles; raw mean retained',
        availability='Duration fraction of native output windows with nonzero sampled mass, averaged across cycles',
        weighted_sd='Mass-weighted spread of cycle-bin mean velocities; not a confidence interval or within-bin particle velocity dispersion',
        sources=[dict(case=str(c['path']),transport_sha256=mono.sha(c['path']/'transport.csv')) for c in cases]))
    (out/(args.stem+'_caption.txt')).write_text(
        'Phase-averaged mass-weighted streamwise particle velocity for the same height-selected population as the flux comparison. '
        'Within each phase bin, cycle-mean particle momentum and mass are pooled before division. '
        'Empty-population velocity is undefined and plotted as a gap. Open markers indicate fewer than three contributing cycles. '
        'The lower panel reports the fraction of native output windows containing nonzero selected particle mass; it is not particle concentration. '
        'The grey curve is prescribed forcing signal, read on the right axis. Complete cycles only; early forcing cycles are included.\n',encoding='utf-8')
    print(json.dumps(summaries,indent=2));print('Saved:',out/(args.stem+'.png'))


def phase_comparison(cases,args,out):
    summaries=[]
    for case in cases:
        cfg=case['config'];d=case['data']
        directory=out/'phase_data'/case['path'].name;directory.mkdir(parents=True,exist_ok=True)
        options=SimpleNamespace(analysis_window=args.phase_window,discard_cycles=args.discard_cycles,
                                phase_bins=args.phase_bins,flux=args.flux)
        report,averaged,_=mono.phase_analysis(d,cfg,options,directory)
        case.update(report=report,averaged=averaged)
        summaries.append(dict(case=case['path'].name,period_s=cfg['periodic']['period'],
            start_s=report['window_start_s'],end_s=report['window_end_s'],cycles=report['complete_cycles'],
            phase_lag_deg=report['forcing_frequency_lag_deg'],phase_lag_s=report['forcing_frequency_lag_s']))
    plt=mono.style();colors=mono.height_colors(len(cases));ref=cases[0]['config']
    fig,ax=plt.subplots(figsize=(180/25.4,100/25.4));wind=ax.twinx()
    fig.subplots_adjust(left=0.105,right=0.88,bottom=0.17,top=0.73)
    mono.header(fig,'Cycle-averaged transport response',
        'Complete forcing cycles | equal-cycle averages | no flux normalization')
    handles=[];all_values=[]
    for i,case in enumerate(cases):
        avg=case['averaged'];phase=np.array([r['phase_deg'] for r in avg]);mean=np.array([r['Q_mean'] for r in avg])*1e3
        line,=ax.plot(phase,mean,color=colors[i],lw=1.3,ls=['-','--','-.',':'][i%4],
                      label=f'T = {case["config"]["periodic"]["period"]:g} s (n = {case["report"]["complete_cycles"]})')
        handles.append(line);all_values.append(mean)
    theta=np.linspace(0,360,1001)
    u=mono.forcing_wave(ref,np.radians(theta))
    wline,=wind.plot(theta,u,color=mono.WIND,alpha=0.75,ls=(0,(4,3)),lw=0.9,label='External forcing')
    handles.append(wline)
    mono.decorate(ax,ref);ax.set_xlim(0,360);ax.set_xticks([0,90,180,270,360])
    ax.set_ylim(*mono.range_limits(all_values,zero=True))
    ax.set(xlabel=r'Forcing phase, $\theta$ (deg)',ylabel=r'Mass flux, $Q$'+'\n'+r'($10^{-3}$ kg m$^{-1}$ s$^{-1}$)')
    wind.set_ylabel(mono.forcing_axis(ref));wind.set_ylim(*mono.range_limits([u]))
    wind.spines['top'].set_visible(False);wind.spines['left'].set_visible(False);wind.spines['right'].set_color('#C1C9CF')
    wind.yaxis.set_major_locator(MaxNLocator(nbins=3,steps=[1,2,2.5,5,10]))
    wind.tick_params(axis='y',colors=mono.SECONDARY,length=3,width=0.6)
    fig.legend(handles,[h.get_label() for h in handles],loc='lower left',bbox_to_anchor=(0.10,0.79),ncol=min(4,len(handles)),borderaxespad=0)
    for suffix in args.formats:fig.savefig(out/(args.stem+'.'+suffix),dpi=600,facecolor='white')
    plt.close(fig)
    # Separate spread plate: retain variability without obscuring the comparison.
    fig,axes=plt.subplots(len(cases),1,sharex=True,sharey=True,squeeze=False,
                          figsize=(180/25.4,(52+34*len(cases))/25.4));axes=axes[:,0]
    fig.subplots_adjust(left=0.105,right=0.88,bottom=0.10,top=0.82,hspace=0.35)
    mono.header(fig,'Cycle-to-cycle variability','Shaded bands: ±1 SD across complete cycles, not confidence intervals')
    values=[]
    for case in cases:
        m=np.array([r['Q_mean'] for r in case['averaged']])*1e3;s=np.array([r['Q_cycle_sd'] for r in case['averaged']])*1e3
        values.extend([m-s,m+s])
    ylimits=mono.range_limits(values,zero=True)
    for i,(ax,case) in enumerate(zip(axes,cases)):
        avg=case['averaged'];phase=np.array([r['phase_deg'] for r in avg]);m=np.array([r['Q_mean'] for r in avg])*1e3;s=np.array([r['Q_cycle_sd'] for r in avg])*1e3
        twin=ax.twinx();twin.plot(theta,u,color=mono.WIND,alpha=0.65,lw=0.8,ls=(0,(4,3)))
        twin.set_ylim(*mono.range_limits([u]));twin.spines['top'].set_visible(False);twin.spines['left'].set_visible(False);twin.spines['right'].set_color('#C1C9CF')
        twin.yaxis.set_major_locator(MaxNLocator(nbins=3));twin.tick_params(axis='y',labelsize=7.5,colors=mono.SECONDARY,length=3)
        ax.fill_between(phase,m-s,m+s,color=colors[i],alpha=0.16,lw=0)
        ax.plot(phase,m,color=colors[i],lw=1.25)
        mono.decorate(ax,ref);ax.set_ylim(*ylimits);ax.set_xlim(0,360);ax.set_xticks([0,90,180,270,360])
        r=case['report'];T=case['config']['periodic']['period']
        ax.set_title(f'{chr(97+i)}   T = {T:g} s',loc='left',fontsize=8.5,pad=8)
        ax.set_title(f'n = {r["complete_cycles"]} | {r["window_start_s"]:g}–{r["window_end_s"]:g} s',loc='right',fontsize=7.5,pad=8,color=mono.SECONDARY)
    axes[-1].set_xlabel(r'Forcing phase, $\theta$ (deg)')
    fig.supylabel(r'Mass flux, $Q$ ($10^{-3}$ kg m$^{-1}$ s$^{-1}$)',x=0.02,fontsize=8.5)
    fig.text(0.975,0.48,mono.forcing_axis(ref),rotation=90,va='center',ha='center',fontsize=8.5)
    for suffix in args.formats:fig.savefig(out/(args.stem+'_spread.'+suffix),dpi=600,facecolor='white')
    plt.close(fig)
    mono.write_csv(out/(args.stem+'_windows.csv'),list(summaries[0]),summaries)
    mono.json_write(out/(args.stem+'_metadata.json'),dict(mode='phase average',flux=args.flux,
        phase_bins=args.phase_bins,requested_window_s=args.phase_window,windows=summaries,
        method='Within-cycle duration-weighted phase bins, then equal weighting of complete cycles; partial cycles excluded.',
        spread='Between-cycle sample standard deviation, not a confidence interval',
        sources=[dict(case=str(c['path']),transport_sha256=mono.sha(c['path']/'transport.csv'),config_sha256=mono.sha(c['path']/'config.json')) for c in cases]))
    (out/(args.stem+'_caption.txt')).write_text(
        'Phase-averaged '+mono.FLUXES[args.flux]+' for different forcing periods. The phase is measured from the onset of periodic forcing; 0 degrees is the mean-wind upcrossing. '
        'Native flux windows are assigned using their center times. Samples are averaged in phase bins within each cycle and complete cycles receive equal weight. '
        'Partial cycles are excluded. The shared wind curve is the prescribed forcing signal. '
        'The comparison retains absolute flux units; only the horizontal coordinate is mapped to one forcing cycle. '
        'The companion spread plate shows one standard deviation between cycles, not a confidence interval. '
        'Including early forcing cycles is descriptive and does not establish cycle convergence.\n',encoding='utf-8')
    print('PHASE_WINDOWS',json.dumps(summaries,indent=2))
    print('Saved:',out/(args.stem+'.png'))


def main():
    p=argparse.ArgumentParser(description='Compare monodisperse flux and external wind across forcing periods.')
    p.add_argument('cases',type=Path,nargs='+')
    p.add_argument('--time-range',nargs=2,type=float)
    p.add_argument('--flux',choices=mono.FLUXES,default='Q_salt_fixed')
    p.add_argument('--quantity',choices=['flux','velocity','actual-wind'],default='flux')
    p.add_argument('--wind-height-mm',type=float,default=1.5,help='Fixed wind sampling height in mm; bed-relative by default')
    p.add_argument('--wind-height-reference',choices=['bed','domain'],default='bed')
    p.add_argument('--outdir',type=Path)
    p.add_argument('--stem')
    p.add_argument('--phase-average',action='store_true',help='Fold complete forcing cycles into one phase cycle')
    p.add_argument('--phase-window',nargs=2,type=float,help='Original-time interval used for complete-cycle averaging')
    p.add_argument('--discard-cycles',type=int,default=0,help='Initial forcing cycles to discard in phase-average mode')
    p.add_argument('--phase-bins',type=int,default=100)
    p.add_argument('--formats',nargs='+',choices=['pdf','svg','png'],default=['pdf','svg','png'])
    args=p.parse_args()
    args.stem=args.stem or ('mono_actual_wind_comparison' if args.quantity=='actual-wind' else 'mono_velocity_phase_comparison' if args.quantity=='velocity' else 'mono_phase_comparison' if args.phase_average else 'mono_period_comparison')
    if args.quantity=='actual-wind' and args.phase_average:p.error('Actual-wind mode currently uses time coordinates; omit --phase-average')
    if not np.isfinite(args.wind_height_mm) or args.wind_height_mm<0:p.error('Wind height must be finite and nonnegative')
    if args.quantity=='velocity' and (not args.phase_average or args.flux=='Q_all'):p.error('Velocity requires --phase-average and a height-selected flux (Q_salt_fixed or Q_above_h0)')
    if args.phase_average and args.time_range:p.error('Use --phase-window for phase averaging; --time-range is for raw time plots')
    if args.phase_window and (not np.isfinite(args.phase_window).all() or args.phase_window[0]<0 or args.phase_window[1]<=args.phase_window[0]):p.error('Invalid phase window')
    if args.discard_cycles<0 or args.phase_bins<4:p.error('Invalid phase sampling settings')
    cases=[]
    for path in args.cases:
        path=path.resolve()
        if (path/'INVALID_CASE.json').exists():
            raise ValueError(f'INVALID CASE: top contact in {path}')
        config=json.loads((path/'config.json').read_text())
        if config['diameter_min']!=config['diameter_max']:p.error('All cases must be monodisperse')
        data,error=(None,None) if args.quantity=='actual-wind' else mono.read_transport(path,config,args.flux)
        cases.append(dict(path=path,config=config,data=data,error=error))
    cases.sort(key=lambda c:c['config']['periodic']['period'])
    ref=cases[0]['config']
    for case in cases[1:]:
        c=case['config']
        for key in ['dm','ustar','Lx','Ly','saltation_zcut']:
            if not np.isclose(c[key],ref[key],rtol=0,atol=1e-12):p.error(f'Comparison requires matching {key}')
        if mono.forcing_key(c)!=mono.forcing_key(ref):p.error('Compare different drivers with plot_wind_flux.py')
        if not np.isclose(c['periodic'].get('pressure_amplitude',0),ref['periodic'].get('pressure_amplitude',0),rtol=0,atol=1e-12):p.error('Comparison requires matching pressure amplitude')
        for key in ['amplitude','start']:
            if not np.isclose(c['periodic'][key],ref['periodic'][key],rtol=0,atol=1e-12):p.error(f'Comparison requires matching {key}')
    out=(args.outdir or cases[0]['path']/'mono_analysis').resolve();out.mkdir(parents=True,exist_ok=True)
    if args.quantity=='actual-wind':return actual_wind_comparison(cases,args,out)
    if args.quantity=='velocity':return velocity_comparison(cases,args,out)
    if args.phase_average:return phase_comparison(cases,args,out)
    limits=args.time_range or [0.,min(case['data']['time'][-1] for case in cases)]
    if not np.isfinite(limits).all() or limits[0]<0 or limits[1]<=limits[0]:p.error('Invalid time range')
    for case in cases:
        d=case['data'];case['mask']=(d['center']>=limits[0])&(d['center']<=limits[1])
        if not case['mask'].any():p.error('Requested time range has no samples')
    plt=mono.style();n=len(cases)
    fig,axes=plt.subplots(n,1,sharex=True,sharey=True,squeeze=False,
                          figsize=(180/25.4,(58+36*n)/25.4))
    axes=axes[:,0]
    fig.subplots_adjust(left=0.105,right=0.88,bottom=0.095,top=0.83,hspace=0.32)
    mono.header(fig,'Period dependence of aeolian transport',
        f'Monodisperse {ref["dm"]*1e6:g} '+r'$\mu$m'+
        rf'  |  $u_{{*,0}}={ref["ustar"]:g}$ m s$^{{-1}}$  |  $A={ref["periodic"].get("pressure_amplitude",ref["periodic"]["amplitude"]):g}$ m s$^{{-1}}$')
    qlimits=mono.range_limits([c['data'][args.flux][c['mask']]*1e3 for c in cases],zero=True)
    ulimits=mono.range_limits([c['data'][mono.forcing_key(ref)] for c in cases])
    handles=None
    for i,(ax,case) in enumerate(zip(axes,cases)):
        c=case['config'];d=case['data'];T=c['periodic']['period'];wind=ax.twinx()
        qline,=ax.plot(d['center'],d[args.flux]*1e3,color=mono.COLORS[0],lw=0.75,label='Particle mass flux')
        uline,=wind.plot(d['time'],d[mono.forcing_key(ref)],color=mono.WIND,alpha=0.68,lw=0.8,ls=(0,(4,3)),label=mono.forcing_name(ref))
        mono.decorate(ax,c,limits);ax.set_ylim(*qlimits);wind.set_ylim(*ulimits)
        wind.spines['top'].set_visible(False);wind.spines['left'].set_visible(False)
        wind.spines['right'].set_color('#C1C9CF')
        wind.yaxis.set_major_locator(MaxNLocator(nbins=3,steps=[1,2,2.5,5,10]))
        wind.tick_params(axis='y',labelsize=7.5,colors=mono.SECONDARY,length=3,width=0.6)
        ax.set_zorder(wind.get_zorder()+1);ax.patch.set_visible(False)
        ax.set_title(f'{chr(97+i)}   T = {T:g} s',loc='left',fontsize=8.5,pad=8,color=mono.INK)
        start=max(limits[0],c['periodic']['start']);cycles=max(0.,limits[1]-start)/T
        ax.set_title(f'{cycles:g} forcing cycles shown',loc='right',fontsize=7.5,pad=8,color=mono.SECONDARY)
        handles=[qline,uline]
    fig.legend(handles,[h.get_label() for h in handles],loc='lower left',bbox_to_anchor=(0.10,0.875),ncol=2,borderaxespad=0)
    axes[-1].set_xlabel(r'Time, $t$ (s)')
    fig.supylabel(r'Mass flux, $Q$ ($10^{-3}$ kg m$^{-1}$ s$^{-1}$)',x=0.02,fontsize=8.5)
    fig.text(0.975,0.48,mono.forcing_name(ref)+', '+mono.forcing_axis(ref),
             rotation=90,va='center',ha='center',fontsize=8.5,color=mono.WIND)
    out=(args.outdir or cases[0]['path']/'mono_analysis').resolve();out.mkdir(parents=True,exist_ok=True)
    for suffix in args.formats:
        fig.savefig(out/(args.stem+'.'+suffix),dpi=600,facecolor='white')
    plt.close(fig)
    meta=dict(flux=args.flux,definition=mono.FLUXES[args.flux],time_range_s=limits,
        additional_smoothing='none',flux_time='native output-window centers',shared_Q_limits=qlimits,
        shared_wind_limits=ulimits,cases=[dict(directory=str(c['path']),period_s=c['config']['periodic']['period'],
        rows=len(c['data']['time']),forcing_error_m_s=c['error'],transport_sha256=mono.sha(c['path']/'transport.csv'),
        config_sha256=mono.sha(c['path']/'config.json')) for c in cases])
    mono.json_write(out/(args.stem+'_metadata.json'),meta)
    (out/(args.stem+'_caption.txt')).write_text(
        f'Time series of {mono.FLUXES[args.flux]} (left axis) and prescribed forcing signal (right axis) '
        'for monodisperse cases with different forcing periods. All panels use identical axis ranges. '
        'Flux is averaged over native output windows and plotted at window centers; no additional smoothing or decimation is used. '
        'The vertical dashed line marks periodic forcing onset. Noninteger numbers of forcing cycles are retained as observed.\n',encoding='utf-8')
    print('Saved:',out/(args.stem+'.png'))


if __name__=='__main__':main()
