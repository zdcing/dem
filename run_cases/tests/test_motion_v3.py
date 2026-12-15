"""Checks for force-aware diagnostics and conservative matched profiles."""
import argparse
import csv
import json
from pathlib import Path
import sys
import tempfile
import unittest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import analyze_branches as branches
from diagnostics import motion_profiles as profiles
import prepare

class MotionV3(unittest.TestCase):
    def options(self,*args):
        p=argparse.ArgumentParser()
        prepare.add_motion_arguments(p)
        a=p.parse_args(args)
        a.dt=5e-7
        a.gust_amplitude=.1
        return prepare.motion_settings(a)

    def test_defaults(self):
        m=self.options()
        self.assertEqual((m['criteria'],m['dump_every'],m['creep_window_s']),('v3',10000,.005))
        self.assertEqual(tuple(m['profile_edges_dm']),profiles.EDGES)
        old=self.options('--motion-criteria','legacy')
        self.assertEqual((old['creep_window_s'],old['creep_net_dm']),(.02,.5))
        self.assertNotIn('support_on',old)

    def test_invalid_support(self):
        for flag,val in [('support-off','.06'),('support-fraction','1.1'),('gap-s','.001'),
                         ('support-cos','-0.1'),('support-on','inf'),('gap-dm','nan')]:
            with self.subTest(flag=flag),self.assertRaises(ValueError):
                self.options('--motion-'+flag,val)

    def test_height(self):
        profile=[dict(z_lo_m=0,z_hi_m=1,Q_pos=900),dict(z_lo_m=1,z_hi_m=3,Q_pos=2),
                 dict(z_lo_m=3,z_hi_m=4,Q_pos=2)]
        self.assertEqual(profiles.heights(profile,1,.5),(2.,0.,2.))
        self.assertAlmostEqual(profiles.heights(profile,1,.9)[0],2.8)
        self.assertEqual(profiles.heights(profile,4,.9),(None,None,None))

    def test_profile_closure_and_corruption(self):
        cfg=dict(dm=1.,Lz=104.,saltation_zcut=2.5,output_steps=1000,N_mobile=2,n_impactors=1,motion=self.options())
        edges=[0.]+[2.+k for k in profiles.EDGES]+[104.]
        data=[dict(step=1000,time=.0005,Q_all=2.)]
        layer=[dict(step=1000,N_layer=2,M_layer=2,Q_layer=3,**dict.fromkeys(profiles.STATES,0.))]
        layer[0]['Q_saltation']=3.
        w=dict(cycle=1,definition='range',kind='level',low=.4,high=.4,branch='rise',
               start_s=0.,end_s=.0005,status='included',start_step=0,end_step=1000,n_transport=1,Q_all=2.,Q_layer=3.)
        with tempfile.TemporaryDirectory() as tmp:
            path=Path(tmp)/'motion_profile.csv'
            with path.open('w',newline='') as f:
                writer=csv.writer(f)
                writer.writerow(('step','time','bin','z_lo_m','z_hi_m')+profiles.METRICS)
                for j in range(14):
                    r=dict.fromkeys(profiles.METRICS,0.)
                    if j==3:r.update(N=1,M=1,Q=-1,Q_down=-1,Q_creep=-1,Q_low_slip=-1)
                    if j in (4,5):r.update(N=1,M=1,Q=j-3,Q_up=j-3,Q_pos=j-3,Q_saltation=j-3)
                    writer.writerow([1000,.0005,j,edges[j],edges[j+1],*r.values()])
            def read():return profiles.aggregate(Path(tmp),cfg,data,layer,[w])
            self.assertEqual(len(read()[0]),14)
            self.assertEqual([w['Q_above_'+tag] for tag in ('0d','0p5d','1d','2d')],[2.,3.,2.,0.])
            self.assertEqual(w['all_Q_creep'],-1)
            lines=path.read_text().splitlines()
            path.write_text('\n'.join(lines[:-1]))
            with self.assertRaisesRegex(ValueError,'Incomplete'):read()
            parts=lines[4].split(',')
            parts[5+profiles.METRICS.index('Q_low_slip')]='0'
            lines[4]=','.join(parts)
            path.write_text('\n'.join(lines))
            with self.assertRaisesRegex(ValueError,'slip partition'):read()

    def test_same_flux_distinct_heights(self):
        # One symmetric triangular cycle. All rising transport is in bin 4,
        # falling transport in bin 5. Both halves have exactly one carrier.
        with tempfile.TemporaryDirectory() as tmp:
            folder=Path(tmp)
            cfg=dict(dt=.00001,Lx=1.,Ly=1.,rho_p=2.,dm=.001,Lz=.11,seed=3,ustar=1.,
                     saltation_zcut=.0025,periodic=dict(amplitude=.1,period=1.,start=0.),
                     output_steps=1000,N_mobile=1,n_impactors=0,motion=self.options())
            (folder/'config.json').write_text(json.dumps(cfg))
            edges=[0.]+[.002+v*.001 for v in profiles.EDGES]+[.11]
            flow=[];planes=[];prof=[];carry=[]
            # Include one guard sample outside each trough so V6 can
            # distinguish this complete excursion from a truncated record.
            for i in range(1,103):
                t=i*.01-.015
                q=1+4*min(t,1-t) if 0<t<1 else 1.1
                base=dict(step=1000*i,time=i*.01,window_s=.01)
                flow.append(dict(**base,Q_salt_fixed=q,M_salt_fixed=1,Q_all=q,ustar_applied=1))
                r=dict.fromkeys(branches.SUM_KEYS+profiles.STATES+tuple('Q_origin_'+s for s in branches.ORIGINS),0.)
                r.update(**base,Q_layer=q,M_layer=1,N_layer=1,P_start=0,P_end=0,Q_saltation=q,
                         Q_up=q,Q_down_or_level=0,Q_height_0_2mm=q,Q_height_2_12mm=0,Q_height_ge12mm=0,
                         Q_supported=0,Q_origin_unknown=q)
                planes.append(r)
                for j in range(14):
                    row=dict(step=i*1000,time=i*.01,bin=j,z_lo_m=edges[j],z_hi_m=edges[j+1])
                    row.update(dict.fromkeys(profiles.METRICS,0.))
                    if j==(4 if i<=51 else 5):row.update(Q=q,M=1,N=1,Q_saltation=q,Q_pos=q,Q_up=q)
                    prof.append(row)
                carry.append(dict(window_end_step=1000*i,id=1,takeoff_step=1,Q_time=q*.01))
            for name,rows in [('transport',flow),('motion_layer',planes),('motion_profile',prof),
                              ('motion_carry.rank000000',carry)]:
                branches.write_table(folder/(name+'.csv'),rows,[])
            (folder/'motion_flights.csv').write_text('id,type,takeoff_step,end_step,mode,complete,left_censored,rise_over_d,origin\n1,2,1,103000,saltation,True,False,1.5,mixed_candidate\n')
            out=folder/'out'
            report=branches.analyze(folder,out,discard=0,definition='range',smooth_s=0,levels=(.5,))
            self.assertEqual(report['paired_levels'],1)
            with (out/'branch_pairs.csv').open() as stream:
                pair=next(r for r in csv.DictReader(stream) if r['kind']=='level')
            self.assertAlmostEqual(float(pair['diff_match_Q']),0.)
            self.assertAlmostEqual(float(pair['rise_Q_final_saltation']),2.)
            self.assertAlmostEqual(float(pair['fall_share_Q_final_saltation']),1.)
            self.assertAlmostEqual(float(pair['diff_H50_m']),-.00075)
            self.assertAlmostEqual(float(pair['rise_Q_final_origin_mixed_candidate']),2.)
            self.assertAlmostEqual(float(pair['fall_resolved_unknown_fraction']),0.)
            with (out/'branch_profiles.csv').open() as stream:
                rows=[r for r in csv.DictReader(stream) if r['kind']=='level' and r['pair_status']=='paired']
            self.assertEqual(len(rows),28)

    def test_retrospective_flux(self):
        w=dict(status='included',duration_s=.5,start_step=0,end_step=1000,Q_supported=2.,Q_layer=14.)
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp)/'carry.csv'
            p.write_text('window_end_step,id,takeoff_step,Q_time\n1000,1,0,1\n1000,2,30,2\n1000,3,50,3\n')
            flights={(2,30):(2,1200,3),(3,50):(0,1100,4)}
            branches.add_carry([w],[p],flights,[dict(step=1000)],final_modes=True)
            self.assertEqual([w['Q_final_'+key] for key in ('saltation','short_hop','unassigned')],[4.,6.,2.])
            self.assertEqual(w['Q_final_hop_1d'],4.)

if __name__=='__main__':unittest.main()
