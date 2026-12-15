"""Evidence paths, unassigned launches, work averaging and old schema compatibility."""
import argparse
import csv
from pathlib import Path
import sys
import tempfile
import unittest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import prepare
import analyze_motion as m
import analyze_branches as b

class LaunchTest(unittest.TestCase):
    def settings(self,*args):
        p=argparse.ArgumentParser()
        prepare.add_motion_arguments(p)
        a=p.parse_args(args);a.gust_amplitude=.1;a.dt=5e-7
        return prepare.motion_settings(a)

    def test_switch(self):
        s=self.settings()
        self.assertEqual((s['origin_schema'],s['origin_chain_s'],s['dump_every']),(4,.0002,10000))
        self.assertEqual(self.settings('--motion-criteria','legacy')['origin_model'],'legacy')
        self.assertEqual(self.settings('--origin-model','legacy')['criteria'],'v3')
        for opt,val in [('chain-s','.003'),('chain-s','1.e-8'),('approach','0'),('work-factor','nan')]:
            with self.assertRaises(ValueError):self.settings('--origin-'+opt,val)

    def test_bounds(self):
        pair=dict(status='paired',kind='level',cycle=1,definition='range',low=.5,high=.5)
        for side,n,k,u in [('rise',10,6,2),('fall',10,2,3)]:
            for name in b.ORIGINS:pair[side+'_n_launch_'+name]=0
            pair[side+'_n_launch_resolved']=n
            pair[side+'_n_launch_unknown']=u
            pair[side+'_n_launch_rebound']=k
            pair[side+'_n_launch_mixed_candidate']=n-u-k
        r={row['origin']:row for row in b.origin_bounds([pair])}
        self.assertAlmostEqual(r['rebound']['diff_min'],.1)
        self.assertAlmostEqual(r['rebound']['diff_max'],.6)
        self.assertEqual(r['rebound']['direction'],'rise_higher')
        self.assertEqual(r['splash_candidate']['direction'],'undetermined')
        self.assertEqual(list(b.origin_bounds([dict(pair,fall_n_launch_resolved=0)])),[])

    def test_directed_chain(self):
        d=dict.fromkeys(m.EVIDENCE,0)
        d.update(id=3,takeoff_step=100,root_id=1,root_step=80,parent_id=2,transfer_step=85,
                 origin=5,origin_flags=4,reason_code=8,grade_code=1,chain_depth=2,
                 pre_steps=98,pre_supported_steps=90,normal_N=.03,approach_m_s=.02)
        m.validate_evidence(d)
        for k,v in [('root_id',3),('root_step',85),('parent_id',1),('transfer_step',101),
                    ('origin_flags',0),('normal_N',0),('pre_supported_steps',99)]:
            with self.assertRaises(ValueError):m.validate_evidence(dict(d,**{k:v}))
        m.validate_evidence(dict(d,origin=6,origin_flags=12,reason_code=10))

    def test_unknown_launch_and_transport_have_different_denominators(self):
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp)
            cfg=dict(motion=self.settings(),output_steps=1000,Lx=1.,Ly=1.)
            windows=[dict(kind='level',status='included',Q_supported=0.,Q_layer=4. if a==0 else 6.,start_step=a,end_step=2000,duration_s=(2000-a)*5e-7)
                     for a in [0,1000]]
            rows=[]
            for i,start,label in [(1,500,'unknown'),(2,1000,'mixed_candidate')]:
                r=dict.fromkeys(m.EVIDENCE,0)
                r.update(id=i,type=2,launch_vz_m_s=.1,flight_s=.001,rise_m=.00012,dx_m=.0003,origin=label,takeoff_step=start,end_step=3000,complete=True,
                         left_censored=False,mode='short_hop',rise_over_d=.6,origin_reason='short_history' if i==1 else 'wind_and_collision',
                         pre_duration_s=.0001,pre_steps=200 if i==2 else 0,pre_W_drag_J=3*i)
                rows.append(r)
            b.write_table(p/'flight.csv',rows,[])
            paths=[p/'carry.csv']
            paths[0].write_text('window_end_step,id,takeoff_step,Q_time\n1000,1,500,.001\n2000,2,1000,.003\n')
            info=b.add_flights(windows,p/'flight.csv',cfg,True,b.contributing_flights(paths))
            b.add_carry(windows,paths,info,[dict(step=1000),dict(step=2000)],True,True)
            # A takeoff at exactly step 1000 is carried into (1000,2000].
            self.assertEqual([w['launch_unknown_fraction'] for w in windows],[.5,None])
            self.assertEqual([w['n_bed_launch'] for w in windows],[2,0])
            self.assertEqual([w['resolved_unknown_fraction'] for w in windows],[.25,0.])
            self.assertEqual(windows[0]['n_unknown_short_history'],1)
            self.assertEqual(windows[0]['mean_pre_W_drag_J'],6.)
            self.assertEqual(windows[0]['n_launch_budget'],1)
if __name__=='__main__':unittest.main()
