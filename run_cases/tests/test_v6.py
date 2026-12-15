"""Regression cases for complete transport excursions and strict point pairing."""
import csv
import json
import math
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import analyze_branches as b
from diagnostics.branch_events import excursions,level_crossing


class V6(unittest.TestCase):
    def test_phase_sweep(self):
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp)
            cfg=dict(seed=1,dt=.002,Lx=.04,Ly=.0016,dm=.0002,rho_p=2650.,ustar=.412,saltation_zcut=.0036,
                     periodic=dict(amplitude=.103,start=0.,period=1.))
            (p/'config.json').write_text(json.dumps(cfg))
            for lag in (0,45,90,120,150,169,180,230,270,315):
                with (p/'transport.csv').open('w',newline='') as f:
                    w=csv.writer(f)
                    w.writerow('step time window_s Q_salt_fixed M_salt_fixed Q_all ustar_applied'.split())
                    for i in range(1,3001):
                        t=i*.002
                        q=1+.8*math.sin(2*math.pi*(t-.001)-math.radians(lag))
                        w.writerow([i,t,.002,q,1,q,.412+.103*math.sin(2*math.pi*t)])
                stats=b.analyze(p,p/'out',anchor='trough',definition='range')
                self.assertEqual(stats['paired_levels'],32,lag)
                self.assertEqual(stats['interval_count'],32)
                with (p/'out/branch_pairs.csv').open() as f:
                    pairs=list(csv.DictReader(f))
                if lag in (150,169):
                    self.assertTrue(any(r['rise_cross_wind_cycle']!=r['fall_cross_wind_cycle']
                                        for r in pairs if r['kind']=='level'))
                for r in pairs:
                    if r['kind']=='band':
                        self.assertEqual(r['status'],'interval')
                        self.assertFalse(r['diff_match_Q'])
                    else:
                        self.assertLessEqual(float(r['relative_mismatch']),.02)
                        self.assertLessEqual(float(r['rise_target_rel_error']),.02)
                        self.assertLessEqual(float(r['fall_target_rel_error']),.02)
                        self.assertLess(float(r['fall_slope']),0.)
                        self.assertGreater(float(r['rise_slope']),0.)

    def test_off_target_and_interval(self):
        r=dict(event_id=2,cycle=1,definition='peak',kind='level',low=.7,high=.7,peak_quality='single_peak',
               status='included',branch='rise',match_Q=.9,target_Q=1.,start_step=10,end_step=20)
        f=dict(r,branch='fall',match_Q=.9,start_step=40,end_step=50)
        self.assertEqual(b.pair_rows([r,f])[0]['status'],'off_target')
        i=b.pair_rows([dict(r,kind='band'),dict(f,kind='band',match_Q=.4)])[0]
        self.assertEqual(i['status'],'interval')
        self.assertFalse(i['within_point_tolerance'])
        self.assertNotIn('diff_match_Q',i)
        rows=[dict(v,event_id=j) for j in (1,2) for v in (r,f)]
        self.assertEqual(len(b.pair_rows(rows)),2)

    def test_turning_points_and_edges(self):
        self.assertEqual(level_crossing([0,1,2,3],[0,2,0,3],3,1,True),(None,2))
        t=[i/100 for i in range(301)]
        self.assertEqual(excursions(t,[1]*301,0,1,0,0,.01,0),[])
        self.assertTrue(all(e['quality']=='incomplete_edge' for e in
                      excursions(t,[1-abs(x-1.5)/2 for x in t],0,1,0,0,.01,0)))
        y=[max(.1,1-10*abs(x%1-.4),.99-10*abs(x%1-.6)) for x in t]
        self.assertTrue(any(e['quality']=='multiple_near_peaks' for e in excursions(t,y,0,1,0,0,.01,0)))

    def test_overlapping_windows_and_boundaries(self):
        with tempfile.TemporaryDirectory() as tmp:
            f=Path(tmp)/'flights.csv'
            rows=[dict(id=s,type=2,takeoff_step=s,end_step=s+5,complete=True,left_censored=False,
                       mode='saltation',origin='unknown',rise_over_d=2,launch_vz_m_s=.2,flight_s=.001,
                       rise_m=.0004,dx_m=.002,launch_angle_deg=s,prehit_vx_m_s=.8) for s in (10,20,30)]
            b.write_table(f,rows,[])
            windows=[dict(status='included',kind=k,start_step=a,end_step=z,duration_s=.001)
                     for k,a,z in [('level',10,20),('level',10,30),('band',20,30)]]
            b.add_flights(windows,f,dict(Lx=.1,Ly=.02,output_steps=10))
            self.assertEqual([w['n_bed_launch'] for w in windows],[1,2,1])
            self.assertEqual([w['mean_launch_angle_deg'] for w in windows],[20,25,30])
            self.assertEqual([w['n_prehit'] for w in windows],[1,2,1])


if __name__=='__main__':unittest.main()
