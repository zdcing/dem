"""Regression checks for paired flux, real event times and signed window transport."""
import argparse
import csv
import json
import math
from pathlib import Path
import sys
import tempfile
import unittest

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
import analyze_branches as branches
import analyze_motion as motion
import prepare


class BranchTests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.folder=Path(self.tmp.name)
        cfg=dict(dt=.01,Lx=1.,Ly=1.,rho_p=2.,dm=.1,seed=3,ustar=1.,saltation_zcut=.2,
                 periodic=dict(amplitude=.1,period=1.,start=0.),grain_distribution=dict(kind='monodisperse'))
        (self.folder/'config.json').write_text(json.dumps(cfg))

    def test_air_phase_sampled_at_window_end(self):
        rows=[]
        for i in range(1,18):
            t=i*.057
            v=3+.4*math.sin(2*math.pi*t-math.radians(63))
            rows.append(dict(time=t,**dict.fromkeys(branches.AIR_PROBES,v)))
        result=branches.air_harmonics(rows,0.,2*math.pi)
        self.assertAlmostEqual(result['air_U_5d_amplitude'],.4)
        self.assertAlmostEqual(result['air_U_5d_lag_deg'],63.)
        self.assertEqual(branches.air_harmonics(rows[:2],0.,2*math.pi),{})

    def scalar(self,base=2.,flat=False):
        cols=('step','time','window_s','Q_salt_fixed','M_salt_fixed','Q_all','ustar_applied')
        with (self.folder/'transport.csv').open('w',newline='') as out:
            w=csv.writer(out);w.writerow(cols)
            for i in range(1,426):
                t=i*.01
                q=base if flat else base+math.sin(2*math.pi*(t-.005-.05))
                w.writerow((i,t,.01,q,1,q,1+.1*math.sin(2*math.pi*t)))

    def table(self,name):
        with (self.folder/'out'/name).open(newline='') as f:return list(csv.DictReader(f))

    def test_cycle_phase_and_float_edges(self):
        self.scalar()
        out=branches.analyze(self.folder,self.folder/'out',discard=1,smooth_s=0,levels=(.3,.5,.7))
        self.assertEqual(out['cycle_count'],3)
        for r in self.table('branch_cycles.csv'):
            self.assertAlmostEqual(float(r['harmonic_lag_deg']),18.,places=7)
            self.assertAlmostEqual(float(r['Q_mean']),2.,places=9)
        rows=self.table('branch_pairs.csv')
        row=next(r for r in rows if r['definition']=='range' and r['low']=='0.7' and r['kind']=='level')
        self.assertEqual(row['status'],'paired')
        self.assertLess(float(row['rise_cross_s']),float(row['fall_cross_s']))
        self.assertAlmostEqual(float(row['diff_V']),float(row['diff_Q']))
        self.assertTrue(any(r['definition']=='peak' and r['status']=='unpaired' for r in rows))
        wind=next(r for r in self.table('branch_wind_pairs.csv') if r['wind_range_fraction']=='0.5')
        self.assertAlmostEqual(float(wind['target_ustar']),1.)
        self.assertAlmostEqual(float(wind['Q_rising_minus_falling']),-2*math.sin(math.pi/10),places=3)
        screened=branches.analyze(self.folder,self.folder/'out',discard=0,smooth_s=0,cycle_tolerances=(1e-8,1e-8,1e-8))
        self.assertEqual(screened['cycle_repeatability']['status'],'within_tolerances')
        self.assertAlmostEqual(float(self.table('branch_cycles.csv')[-1]['harmonic_lag_change_deg']),0)

    def test_air_pairs_and_cycle_timing(self):
        self.scalar()
        p=self.folder/'transport.csv'
        with p.open() as f:rows=list(csv.DictReader(f))
        for r in rows:
            t=float(r['time'])
            r.update(dict.fromkeys(branches.AIR_PROBES,2+.4*math.sin(2*math.pi*t-math.pi/3)))
            r.update(clipped_updates=0,wind_updates=10,min_air_stress_ratio=-.05,air_negative_updates=1,
                     air_max_residual=1e-8,air_budget_residual=0,air_J_grains=.001,air_J_top=.002,
                     air_J_wall=.001,air_J_remap=0,air_momentum_start=1,air_momentum_end=1)
        with p.open('w',newline='') as f:
            w=csv.DictWriter(f,fieldnames=rows[0].keys())
            w.writeheader()
            w.writerows(rows)
        result=branches.analyze(self.folder,self.folder/'out',discard=1,smooth_s=0,levels=(.3,.5,.7))
        self.assertEqual(result['air']['solver'],'unsteady')
        for c in self.table('branch_cycles.csv'):
            self.assertAlmostEqual(float(c['air_U_5d_lag_deg']),60.)
        pairs=[p for p in self.table('branch_pairs.csv') if p['status']=='paired']
        self.assertTrue(pairs)
        for p in pairs:
            self.assertAlmostEqual(float(p['rise_air_J_grains_per_s']),.1)
            self.assertAlmostEqual(float(p['fall_air_negative_fraction']),.1)
            self.assertAlmostEqual(float(p['diff_air_U_5d']),float(p['rise_air_U_5d'])-float(p['fall_air_U_5d']))

    def test_total_matching_keeps_fixed_layer_mass_and_velocity(self):
        self.scalar()
        file=self.folder/'transport.csv'
        with file.open() as f:rows=list(csv.DictReader(f))
        for r in rows:r['Q_salt_fixed']='0.75'
        with file.open('w',newline='') as f:
            w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
        result=branches.analyze(self.folder,self.folder/'out')
        self.assertGreater(result['paired_levels'],0)
        p=next(x for x in self.table('branch_pairs.csv') if x['kind']=='level' and x['status']=='paired')
        self.assertEqual(float(p['rise_V']),.75)
        self.assertEqual(p['rise_match_Q'],p['rise_Q_all'])
        self.assertNotEqual(p['rise_match_Q'],p['rise_Q'])
        result=branches.analyze(self.folder,self.folder/'out',match_flux='fixed')
        self.assertEqual(result['complete_pairs'],0)

    def test_discard_respects_trough_anchor(self):
        self.scalar()
        branches.analyze(self.folder,self.folder/'out',anchor='trough',discard=1)
        self.assertAlmostEqual(float(self.table('branch_cycles.csv')[0]['start_s']),1.75)

    def test_mismatch_and_overlap_excluded(self):
        r=dict(cycle=1,definition='peak',kind='level',low=.7,high=.7,peak_quality='single_peak',
               status='included',branch='rise',match_Q=1.,target_Q=1.,start_step=10,end_step=20)
        f=dict(r,branch='fall',match_Q=.9,start_step=40,end_step=50)
        pair=branches.pair_rows([r,f])[0]
        self.assertEqual(pair['status'],'mismatch')
        self.assertNotIn('diff_match_Q',pair)
        f.update(match_Q=1.,start_step=19)
        self.assertEqual(branches.pair_rows([r,f])[0]['status'],'overlap')

    def test_flat_signal_cannot_create_a_paired_branch(self):
        self.scalar(flat=True)
        report=branches.analyze(self.folder,self.folder/'out')
        self.assertEqual(report['complete_pairs'],0)
        self.assertTrue(all(r['peak_quality']=='flat_or_no_positive_flux' for r in self.table('branch_cycles.csv')))

    def test_launch_and_landing_on_opposite_branches(self):
        row=dict(id=17,type=2,takeoff_step=10,end_step=32,complete=True,left_censored=False,mode='saltation',
                 origin='unknown',launch_vz_m_s=.3,flight_s=.22,rise_m=.11,rise_over_d=1.1,dx_m=.02,
                 dy_m=0,impact_step=-1,partner_id=0,drag_work_J=0)
        path=self.folder/'flights.csv'
        with path.open('w',newline='') as stream:
            w=csv.DictWriter(stream,fieldnames=motion.FIELDS);w.writeheader();w.writerow(row)
        windows=[dict(status='included',kind='band',definition='range',start_step=a,end_step=b,duration_s=.2)
                 for a,b in [(0,20),(20,40)]]
        levels=branches.add_flights(windows,path,dict(Lx=1.,Ly=1.),True)
        self.assertEqual(windows[0]['n_origin_unknown'],1)
        self.assertEqual(windows[0]['n_origin_splash_candidate'],0)
        self.assertEqual(windows[1]['n_bed_land'],1)
        self.assertEqual(windows[1]['n_bed_launch'],0)
        self.assertIsNone(windows[0]['mean_launch_angle_deg'])
        carry=self.folder/'carry.csv'
        carry.write_text('window_end_step,id,takeoff_step,Q_time\n20,17,10,.003\n40,17,10,-.001\n')
        branches.add_carry(windows,[carry],levels,[{'step':20},{'step':40}])
        self.assertAlmostEqual(windows[0]['Q_final_hop_1d'],.015)
        self.assertAlmostEqual(windows[1]['Q_final_hop_1d'],-.005)
        self.assertAlmostEqual(windows[0]['Q_air_new'],.015)
        self.assertAlmostEqual(windows[1]['Q_air_carried_in'],-.005)
        self.assertEqual(windows[1]['Q_air_new'],0.)
        self.assertEqual(motion.required_flight_steps(.0001,5e-7),200)
        self.assertEqual(motion.required_flight_steps(.00010001,5e-7),201)
        self.assertEqual(windows[0]['Q_final_hop_2d'],0)
        with carry.open('a') as f:f.write('40,17,10,-.001\n')
        with self.assertRaisesRegex(ValueError,'Duplicate'):branches.add_carry(windows,[carry],levels,[{'step':20},{'step':40}])

    def test_storage_options_preserve_legacy_and_split_periodic_outputs(self):
        p=argparse.ArgumentParser();prepare.add_motion_arguments(p);prepare.add_periodic_arguments(p)
        steady=p.parse_args([]);steady.dt=.0000005
        self.assertEqual(prepare.motion_settings(steady)['dump_every'],10000)
        args=p.parse_args(['--gust-amplitude','.1','--motion-count-every','400'])
        args.dt=.0000005;settings=prepare.motion_settings(args)
        self.assertEqual((settings['event_mode'],settings['dump_every'],settings['every']),('compact',10000,400))
        self.assertIsNone(settings['dump_window'])
        args.dt=1e-6
        self.assertEqual(prepare.motion_settings(args)['dump_every'],5000)
        args.motion_dump_window=[5.,6.];self.assertEqual(prepare.motion_settings(args)['dump_every'],5000)
        args.motion_dump_every=0
        with self.assertRaisesRegex(ValueError,'window'):prepare.motion_settings(args)


if __name__=='__main__':unittest.main()

