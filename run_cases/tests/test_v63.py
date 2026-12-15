"""V6.3 geometry, clean calibration and phase tests."""
import json,math,sys,tempfile,unittest
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import prepare,calibrate_upper,analyze_branches,test_periodic_prepare
from diagnostics import upper_checks

class Upper(unittest.TestCase):
    def test_independent_heights(self):
        fix=test_periodic_prepare.PeriodicPrepareTests()
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp)/'v63'
            prepare.generate(fix.args(p,wind_alpha=None,gust_amplitude=.103,dem_top_m=.035,air_top_m=.029,wind_ref_m=.008))
            fix.settled(p)
            c=json.loads((p/'config.json').read_text())
            self.assertEqual(c['Lz'],.035)
            self.assertEqual(c['upper']['air_cells'],145)
            self.assertAlmostEqual(c['upper']['z_ref_m'],.0084)
            self.assertAlmostEqual(c['motion']['dump_every']*c['dt'],.005)
            for name in ['in.transport.lmp','in.continue.lmp']:
                script=(p/name).read_text()
                self.assertNotIn(' wall/reflect ',script)
                self.assertIn(' upper64 ',script)
                self.assertIn(' sine ',script)
    def test_invalid(self):
        f=test_periodic_prepare.PeriodicPrepareTests()
        with tempfile.TemporaryDirectory() as tmp:
            for i,kw in enumerate([dict(dem_top_m=-1),dict(air_top_m=.009),dict(wind_ref_m=math.nan),
                    dict(wind_solver='coupled',air_top_m=.2),dict(target_ref_amplitude=0)]):
                with self.assertRaises(ValueError):prepare.generate(f.args(Path(tmp)/str(i),wind_alpha=None,gust_amplitude=.03,**kw))
    def test_preserve_stress(self):
        def pilot(u,a):return dict(U_ref_A1_mps=a+.1*a*a,u=u,a=a)
        v=calibrate_upper.tune(pilot,.412,.103,.03)
        self.assertLess(abs(v['U_ref_A1_mps']-.03),3e-5)
        self.assertAlmostEqual(v['u']**2+.5*v['a']**2,.412**2+.5*.103**2)
        with self.assertRaises(ValueError):calibrate_upper.tune(pilot,.412,.103,.4)
    def test_phase_reference(self):
        fields=analyze_branches.AIR_PROBES+upper_checks.PROBES
        rows=[dict(time=i/40,**{k:2+.02*math.sin(2*math.pi*i/40-math.radians(172)) for k in fields}) for i in range(1,41)]
        r=analyze_branches.air_harmonics(rows,0,2*math.pi)
        r['harmonic_lag_deg']=-178.
        upper_checks.cycle_metrics(r)
        self.assertAlmostEqual(r['Q_lag_vs_air_U_5d_deg'],10.)
        self.assertAlmostEqual(r['clean_U_ref_amplitude'],.02)
        self.assertAlmostEqual(r['air_U_ref_over_clean_U_ref'],1.)
    def test_first_wind_cycle_retained(self):
        p=analyze_branches.AIR_PROBES+upper_checks.PROBES
        cfg=dict(periodic=dict(start=1.,period=1.),pilot_request=dict(target=.02))
        data=[dict(time=i/20,window_s=.05,**{k:2+.02*math.sin(2*math.pi*i/20) for k in p}) for i in range(1,68)]
        result=list(analyze_branches.wind_cycles(data,[0.]+[r['time'] for r in data],cfg))
        self.assertEqual([r['cycle'] for r in result],[1,2])
        self.assertAlmostEqual(result[0]['clean_ref_relative_error'],0.)
    def test_impulse(self):
        c=dict(periodic=dict(start=.31,period=.5,amplitude=.103),ustar=.412,rho_air=1.225)
        self.assertAlmostEqual(upper_checks.impulse(c,.81,.81),1.225*(.412**2*.81+.103**2*.25))
        self.assertAlmostEqual(upper_checks.impulse(c,.30,.2),1.225*.412**2*.2)
