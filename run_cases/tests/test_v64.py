"""Driver separation, phase conventions and independently constructed momentum ledgers."""
import json,math,sys,tempfile,unittest
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import prepare,calibrate_upper,analyze_branches,test_periodic_prepare
from diagnostics import upper_checks

class Pressure(unittest.TestCase):
    def test_generate(self):
        f=test_periodic_prepare.PeriodicPrepareTests()
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp)/'case'
            prepare.generate(f.args(p,wind_alpha=None,wind_driver='pressure',pressure_amplitude=.1,
                                    gust_period=.01,gust_start=.002003,air_top_m=.03))
            f.settled(p)
            c=json.loads((p/'config.json').read_text())
            self.assertEqual(c['periodic']['amplitude'],0.)
            self.assertEqual(c['upper']['version'],64)
            self.assertEqual(c['motion']['dump_every']*c['dt'],.005)
            self.assertIn('write_restart settled.restart noinit',(p/'in.settle.lmp').read_text().splitlines())
            for name in ['in.transport.lmp','in.continue.lmp']:
                script=(p/name).read_text()
                self.assertIn('write_restart final.restart noinit',script.splitlines())
                self.assertIn(' pressure ',script)
                self.assertIn(' upper64 ',script)
                self.assertNotIn(' sine ',script)
    def test_guard(self):
        f=test_periodic_prepare.PeriodicPrepareTests()
        with tempfile.TemporaryDirectory() as tmp:
            for i,kw in enumerate([dict(pressure_amplitude=0),dict(pressure_amplitude=math.nan),
                    dict(wind_driver='stress'),dict(pressure_amplitude=None),dict(gust_amplitude=.01),
                    dict(gust_period=.001),dict(wind_solver='coupled')]):
                args=dict(wind_alpha=None,wind_driver='pressure',pressure_amplitude=.1)
                args.update(kw)
                with self.assertRaises(ValueError):prepare.generate(f.args(Path(tmp)/str(i),**args))
    def test_tune(self):
        def pilot(u,B):
            self.assertEqual(u,.418)
            return dict(U_ref_A1_mps=.9*B)
        self.assertAlmostEqual(calibrate_upper.tune(pilot,.418,.1,.045,True)['U_ref_A1_mps'],.045,places=5)
        with self.assertRaises(ValueError):calibrate_upper.tune(pilot,.418,.1,.2,True)
    def test_ledger(self):
        c=dict(periodic=dict(period=1.,start=.125,pressure_amplitude=.1,amplitude=0.),
               upper=dict(air_top_m=.30,initial_floor_m=.01),wind_driver='pressure',
               rho_air=1.2,dt=.125,dm=.0002,wind_tol=1.e-6)
        r=dict.fromkeys(upper_checks.BUDGET64,0.)
        r.update(step=3,window_s=.25,pressure_driver=1,air_pressure_U=.1,air_dU_pressure=.1,
            h_air=.01,h_air_start=.01,air_travel_d=0.,air_J_pressure=.0348,air_abs_J_pressure=.0348,
            clean_J_pressure=.0348,clean_J_wall=.03,clean_momentum_start=1.,clean_momentum_end=1.0548,
            air_momentum_start=1.,air_momentum_end=1.0448,air_J_wall=.03,air_J_grains=.01,
            air_J_top=.05,air_J_remap=0.,P_end=.005,bed_stress_mean=.02,air_budget_residual=0.)
        upper_checks.validate64(c,r)
        for k in upper_checks.BUDGET64+('P_end','air_J_grains','air_J_remap','air_J_wall','bed_stress_mean'):
            bad=r.copy()
            bad[k]+=1e-3 if k!='air_abs_J_pressure' else -.001
            with self.subTest(field=k),self.assertRaises(ValueError):upper_checks.validate64(c,bad)
    def test_cycle(self):
        c=dict(wind_tol=1e-6)
        rows=[dict(time=t,window_s=.5,air_J_top=.1,air_J_pressure=q,air_J_pressure_geometry=0.,
                   air_abs_J_pressure=abs(q),air_J_wall=.1,air_J_remap=0.,air_J_grains=0.,
                   clean_J_pressure=q,clean_J_wall=.1,bed_stress_mean=0.,air_momentum_start=p,
                   air_momentum_end=p+q,grain_P_start=0.,P_end=0.,clean_momentum_start=p,clean_momentum_end=p+q)
              for t,p,q in [(.5,1.,.3),(1.,1.3,-.3)]]
        f=upper_checks.cycle_budget64
        r=f(c,rows,0.,1.)
        self.assertEqual(r['air_abs_J_pressure'],.6)
        self.assertAlmostEqual(r['joint_residual'],0.)
        self.assertEqual(f(c,rows,.01,1.01),dict(momentum_cycle='unaligned'))
        rows[-1]['P_end']=.001
        with self.assertRaises(ValueError):f(c,rows,0.,1.)
    def test_quadrature(self):
        rows=[]
        for i in range(1,101):
            theta=i*math.pi/50
            r=dict.fromkeys(analyze_branches.AIR_PROBES+upper_checks.PROBES,1.)
            r.update(time=i/100,air_pressure_U=.1*math.sin(theta),air_pressure_a=.2*math.pi*math.cos(theta),
                     air_dpdx=-.24*math.pi*math.cos(theta),pressure_driver=1,air_J_pressure=0.)
            rows.append(r)
        v=analyze_branches.air_harmonics(rows,0,2*math.pi)
        self.assertAlmostEqual(v['air_pressure_U_lag_deg'],0.)
        self.assertAlmostEqual(v['air_pressure_a_lag_deg'],-90.)
