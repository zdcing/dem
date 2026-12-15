"""Verify V6.2 boundary definitions, setup/restart generation and rejection paths."""
import csv, json, math, sys, tempfile, unittest
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import prepare
from diagnostics import shelter_checks as qc
import analyze_branches
import test_periodic_prepare
import test_v61

class TestBoundaries(unittest.TestCase):
    def test_choices_and_restart(self):
        fixture=test_periodic_prepare.PeriodicPrepareTests()
        with tempfile.TemporaryDirectory() as tmp:
            for i,mode in enumerate((None,'dynamic_offset')):
                out=Path(tmp)/str(i)
                prepare.generate(fixture.args(out,wind_alpha=None,gust_amplitude=.03,air_boundary=mode))
                fixture.settled(out)
                cfg=json.loads((out/'config.json').read_text())
                mode=mode or 'dynamic_offset'
                self.assertEqual(cfg['air_boundary'],mode)
                for f in ('in.transport.lmp','in.continue.lmp'):
                    self.assertIn(' boundary '+mode+' 0 10000 sine ',(out/f).read_text())

    def test_rejected(self):
        fixture=test_periodic_prepare.PeriodicPrepareTests()
        with tempfile.TemporaryDirectory() as tmp:
            for kw in ({'air_boundary':'fixed_p99'},{'air_boundary':'dynamic_half'},{'air_boundary':'bad'},{'air_boundary':'dynamic_half','air_offset_dm':.1},
                       {'air_boundary':'dynamic_offset','bed_drag':'center'}):
                with self.assertRaises(ValueError):
                    prepare.generate(fixture.args(Path(tmp)/'case',wind_alpha=None,gust_amplitude=.03,**kw))

    def setUp(self):
        v=test_v61.V61();v.setUp()
        self.cfg=dict(v.cfg,air_boundary='dynamic_offset',wind_solver='unsteady')
        self.row=dict(v.row,h_half_initial=.00338,h_air=.00352,h_air_force=.00351,h_air_start=.0035,
                      air_max_jump_d=.05,air_travel_d=.1,air_weak_updates=0,wind_updates=2,air_J_remap=-1e-6,
                      air_abs_J_remap=1e-6,air_J_swept=-1e-6,air_abs_J_folded=0.,air_max_remap_error=0.,
                      air_max_exchange_error=0.,air_J_grains=.001)

    def test_feedback(self):
        qc.validate(self.cfg,self.row)
        qc.validate(dict(self.cfg,air_boundary='dynamic_half'),dict(self.row,h_air_start=.00338,
                    h_air=.0034,h_air_force=.00339))
        fixed=dict(self.row,h_air=.0035,h_air_force=.0035,air_travel_d=0,air_max_jump_d=0,
                   air_abs_J_remap=0,air_J_swept=0,air_J_remap=0)
        qc.validate(dict(self.cfg,air_boundary='fixed_p99'),fixed)
        qc.validate(self.cfg,dict(self.row,h_air_start=.00352),self.row)

    def test_no_reset_or_lost_exchange(self):
        for name,value in (('h_air_start',.00351),('h_half_initial',.0035),('h_air_force',.0034),
                           ('air_J_swept',0.),('air_abs_J_remap',0),('air_max_exchange_error',.001),
                           ('air_weak_updates',3),('air_max_remap_error',2.e-11)):
            with self.assertRaises(ValueError):qc.validate(self.cfg,{**self.row,name:value})
        with self.assertRaises(ValueError):qc.validate(self.cfg,self.row,self.row)

    def test_pairs(self):
        cfg=dict(self.cfg,wind_solver='coupled')
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);(root/'config.json').write_text(json.dumps(cfg))
            with (root/'transport.csv').open('w',newline='') as f:
                base=.0035
                for j in range(1,3001):
                    t=j*.002;v=.01*math.sin(2*math.pi*t)*cfg['dm']
                    h=.0035+v;q=1+.8*math.sin(2*math.pi*(t-.001))
                    step=abs(h-base)/cfg['dm']
                    row=dict(self.row,h_air=h,h_air_force=h,h_half_initial=.0034,h0_half_bulk=.0034+v,
                             h_air_start=base,air_travel_d=step,air_max_jump_d=step,step=j,time=t,window_s=.002,
                             Q_salt_fixed=q,M_salt_fixed=1,Q_all=q,ustar_applied=.412,
                             clipped_updates=0,min_air_stress_ratio=.8)
                    if j==1:
                        writer=csv.DictWriter(f,fieldnames=list(row))
                        writer.writeheader()
                    writer.writerow(row);base=h
            result=analyze_branches.analyze(root,root/'out',anchor='trough',definition='range')
            self.assertEqual(result['paired_levels'],32)
            with (root/'out/branch_pairs.csv').open() as f:
                r=next(csv.DictReader(f))
                self.assertGreater(float(r['rise_air_displacement_d']),0)
                self.assertLess(float(r['fall_air_displacement_d']),0)
