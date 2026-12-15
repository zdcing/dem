import argparse
import importlib.util
import json
from pathlib import Path
import tempfile
import unittest

ROOT=Path(__file__).resolve().parents[1]
spec=importlib.util.spec_from_file_location('periodic_prepare',ROOT/'prepare.py')
prepare=importlib.util.module_from_spec(spec);spec.loader.exec_module(prepare)


class PeriodicPrepareTests(unittest.TestCase):
    def args(self,out,**changes):
        parser=argparse.ArgumentParser()
        prepare.add_grain_arguments(parser);prepare.add_motion_arguments(parser);prepare.add_periodic_arguments(parser)
        a=parser.parse_args([])
        a.out=str(out);a.preset='smoke';a.seed=20261007;a.ustar=.378
        a.particles=None;a.seconds=.014;a.settle=.2;a.dt=5e-7;a.restitution=.55
        a.wind_every=20;a.wind_alpha=.1;a.dz_dm=1;a.fixed_bed=False
        for key,value in changes.items():setattr(a,key,value)
        return a

    def settled(self,out):
        # A stationary two-particle fixture isolates input generation from DEM.
        (out/'settled.dump').write_text('ITEM: TIMESTEP\n0\nITEM: NUMBER OF ATOMS\n2\n'
            'ITEM: BOX BOUNDS pp pp ff\n0 .0048\n0 .0016\n0 .024\n'
            'ITEM: ATOMS id type diameter x y z vx vy vz\n'
            '1 1 .0002 .001 .0005 .0001 0 0 0\n'
            '2 2 .0002 .001 .0005 .0003 0 0 0\n')
        prepare.finish(out)

    def test_new_coupling_and_restarts(self):
        with tempfile.TemporaryDirectory() as tmp:
            out=Path(tmp)/'case'
            prepare.generate(self.args(out,wind_alpha=None,wind_solver='coupled',wind_tol=1e-7,wind_max_evals=30,
                                      startup='fluid',bed_surface='interpolated',gust_amplitude=.03,gust_period=.5))
            self.settled(out)
            c=json.loads((out/'config.json').read_text())
            self.assertEqual(c['wind_solver'],'coupled')
            self.assertIsNone(c['wind_alpha'])
            self.assertEqual(c['motion']['dump_every'],10000)
            for name in ('in.transport.lmp','in.continue.lmp'):
                line=next(x for x in (out/name).read_text().splitlines() if x.startswith('fix wind '))
                self.assertIn(' nearbed exposed interpolated sine ',line)
                self.assertEqual(line.split()[-3],'coupled')
                self.assertEqual(float(line.split()[-2]),1e-7)
                self.assertEqual(int(line.split()[-1]),30)

    def test_periodic_air_default(self):
        with tempfile.TemporaryDirectory() as tmp:
            for amp,model in ((.03,'unsteady'),(0.,'coupled')):
                out=Path(tmp)/model
                prepare.generate(self.args(out,wind_alpha=None,gust_amplitude=amp,gust_period=.5))
                self.settled(out)
                c=json.loads((out/'config.json').read_text())
                self.assertEqual(c['wind_solver'],model)
                self.assertEqual(c['bed_surface'],'sliced')
                self.assertEqual(c['bed_model']['dz_dm'],.125)
                self.assertEqual(c['bed_model']['phi'],.1)
                if amp:
                    self.assertAlmostEqual(c['air_model']['air_dt'],1.e-5)
                    self.assertEqual(c['motion']['dump_every'],10000)
                for name in ('in.transport.lmp','in.continue.lmp'):
                    line=next(x for x in (out/name).read_text().splitlines() if x.startswith('fix wind '))
                    self.assertEqual(line.split()[-3],model)
                    self.assertIn(' nearbed sheltered sliced 0.125 ',line)

    def test_bed_reject_bad_settings(self):
        for opts in (dict(bed_phi=0),dict(bed_phi=float('nan')),dict(bed_dz_dm=0.01),
                     dict(bed_surface='interpolated',bed_phi=.1),dict(fixed_bed=True,bed_surface='sliced')):
            with tempfile.TemporaryDirectory() as tmp:
                with self.assertRaises(ValueError):
                    prepare.generate(self.args(Path(tmp)/'test',wind_alpha=None,**opts))

    def test_invalid_coupling_settings(self):
        with tempfile.TemporaryDirectory() as tmp:
            for opts in (dict(wind_solver='coupled'),dict(wind_solver='unsteady'),dict(wind_tol=1e-6),
                         dict(wind_alpha=None,wind_tol=float('nan')),dict(wind_alpha=None,wind_max_evals=1)):
                with self.assertRaises(ValueError):prepare.generate(self.args(Path(tmp)/'run',**opts))

    def test_nearbed_startup_and_restart(self):
        for startup,drag,surface in [('impact',None,'grid'),('fluid',None,'grid'),
                                     ('fluid','center','grid'),('impact','exposed','interpolated')]:
            with self.subTest(startup=startup,drag=drag,surface=surface),tempfile.TemporaryDirectory() as tmp:
                out=Path(tmp)/'case'
                prepare.generate(self.args(out,startup=startup,bed_drag=drag,bed_surface=surface,
                                           gust_amplitude=.02,gust_period=1.))
                self.settled(out)
                c=json.loads((out/'config.json').read_text())
                self.assertEqual(c['n_impactors'],0 if startup=='fluid' else 4)
                self.assertEqual(c['motion']['dump_every'],10000)
                expected=drag or ('exposed' if startup=='fluid' else 'center')
                self.assertEqual(c['bed_drag'],expected)
                for name in ('in.transport.lmp','in.continue.lmp'):
                    text=(out/name).read_text()
                    for cmd in ('create_atoms','region impact','velocity impactors','set type 3'):
                        self.assertEqual(cmd in text,startup=='impact' and name=='in.transport.lmp')
                    if expected=='center' and surface=='grid':self.assertNotIn(' nearbed ',text)
                    else:self.assertIn(f' nearbed {expected} {surface} sine ',text)

    def test_sine_preserves_distribution_and_both_inputs(self):
        with tempfile.TemporaryDirectory() as tmp:
            out=Path(tmp)/'case'
            prepare.generate(self.args(out,gust_amplitude=.02,gust_period=2.,gust_start=10.))
            before=json.loads((out/'config.json').read_text())
            self.settled(out)
            c=json.loads((out/'config.json').read_text())
            self.assertEqual(c['grain_distribution']['kind'],'truncated_lognormal')
            self.assertEqual(c['grain_sample_statistics'],before['grain_sample_statistics'])
            self.assertEqual(c['periodic'],dict(amplitude=.02,period=2.,start=10.))
            for name in ('in.transport.lmp','in.continue.lmp'):
                text=(out/name).read_text()
                line=next(line for line in text.splitlines() if line.startswith('fix wind '))
                suffix=line.split()[-4:]
                self.assertEqual(suffix[0],'sine')
                self.assertEqual(list(map(float,suffix[1:])),[.02,2.,10.])
                self.assertIn('aeolian/motion',text)
            continued=(out/'in.continue.lmp').read_text()
            self.assertNotIn('reset_timestep',continued)
            self.assertNotIn('create_atoms',continued)

    def test_default_and_legacy_config_keep_constant_wind(self):
        with tempfile.TemporaryDirectory() as tmp:
            out=Path(tmp)/'case';prepare.generate(self.args(out));self.settled(out)
            for legacy in (False,True):
                if legacy:
                    c=json.loads((out/'config.json').read_text());c.pop('periodic')
                    (out/'config.json').write_text(json.dumps(c));prepare.finish(out)
                self.assertNotIn(' sine ',(out/'in.transport.lmp').read_text())

    def test_invalid_driver_rejected_before_directory_creation(self):
        for changes in (dict(gust_amplitude=-1),dict(gust_amplitude=.378),
                        dict(gust_period=0),dict(gust_start=-1),dict(gust_amplitude=float('nan')),
                        dict(gust_period=float('inf')),dict(ustar=float('nan'))):
            with self.subTest(changes=changes),tempfile.TemporaryDirectory() as tmp:
                out=Path(tmp)/'case'
                with self.assertRaises(ValueError):prepare.generate(self.args(out,**changes))
                self.assertFalse(out.exists())

    def test_finish_rejects_invalid_config(self):
        with tempfile.TemporaryDirectory() as tmp:
            out=Path(tmp)/'case';prepare.generate(self.args(out))
            c=json.loads((out/'config.json').read_text());c['periodic']['amplitude']=1
            (out/'config.json').write_text(json.dumps(c))
            with self.assertRaises(ValueError):prepare.finish(out)

    def test_mono_preset_is_preserved(self):
        with tempfile.TemporaryDirectory() as tmp:
            out=Path(tmp)/'case';prepare.generate(self.args(out,grain_preset='mono300',gust_amplitude=.02))
            c=json.loads((out/'config.json').read_text())
            self.assertEqual(c['dm'],.0003)
            self.assertEqual(c['grain_distribution']['kind'],'monodisperse')
            self.assertAlmostEqual(c['grain_sample_statistics']['mobile_bed']['std_m'],0)


if __name__=='__main__':unittest.main()
