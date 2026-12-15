import json,sys,tempfile,unittest
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from diagnostics import mesh65
import test_periodic_prepare as fixture

def bed_fixture(p):
    # A compact two-grain dump and its matching 1 ms sampling history.
    c=json.loads((p/'config.json').read_text())
    s=c['settling_control']
    c.update(N_mobile=1,N_fixed=1)
    (p/'config.json').write_text(json.dumps(c))
    (p/'settled.restart').write_bytes(b'unit fixture')
    (p/'settled.dump').write_text(f"""ITEM: TIMESTEP
{s['steps']}
ITEM: NUMBER OF ATOMS
2
ITEM: BOX BOUNDS pp pp ff
0 .0048
0 .0016
0 {s['box_top_m']}
ITEM: ATOMS id type diameter x y z vx vy vz
1 1 .0002 .001 .0005 .0001 0 0 0
2 2 .0002 .001 .0005 .0003 0 0 0
""")
    (p/'settling_history.dat').write_text(''.join(f'{i} 0 .0003 0 .0004\n' for i in range(0,s['steps']+1,s['stride'])))
    return c

class Mesh65(unittest.TestCase):
    def test_bed_checks(self):
        f=fixture.PeriodicPrepareTests()
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp)/'test'
            fixture.prepare.generate(f.args(p,wind_alpha=None,gust_amplitude=.103,air_cells=518))
            c=bed_fixture(p)
            s=c['settling_control']
            log=p/'settling_history.dat'
            text=log.read_text()
            # Final frame remains completely at rest while one late sample moves.
            for check,row in [('rms','0.0001 .0003 0.0001 .0004'),
                              ('mean_height','0 .00031 0 .0004'),
                              ('highest_surface','0 .0003 0 .00045')]:
                rows=text.splitlines()
                rows[-2]=rows[-2].split()[0]+' '+row
                log.write_text('\n'.join(rows)+'\n')
                with self.assertRaises(RuntimeError):fixture.prepare.finish(p)
                self.assertFalse(json.loads((p/'settling.json').read_text())['checks'][check])
                self.assertFalse((p/'in.transport.lmp').exists())
            log.write_text(text.splitlines()[0]+'\n')
            with self.assertRaises(ValueError):fixture.prepare.finish(p)
            log.write_text(text)
            fixture.prepare.finish(p)
            self.assertEqual(json.loads((p/'settling.json').read_text())['tail_samples'],21)
            (p/'settled.restart').write_bytes(b'changed')
            other=p.parent/'other'
            fixture.prepare.generate(f.args(other,wind_alpha=None,gust_amplitude=.103,air_cells=1036))
            c=json.loads((other/'config.json').read_text())
            c.update(N_mobile=1,N_fixed=1)
            (other/'config.json').write_text(json.dumps(c))
            with self.assertRaisesRegex(ValueError,'changed after settling'):
                fixture.prepare.reuse_settled(other,p)

    def test_faces(self):
        base=mesh65.faces(518)
        fine=mesh65.faces(1036)
        self.assertEqual(base,fine[::2])
        for i in range(518):
            self.assertAlmostEqual(fine[2*i+1],(base[i]+base[i+1])/2,places=15)
        self.assertEqual((base[140],base[501],base[-1]),(.014,.266,.30))

    def test_generate(self):
        f=fixture.PeriodicPrepareTests()
        for n in (None,518,1036):
            with tempfile.TemporaryDirectory() as tmp:
                p=Path(tmp)/'test'
                fixture.prepare.generate(f.args(p,wind_alpha=None,gust_amplitude=.103,air_top_m=.30,air_cells=n))
                bed_fixture(p)
                fixture.prepare.finish(p)
                c=json.loads((p/'config.json').read_text())
                self.assertEqual(c['upper']['air_cells'],n or 518)
                self.assertIsNone(c['upper']['dz_m'])
                self.assertEqual(c['air_model']['reaction'],'visible_area_overlap')
                self.assertEqual(c['motion']['dump_every']*c['dt'],.005)
                for name in ('in.transport.lmp','in.continue.lmp'):
                    cmd=(p/name).read_text()
                    self.assertIn(' upper652 ',cmd)
                    self.assertEqual(c['upper']['lid_action'],'abort_first_contact')
                    self.assertEqual('change_box all z final' in cmd,name=='in.transport.lmp')
                    self.assertEqual(c['Lz'],.30)
                    self.assertIn(f' {n or 518} unsteady ',cmd)
    def test_invalid(self):
        f=fixture.PeriodicPrepareTests()
        for options in (dict(air_cells=520),dict(air_top_m=.2),dict(dz_dm=.125),
                        dict(dem_top_m=.2),dict(dem_top_m=.4),dict(wind_solver='coupled')):
            with tempfile.TemporaryDirectory() as tmp,self.assertRaises(ValueError):
                fixture.prepare.generate(f.args(Path(tmp)/'test',**dict(dict(wind_alpha=None,gust_amplitude=.103,air_cells=518),**options)))

