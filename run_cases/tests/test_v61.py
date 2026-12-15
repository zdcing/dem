"""V6.1 input and end-to-end window tests."""
import csv,json,math,sys,tempfile,unittest
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import analyze_branches as b
from diagnostics.shelter_checks import validate
from prepare import shelter_input
from check_shelter import projection

class V61(unittest.TestCase):
    def setUp(self):
        self.cfg=dict(seed=1,dt=.002,Lx=.04,Ly=.0016,dm=.0002,rho_p=2650.,ustar=.412,
            saltation_zcut=.0036,Lz=.2,hbase=.00016,diameter_max=.0002,
            periodic=dict(amplitude=.103,start=0.,period=1.),wind_solver='coupled',
            bed_surface='sliced',bed_drag='sheltered',bed_model=dict(phi=.1,version=6.1),
            shelter=dict(h_air=.0035,air_offset_dm=0,reach_dm=1.5,strips=12,version=1))
        self.row=dict(h_air=.0035,h_reference=.0035,h0=.00349,phi_bulk=.6,h0_half_bulk=.0034,h0_gradient=.00341,
            h0_phi05=.00354,h0_phi10=.00349,h0_phi15=.00345,bulk_reliable=1,N_effective=89,N_sheltered=20,
            N_exposed=100,N_partial=95,A_clear_m2=1e-6,A_effective_m2=.8e-6,blocked_fraction=.2,
            bed_max_jump_d=.1,bed_phi_peak=.7,bed_phi_lower=.11,bed_phi_upper=.08)

    def test_bad_parameters(self):
        with self.assertRaises(ValueError):shelter_input(self.cfg,.00012)
        self.cfg['air_boundary']='dynamic_offset'
        self.cfg['shelter'].update(version=2,air_reference='dynamic_offset')
        self.assertIn('cutoff',shelter_input(self.cfg,.00012)[1])
        for name,bad in [('air_offset_dm',-.6),('strips',2),('reach_dm',float('nan'))]:
            with self.assertRaises(ValueError):
                shelter_input(dict(self.cfg,shelter={**self.cfg['shelter'],name:bad}),.00012)
        self.cfg['shelter']['reach_dm']=0
        self.assertEqual(shelter_input(self.cfg,.00012)[1],'')

    def test_area_count_height_guards(self):
        validate(self.cfg,self.row)
        for name,x in [('A_effective_m2',1.2e-6),('blocked_fraction',.4),('N_sheltered',3),
                       ('h_air',.0034),('h0_phi05',.0031),('N_effective',101)]:
            with self.assertRaises(ValueError):validate(self.cfg,{**self.row,name:x})

    def test_periodic_ghost(self):
        a,b,h,edge=projection(.5,.5,1.,1.,[(8.5,.5,1.,1.)],(10,10),0.,3.,12)
        self.assertTrue(edge);self.assertEqual((a,b,h),(1.,0.,0.))

    def test_branch_output(self):
        with tempfile.TemporaryDirectory() as t:
            p=Path(t)
            (p/'config.json').write_text(json.dumps(self.cfg))
            with (p/'transport.csv').open('w',newline='') as f:
                w=csv.writer(f)
                w.writerow('step time window_s Q_salt_fixed M_salt_fixed Q_all ustar_applied'.split()+list(self.row))
                for i in range(1,3001):
                    x=2*math.pi*(i*.002-.001);q=1+.8*math.sin(x)
                    w.writerow([i,i*.002,.002,q,1,q,.412]+list(self.row.values()))
            result=b.analyze(p,p/'out',anchor='trough',definition='range')
            self.assertEqual(result['paired_levels'],32)
            with (p/'out/branch_pairs.csv').open() as f:
                row=next(csv.DictReader(f))
            self.assertAlmostEqual(float(row['rise_blocked_fraction']),.2)
            self.assertAlmostEqual(float(row['fall_A_effective_m2']),.8e-6)
            with (p/'out/branch_overview.csv').open(encoding='utf-8-sig') as f:
                self.assertIn('增长侧平均遮挡率',next(csv.reader(f)))
