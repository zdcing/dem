"""合成事件、输入生成和续算防错测试；不编译、不启动 DEM。"""
import argparse
import csv
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
import analyze_motion as motion
import prepare

MOTION=dict(enabled=True,every=10000,hop_dm=1.,speed_m_s=.01,vz_m_s=.01,
            memory_s=.002,min_flight_s=.0001,schema=1)

def event(particle,step,kind,start=10,origin=1,rise=0.,ptype=2):
    return dict(step=step,time=step*5e-7,event=kind,id=particle,type=ptype,
                takeoff_step=start,origin=origin,launch_vz=.15,
                flight_s=(step-start)*5e-7,rise_m=rise,dx_m=.001,dy_m=0.,
                impact_step=9 if origin==1 else -1,partner_id=3 if origin==1 else 0,drag_work_J=1e-9)

def write_events(path,rows):
    with path.open('w',newline='') as stream:
        writer=csv.DictWriter(stream,fieldnames=sorted(motion.EVENT_FIELDS));writer.writeheader();writer.writerows(rows)

def fixture(folder):
    config=dict(motion=MOTION,dm=2e-4,dt=5e-7,N_mobile=2,n_impactors=1)
    (folder/'config.json').write_text(json.dumps(config))
    (folder/'initial.data').write_text('Synthetic spheres\n\nAtoms # sphere\n\n1 2 .0002 2650 0 0 0\n2 2 .00024 2650 0 0 0\n')
    (folder/'motion_counts.csv').write_text(
        'step,time,N_rest,N_creep,N_short_flight,N_saltation,N_unknown_air,Q_rest,Q_creep,Q_short_flight,Q_saltation,Q_unknown_air\n'
        '1000,.0005,1,1,0,1,0,0,1e-5,0,2e-5,0\n')

class ClassificationTests(unittest.TestCase):
    def test_saltation_short_hop_and_diameter(self):
        first=event(1,10,'takeoff');last=event(1,1010,'landing',rise=.00022)
        self.assertEqual(motion.flight_record(first,last,.0002,MOTION,True)['mode'],'saltation')
        self.assertEqual(motion.flight_record(first,last,.00024,MOTION,True)['mode'],'short_hop')

    def test_censored_and_incomplete(self):
        first=event(1,10,'takeoff');last=event(1,1010,'flight_sample',rise=.00005)
        self.assertEqual(motion.flight_record(first,last,.0002,MOTION,False)['mode'],'undetermined')
        first['event']='initial_airborne'
        self.assertTrue(motion.flight_record(first,last,.0002,MOTION,True)['left_censored'])

    def test_low_velocity_and_micro_detachments(self):
        first=event(1,10,'takeoff');last=event(1,1010,'landing',rise=.0003)
        first['launch_vz']=.001
        self.assertEqual(motion.flight_record(first,last,.0002,MOTION,True)['mode'],'unresolved_detachment')
        last=event(1,20,'landing',rise=.0003)
        self.assertEqual(motion.flight_record(first,last,.0002,MOTION,True)['mode'],'micro_detachment')

    def test_origin_mapping(self):
        for number,name in motion.ORIGINS.items():
            first=event(1,10,'takeoff',origin=number)
            row=motion.flight_record(first,event(1,1010,'landing',origin=number,rise=.0003),.0002,MOTION,True)
            self.assertEqual(row['origin'],name)

    def test_cross_rank_migration_and_unfinished_flight(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder=Path(tmp);fixture(folder)
            write_events(folder/'motion_events.rank000000.csv',[
                event(3,0,'initial_airborne',start=0,origin=4,ptype=3),
                event(1,10,'takeoff'),event(2,20,'takeoff',start=20,origin=3),
                event(3,500,'landing',start=0,origin=4,ptype=3),
                event(2,600,'landing',start=20,origin=3,rise=.00005)])
            write_events(folder/'motion_events.rank000001.csv',[
                event(1,1010,'landing',rise=.0003),
                event(1,1200,'takeoff',start=1200,origin=2),
                event(1,1500,'flight_sample',start=1200,origin=2,rise=.00001)])
            result=motion.analyze(folder)
            self.assertEqual(result['completed_flights'],3)
            self.assertEqual(result['incomplete_flights'],1)
            self.assertEqual(result['left_censored_flights'],1)
            self.assertEqual(result['resolved_launch_origins'],{'splash_candidate':1,'aerodynamic_candidate':1})
            self.assertEqual(result['sampled_motion']['mean_counts']['creep'],1)
            self.assertEqual(result['modes']['undetermined'],1)

    def test_rollback_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            path=Path(tmp)/'events.csv';write_events(path,[event(1,100,'takeoff'),event(1,50,'landing')])
            with self.assertRaisesRegex(ValueError,'rollback'):list(motion.event_rows(path))

    def test_duplicate_completed_flight_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder=Path(tmp);fixture(folder)
            write_events(folder/'motion_events.rank000000.csv',[
                event(1,10,'takeoff'),event(1,1010,'landing',rise=.0003),event(1,1010,'landing',rise=.0003)])
            with self.assertRaisesRegex(ValueError,'Duplicate'):motion.analyze(folder)
            self.assertFalse((folder/'motion_flights.csv').exists())

    def test_missing_pre_restart_history_stays_censored(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder=Path(tmp);fixture(folder)
            write_events(folder/'motion_events.rank000000.csv',[event(1,1010,'landing',rise=.0003)])
            result=motion.analyze(folder)
            self.assertEqual(result['left_censored_flights'],1)
            self.assertEqual(result['resolved_launch_origins'],{})

    def test_counts_partition_guard(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder=Path(tmp);fixture(folder)
            with self.assertRaisesRegex(ValueError,'partition'):motion.sampled_counts(folder/'motion_counts.csv',4)

    def test_legacy_does_not_invent_origins(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder=Path(tmp);(folder/'config.json').write_text('{}')
            self.assertEqual(motion.analyze(folder)['status'],'disabled_or_legacy_case')

class InputGenerationTests(unittest.TestCase):
    def make_case(self,folder,disabled=False,grain_preset='poly200'):
        parser=argparse.ArgumentParser();prepare.add_motion_arguments(parser)
        prepare.add_grain_arguments(parser)
        args=parser.parse_args(['--grain-preset',grain_preset]+(['--no-motion'] if disabled else []))
        vars(args).update(out=folder,preset='smoke',seed=17,ustar=.3,particles=10,dt=5e-7,
                          seconds=.02,settle=.08,restitution=.55,wind_every=20,wind_alpha=.1,
                          dz_dm=1,fixed_bed=False)
        prepare.generate(args)
        # 人工零速度快照，仅验证生成器的文本链路，不代表床层物理沉降。
        lines=(folder/'initial.data').read_text().split('Atoms # sphere')[1].strip().splitlines()
        particles=[]
        for line in lines:
            p=line.split();particles.append(f'{p[0]} {p[1]} {p[2]} {p[4]} {p[5]} {p[6]} 0 0 0')
        (folder/'settled.dump').write_text('ITEM: TIMESTEP\n0\nITEM: NUMBER OF ATOMS\n'+str(len(particles))+
            '\nITEM: BOX BOUNDS pp pp ff\n0 1\n0 1\n0 1\nITEM: ATOMS id type diameter x y z vx vy vz\n'+'\n'.join(particles)+'\n')
        prepare.finish(folder)

    def test_generated_transport_continue_and_hashes(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder=Path(tmp)/'case';self.make_case(folder)
            for name in ('in.transport.lmp','in.continue.lmp'):
                text=(folder/name).read_text()
                self.assertIn('aeolian/motion wind',text)
                self.assertLess(text.index('fix wind '),text.index('fix motion '))
                self.assertLess(text.index('fix motion '),text.index('fix immobile '))
                line=next(line for line in text.splitlines() if line.startswith('fix motion '))
                self.assertEqual(len(line.split())-1,17)  # schema 2 adds four creep thresholds
                self.assertIn('f_motion[13]',text)
                self.assertIn('colname 13 state',text)
                self.assertIn('colname 25 air_steps',text)
                self.assertIn('f_motion[18]',text)
                self.assertIn('colname 30 creep_near_bed',text)
                self.assertIn('append yes',text)
            hashes=json.loads((folder/'SOURCE_HASHES.json').read_text())
            self.assertIn('build_package/src/fix_aeolian_motion.cpp',hashes)
            self.assertIn('run_cases/analyze_motion.py',hashes)
            self.assertIn('build_package/src/motion_creep.h',hashes)
            config=json.loads((folder/'config.json').read_text())
            self.assertEqual(config['motion']['schema'],2)
            self.assertEqual(config['motion']['creep_window_s'],.02)

    def test_disable_diagnostic(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder=Path(tmp)/'case';self.make_case(folder,True)
            self.assertNotIn('aeolian/motion',(folder/'in.transport.lmp').read_text())
            self.assertEqual(motion.analyze(folder)['status'],'disabled_or_legacy_case')

    def test_mono300_diameters_geometry_and_transport(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder=Path(tmp)/'case';self.make_case(folder,grain_preset='mono300')
            config=json.loads((folder/'config.json').read_text())
            self.assertEqual(set(motion.diameters(folder).values()),{300e-6})
            self.assertEqual(config['grain_preset'],'mono300')
            for field,expected in [('dm',300e-6),('diameter_min',300e-6),('diameter_max',300e-6),
                                   ('Lx',24*300e-6),('Ly',8*300e-6),('Lz',120*300e-6),
                                   ('dz',300e-6),('z0',300e-6/30)]:
                self.assertAlmostEqual(config[field],expected)
            contact=(folder/'common.contact.lmp').read_text().splitlines()
            self.assertEqual(float(contact[1].split()[-1]),300e-6)
            self.assertAlmostEqual(float(contact[2].split()[1]),180e-6)
            transport=(folder/'in.transport.lmp').read_text()
            injected=next(s for s in transport.splitlines() if s.startswith('set type 3 diameter'))
            self.assertEqual(float(injected.split()[-1]),300e-6)
            insertion=next(s for s in transport.splitlines() if s.startswith('create_atoms 3 random'))
            words=insertion.split();self.assertAlmostEqual(float(words[words.index('overlap')+1]),375e-6)
            for name in ('in.transport.lmp','in.continue.lmp'):
                for line in (folder/name).read_text().splitlines():
                    if line.startswith('neighbor '):self.assertAlmostEqual(float(line.split()[1]),180e-6)

    def test_default_retains_polydispersity(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder=Path(tmp)/'case';self.make_case(folder)
            sizes=list(motion.diameters(folder).values())
            self.assertGreater(len(set(sizes)),1)
            self.assertTrue(all(160e-6<=d<=240e-6 for d in sizes))
            self.assertEqual(json.loads((folder/'config.json').read_text())['dm'],200e-6)

    def test_invalid_motion_threshold(self):
        parser=argparse.ArgumentParser();prepare.add_motion_arguments(parser)
        args=parser.parse_args(['--motion-hop-dm','nan']);args.dt=5e-7
        with self.assertRaises(ValueError):prepare.motion_settings(args)

    def test_invalid_creep_thresholds(self):
        parser=argparse.ArgumentParser();prepare.add_motion_arguments(parser)
        for flag,value in [('--motion-creep-coherence','1.1'),('--motion-creep-net-dm','0'),
                           ('--motion-creep-depth-dm','nan'),('--motion-creep-window','1e-8')]:
            args=parser.parse_args([flag,value]);args.dt=5e-7
            with self.assertRaises(ValueError):prepare.motion_settings(args)

    def test_periodic_cli_records_motion_and_sources(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder=Path(tmp)/'case'
            subprocess.run([sys.executable,str(ROOT/'prepare.py'),'new',str(folder),
                '--preset','smoke','--grain-preset','mono200','--wind-driver','pressure',
                '--pressure-amplitude','.10','--wind-solver','unsteady','--air-top-m','.030',
                '--gust-period','1','--seconds','.02','--motion-hop-dm','2','--motion-dump-every','10000'],
                check=True,capture_output=True)
            config=json.loads((folder/'config.json').read_text())
            self.assertEqual(config['motion']['hop_dm'],2.)
            self.assertEqual(config['motion']['dump_every']*config['dt'],.005)
            sources=json.loads((folder/'SOURCE_HASHES.json').read_text())
            self.assertIn('run_cases/periodic_unsteady.slurm',sources)
            self.assertTrue(all((ROOT.parent/k).is_file() for k in sources))

class SchemaTwoTests(unittest.TestCase):
    def test_activity_counts_conserve_particles_and_flux(self):
        with tempfile.TemporaryDirectory() as tmp:
            path=Path(tmp)/'counts.csv'
            path.write_text('step,time,N_rest,N_creep,N_short_flight,N_saltation,N_unknown_air,N_bed_activity,Q_rest,Q_creep,Q_short_flight,Q_saltation,Q_unknown_air,Q_bed_activity\n'
                            '1000,.0005,1,0,0,0,0,2,0,0,0,0,0,-3e-5\n')
            result=motion.sampled_counts(path,3,schema=2)
            self.assertEqual(result['mean_counts']['bed_activity'],2)
            self.assertEqual(result['mean_signed_Q_kg_m_s']['bed_activity'],-3e-5)
            with self.assertRaisesRegex(ValueError,'schema'):motion.sampled_counts(path,3,schema=1)

    def test_old_counts_remain_legacy_and_cannot_be_mixed(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder=Path(tmp);fixture(folder)
            result=motion.sampled_counts(folder/'motion_counts.csv',3,schema=1)
            self.assertEqual(result['schema'],1)
            self.assertNotIn('bed_activity',result['mean_counts'])
            with self.assertRaisesRegex(ValueError,'schema'):motion.sampled_counts(folder/'motion_counts.csv',3,schema=2)

if __name__=='__main__':unittest.main()
