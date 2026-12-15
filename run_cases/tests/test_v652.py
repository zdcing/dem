"""Reject failed runs before reading any partial data or creating reports."""
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from diagnostics.validity652 import require_valid


class StrictLid(unittest.TestCase):
    def test_marker(self):
        with tempfile.TemporaryDirectory() as tmp:
            case = Path(tmp)
            require_valid(case)
            for data in ('', '{"status":', '{"status":"INVALID"}'):
                (case/'INVALID_CASE.json').write_text(data)
                with self.assertRaisesRegex(ValueError, 'INVALID CASE'):
                    require_valid(case)

    def test_block_analysis_and_regeneration(self):
        with tempfile.TemporaryDirectory() as tmp:
            case = Path(tmp)
            (case/'INVALID_CASE.json').write_text('{')
            for script in ('analyze.py', 'analyze_motion.py', 'analyze_branches.py',
                           'check_periodic.py', 'prepare.py'):
                with self.subTest(script=script):
                    args = ['finish'] if script == 'prepare.py' else []
                    result = subprocess.run([sys.executable, '-B', str(ROOT/script), *args, '.'],
                                            cwd=case, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
                    self.assertNotEqual(result.returncode, 0)
                    self.assertIn(b'INVALID CASE', result.stdout)
            self.assertEqual([p.name for p in case.iterdir()], ['INVALID_CASE.json'])

