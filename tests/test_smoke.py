import json, subprocess, sys, unittest
from pathlib import Path
R=Path(__file__).resolve().parents[1]
class Smoke(unittest.TestCase):
    def test_exact_extensions(self):
        subprocess.run([sys.executable,str(R/'analysis_data/verify_extensions.py')],cwd=R,check=True)
    def test_negative_retention(self):
        subprocess.run([sys.executable,str(R/'extended_studies/verify_negative_retention.py')],cwd=R,check=True)
    def test_pair_counts(self):
        rows=json.loads((R/'analysis_data/multistability_pairs.json').read_text())
        self.assertEqual(len(rows),8)
        for row in rows:
            self.assertEqual(row['exact_cycles_checked'],2**row['pairs']-1)
            self.assertGreater(row['float_margin'],0)
