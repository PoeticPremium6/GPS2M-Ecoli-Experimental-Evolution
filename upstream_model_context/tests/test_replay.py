import csv
import importlib.util
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location('replay', ROOT / 'run_replay.py')
replay = importlib.util.module_from_spec(spec)
spec.loader.exec_module(replay)

class ReplayChecks(unittest.TestCase):
    def test_reference_checks_itself(self):
        replay.verify_inputs()
        replay.verify_results(ROOT / 'reference')

    def test_detects_changed_growth(self):
        name = 'guad_guanine_context.tsv'
        source = ROOT / 'reference' / name
        with source.open(encoding='utf-8', newline='') as f:
            reader = csv.DictReader(f, delimiter='\t')
            fields, rows = reader.fieldnames, list(reader)
        rows[0]['baseline_growth'] = '99'
        with tempfile.TemporaryDirectory() as d:
            altered = Path(d) / name
            with altered.open('w', encoding='utf-8', newline='') as f:
                writer = csv.DictWriter(f, fieldnames=fields, delimiter='\t')
                writer.writeheader()
                writer.writerows(rows)
            self.assertTrue(replay.compare_table(source, altered, replay.SPECS[name]))

if __name__ == '__main__':
    unittest.main()
