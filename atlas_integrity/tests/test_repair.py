import csv
import gzip
import importlib.util
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location('repair', ROOT / 'repair_sodium_labels.py')
repair = importlib.util.module_from_spec(spec)
spec.loader.exec_module(repair)

FIELDS = ['pdb_id', 'selected_chain_id', 'pdb_residue_number', 'insertion_code',
          'nearest_any_metal_element', 'mutation_to_any_metal_distance_a', 'other']
def sample(label='', distance='2.5'):
    return dict(zip(FIELDS, ['2FAD', 'A', '1', '', label, distance, 'unchanged']))

def write(path, rows):
    with gzip.open(path, 'wt', encoding='utf-8', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=FIELDS, delimiter='\t', lineterminator='\n')
        writer.writeheader(); writer.writerows(rows)

class RepairTests(unittest.TestCase):
    def test_sodium_evidence_and_unrelated_fields(self):
        with tempfile.TemporaryDirectory() as d:
            p = Path(d)
            original, shard, result = p/'original.gz', p/'shard.gz', p/'result.gz'
            write(original, [sample(), sample('ZN', '4.0')])
            write(shard, [sample('NA')])
            targets, count = repair.targets_from_rows(repair.read_rows(original))
            evidence, matches = repair.collect_evidence(targets, [shard])
            self.assertEqual(count, 2)
            self.assertEqual(dict(evidence), {'sodium_NA_only': 1})
            self.assertEqual(matches, 1)
            self.assertEqual(repair.write_corrected(original, result, targets), (2,1))
            self.assertEqual(repair.verify_corrected(original, result, targets), (2,1))
            rows = list(repair.read_rows(result))
            self.assertEqual(rows[0]['nearest_any_metal_element'], 'NA')
            self.assertEqual(rows[0]['other'], 'unchanged')
            self.assertEqual(rows[1]['nearest_any_metal_element'], 'ZN')

    def test_unmatched_and_conflicting_evidence(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d); a,b=p/'a.gz',p/'b.gz'
            write(a,[sample('NA')]); write(b,[sample('ZN')])
            targets,_=repair.targets_from_rows([sample()])
            evidence,_=repair.collect_evidence(targets,[a,b])
            self.assertEqual(dict(evidence), {'other_or_conflicting_labels':1})
            with self.assertRaises(ValueError):
                repair.repair_row(sample(distance='9.0'), targets)

if __name__ == '__main__':
    unittest.main()
