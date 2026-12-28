import importlib.util
import json
from pathlib import Path
import unittest

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location('cohort', ROOT / 'run_cohort.py')
cohort = importlib.util.module_from_spec(spec)
spec.loader.exec_module(cohort)

class CohortChecks(unittest.TestCase):
    def setUp(self):
        self.records = cohort.read(ROOT / 'inputs/record_policy.tsv')
        self.links = cohort.read(ROOT / 'inputs/experiment_links.tsv')
        self.experiments = cohort.read(ROOT / 'inputs/experiment_conditions.tsv')

    def test_reference(self):
        cohort.verify_inputs()
        rows = cohort.classify(self.records, self.links, self.experiments)
        self.assertEqual(rows, cohort.read(ROOT / 'reference/public_ale_tiers.tsv'))

    def test_missing_strict_identifier_fails(self):
        case = next(row for row in self.records if row['analysis_condition_policy'] == 'direct_primary_evidence')
        experiment = json.loads(case['historical_gps2m_names_json'])[0]
        link = next(row for row in self.links if row['source_record_id'] == case['source_record_id'] and row['gps2m_experiment'] == experiment)
        link['strict_aledb_ids_json'] = '[]'
        with self.assertRaisesRegex(ValueError, 'Inconsistent primary inclusion evidence'):
            cohort.classify(self.records, self.links, self.experiments)

if __name__ == '__main__':
    unittest.main()
