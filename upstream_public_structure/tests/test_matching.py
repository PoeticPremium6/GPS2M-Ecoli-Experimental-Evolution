import sys
import unittest
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import matching
import run_structure

class MatchingChecks(unittest.TestCase):
    def test_input_fingerprints(self):
        run_structure.verify_inputs()

    def test_controls_are_unmutated_and_stable_to_row_order(self):
        cases = pd.read_csv(ROOT / 'inputs/public_cases.tsv.gz', sep='\t', keep_default_na=False)
        residue = pd.read_csv(ROOT / 'inputs/public_residue_universe.tsv.gz', sep='\t', keep_default_na=False)
        case = cases.iloc[[0]]
        chain = residue[residue['chain_id'] == case.iloc[0]['chain_id']].copy()
        selected, qc = matching.build_matched_controls(case, chain)
        shuffled, _ = matching.build_matched_controls(case, chain.sample(frac=1, random_state=7))
        keys = ['pdb_id', 'selected_chain_id', 'pdb_residue_number', 'insertion_code']
        expected = set(chain.loc[chain['is_adaptive_mutation'].eq(0), keys].itertuples(index=False, name=None))
        got = set(selected[keys].itertuples(index=False, name=None))
        again = set(shuffled[keys].itertuples(index=False, name=None))
        self.assertGreaterEqual(len(got), 5)
        self.assertEqual(len(selected), int(qc.iloc[0]['selected_control_count']))
        self.assertTrue(got <= expected)
        self.assertEqual(got, again)

if __name__ == '__main__':
    unittest.main()
