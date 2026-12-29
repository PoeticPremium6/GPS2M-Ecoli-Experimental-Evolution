import csv
import importlib.util
import tempfile
import unittest
from pathlib import Path

SOURCE = Path(__file__).resolve().parents[1] / 'sources' / 'prepare_primary_distance_shards.py'
spec = importlib.util.spec_from_file_location('portable_selection', SOURCE)
mod = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mod)

def write_table(path, fields, rows):
    with path.open('w', encoding='utf-8', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter='\t', lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)

class SelectionTests(unittest.TestCase):
    def test_selects_unique_valid_substitutions(self):
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp) / 'mutations.tsv'
            fields = ['gps2m_mapping_status','mutation_class','uniprot_accession','residue_position']
            write_table(path, fields, [
                dict(zip(fields, ['unique','amino_acid_substitution','p12345','42'])),
                dict(zip(fields, ['ambiguous','amino_acid_substitution','P99999','10'])),
                dict(zip(fields, ['unique','deletion','P88888','10'])),
                dict(zip(fields, ['unique','amino_acid_substitution','P77777','x'])),
            ])
            self.assertEqual(mod.read_mutated_accessions(path), {'P12345'})

    def test_rank_then_score_then_pdb_tiebreak(self):
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp) / 'candidates.tsv'
            fields = ['uniprot_accession','pdb_id','representative_rank','selection_score']
            write_table(path, fields, [
                dict(zip(fields, ['P12345','9ZZZ','2','100'])),
                dict(zip(fields, ['P12345','4BBB','1','5'])),
                dict(zip(fields, ['P12345','3CCC','1','9'])),
                dict(zip(fields, ['P12345','2AAA','1','9'])),
                dict(zip(fields, ['P00000','1ABC','1','99'])),
            ])
            selected = mod.select_representatives(path, {'P12345'})
            self.assertEqual(set(selected), {'P12345'})
            self.assertEqual(selected['P12345']['pdb_id'], '2AAA')

if __name__ == '__main__':
    unittest.main()
