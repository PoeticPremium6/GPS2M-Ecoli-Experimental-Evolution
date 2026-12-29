import csv
import gzip
import importlib.util
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

PACKAGE = Path(__file__).resolve().parents[1]
XML_SOURCE = PACKAGE / 'sources' / 'parse_sifts_xml_shard.py'
DIST_SOURCE = PACKAGE / 'sources' / 'compute_residue_metal_distances_shard.py'

class ParserTests(unittest.TestCase):
    def test_parser_keeps_observed_and_unobserved(self):
        xml = '''<entry><entity entityId="1"><segment segId="s"><residue dbResNum="1" dbResName="ALA"><crossRefDb dbSource="PDB" dbChainId="A" dbResNum="12" dbResName="ALA"/><crossRefDb dbSource="UniProt" dbAccessionId="P12345" dbResNum="9" dbResName="A"/></residue><residue dbResNum="2" dbResName="GLY"><crossRefDb dbSource="PDB" dbChainId="A" dbResNum="13" dbResName="GLY"/><crossRefDb dbSource="UniProt" dbAccessionId="P12345" dbResNum="10" dbResName="G"/><residueDetail>Not_Observed</residueDetail></residue></segment></entity></entry>'''
        with tempfile.TemporaryDirectory() as temp:
            base = Path(temp)
            (base / 'input').mkdir()
            with gzip.open(base / 'input' / 'test.xml.gz', 'wt', encoding='utf-8') as f:
                f.write(xml)
            result = subprocess.run([sys.executable, str(XML_SOURCE), '--input-dir', str(base/'input'), '--output-dir', str(base/'out'), '--task-id', '0', '--task-count', '1'], capture_output=True, text=True)
            self.assertEqual(result.returncode, 0, result.stderr)
            with (base/'out'/'residue_uniprot_map.tsv').open(newline='',encoding='utf-8') as f:
                rows = list(csv.DictReader(f, delimiter='\t'))
            self.assertEqual([(r['pdb_residue_number'],r['uniprot_residue_number'],r['residue_observed']) for r in rows], [('12','9','1'),('13','10','0')])

@unittest.skipUnless(importlib.util.find_spec('gemmi'), 'gemmi not installed')
class DistanceTests(unittest.TestCase):
    def test_nearest_heavy_atom_and_ca_can_choose_different_sites(self):
        import numpy as np
        spec = importlib.util.spec_from_file_location('portable_distance', DIST_SOURCE)
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        common = dict(confidence_tier='high',chain_id='M',residue_number='1',insertion_code='',metalpdb_supported='1')
        sites = [dict(common,metal_site_id='a',element='ZN',x='1',y='0',z='0'), dict(common,metal_site_id='b',element='MG',x='10',y='0',z='0')]
        got = mod.nearest(np.array([[0.,0.,0.]]),np.array([10.,0.,0.]),sites)
        self.assertEqual(got['heavy_distance'], '1.000000')
        self.assertEqual(got['site_id'], 'a')
        self.assertEqual(got['ca_distance'], '0.000000')

if __name__ == '__main__':
    unittest.main()
