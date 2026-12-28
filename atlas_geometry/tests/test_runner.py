import json
import sys
import tempfile
import unittest
from pathlib import Path
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
import comparison as c
import run_geometry as runner

class RunnerTests(unittest.TestCase):
 def test_coordinate_reference_guards(self):
  with tempfile.TemporaryDirectory() as d:
   p=Path(d)/'summary.json'
   p.write_text(json.dumps({'results':[{'pdb_id':'6OHB','match':True,'coordinate_sha256':'a'*64}]}))
   self.assertEqual(runner.read_coordinate_reference(p,{'6OHB'}),{'6OHB':'a'*64})
   with self.assertRaises(ValueError):runner.read_coordinate_reference(p,{'6OHB','2FAD'})

 def test_worker_enforces_coordinate_hash(self):
  values={name:np.nan for name in c.NUMERIC};values.update({name:'' for name in c.TEXT})
  values.update({'pdb_id':'6OHB','selected_chain_id':'A','pdb_residue_number':82,'insertion_code':'','assembly_residue_mapped':1})
  oldm=pd.DataFrame([values]);oldr=oldm.drop(columns=['assembly_residue_mapped']).copy()
  q={'status':'pass','assembly_copy_count':1,'assembly_protein_atom_count':2,'assembly_all_metal_atom_count':1,'assembly_transition_cofactor_metal_atom_count':1,'selected_chain_count':1,'site_rows_requested':1,'site_rows_mapped':1,'residue_universe_rows':1}
  class FakeBase:
   @staticmethod
   def analyze_pdb(row,sites):return oldm.copy(),oldr.copy(),dict(q)
  record={'pdb_id':'6OHB','status':'pass','repair_version':None,**q}
  with tempfile.TemporaryDirectory() as d:
   coord=Path(d)/'6ohb.cif.gz';coord.write_bytes(b'coordinate fixture')
   runner.G.clear();runner.G.update(mutations={'6OHB':oldm},residues={'6OHB':oldr},coordinates=Path(d),reference={'6OHB':c.sha(coord)},base=FakeBase(),repair=None)
   self.assertTrue(runner.run_one(record)['match'])
   runner.G['reference']['6OHB']='0'*64
   self.assertFalse(runner.run_one(record)['match'])
   runner.G.clear()

if __name__=='__main__':unittest.main()
