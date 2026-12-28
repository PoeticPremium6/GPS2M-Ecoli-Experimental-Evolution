import sys
import unittest
from pathlib import Path
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
import comparison as c

def row():
 values={name:np.nan for name in c.NUMERIC}
 values.update({name:'' for name in c.TEXT})
 values.update({'pdb_id':'8B0X','selected_chain_id':'F','pdb_residue_number':106,'insertion_code':'','assembly_residue_mapped':0})
 return values

class ComparisonTests(unittest.TestCase):
 def test_unmapped_zero_differences_are_reported(self):
  actual=pd.DataFrame([row()]);archived=actual.copy()
  for field in c.ZERO_FLAGS:archived[field]=0
  diffs=c.compare(actual,archived,'unmapped site',True)
  self.assertEqual({x['field'] for x in diffs},c.ZERO_FLAGS)
  self.assertTrue(all(x['rows']==1 for x in diffs))
  actual.loc[0,'assembly_residue_mapped']=1;archived.loc[0,'assembly_residue_mapped']=1
  with self.assertRaises(ValueError):c.compare(actual,archived,'mapped site',True)

 def test_sodium_label_is_reported_but_other_elements_fail(self):
  actual=pd.DataFrame([row()]);archived=actual.copy()
  actual.loc[0,'nearest_any_metal_element']='NA'
  diffs=c.compare(actual,archived,'residue',False)
  self.assertEqual(diffs[0]['difference'],'computed sodium NA; archived blank')
  actual.loc[0,'nearest_any_metal_element']='ZN'
  with self.assertRaises(ValueError):c.compare(actual,archived,'residue',False)

 def test_distinct_residue_names_are_both_compared(self):
  first=row();second=row();first['residue_name']='CYS';second['residue_name']='CSO'
  first['mutation_to_interface_distance_a']=2.0;second['mutation_to_interface_distance_a']=3.0
  archived=pd.DataFrame([first,second]);actual=archived.copy()
  original=c.KEYS.copy()
  try:
   c.KEYS=original+['residue_name']
   self.assertEqual(c.compare(actual,archived,'alternate residues',False),[])
   actual.loc[1,'mutation_to_interface_distance_a']=4.0
   with self.assertRaises(ValueError):c.compare(actual,archived,'alternate residues',False)
  finally:c.KEYS=original

if __name__=='__main__':unittest.main()
