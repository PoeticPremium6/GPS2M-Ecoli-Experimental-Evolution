import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
import pandas as pd

ROOT=Path(__file__).resolve().parents[1]
class ManifestTests(unittest.TestCase):
 def test_filters_unmapped_and_builds_stable_ids(self):
  with tempfile.TemporaryDirectory() as d:
   root=Path(d);pre=root/'preflight'/'outputs';pre.mkdir(parents=True)
   pd.DataFrame([
    {'coverage_status':'mapped','pdb_id':'1abc','selected_chain_id':'A','pdb_residue_number':11,'uniprot_accession':'P12345','residue_position':10,'direct_metal_ligand':1.0,'preflight_priority_score':2.0},
    {'coverage_status':'mapped','pdb_id':'2def','selected_chain_id':'B','pdb_residue_number':21,'uniprot_accession':'P67890','residue_position':20,'direct_metal_ligand':0.0,'preflight_priority_score':1.0},
    {'coverage_status':'unmapped','pdb_id':'','selected_chain_id':'','pdb_residue_number':'','uniprot_accession':'P22222','residue_position':2,'direct_metal_ligand':0.0,'preflight_priority_score':1.0},
   ]).to_csv(pre/'stage8f0_experimental_assembly_candidates.tsv',sep='\t',index=False)
   pd.DataFrame([
    {'pdb_id':'1ABC','local_coordinate_available':True,'local_coordinate_path':'/fixtures/1abc.cif.gz'},
    {'pdb_id':'2DEF','local_coordinate_available':True,'local_coordinate_path':'/fixtures/2def.cif.gz'},
   ]).to_csv(pre/'stage8f0_pdb_inventory.tsv',sep='\t',index=False)
   out=root/'run'
   subprocess.run([sys.executable,'-B',str(ROOT/'run_manifest.py'),'--preflight-run',str(pre.parent),'--output-run',str(out),'--n-shards','2'],check=True,capture_output=True,text=True)
   sites=pd.read_csv(out/'inputs/stage8f1_mapped_mutation_sites.tsv',sep='\t')
   summary=json.loads((out/'inputs/stage8f1_manifest_summary.json').read_text())
   self.assertEqual(set(sites['stage8f1_site_id']),{'P12345|10|1ABC|A|11','P67890|20|2DEF|B|21'})
   self.assertEqual(summary['mapped_site_rows'],2)
   self.assertEqual(summary['corrected_direct_ligand_site_rows'],1)
   self.assertEqual(summary['n_shards'],2)

 def test_missing_reference_is_rejected(self):
  with tempfile.TemporaryDirectory() as d:
   root=Path(d);pre=root/'preflight'/'outputs';pre.mkdir(parents=True)
   for name in ('stage8f0_experimental_assembly_candidates.tsv','stage8f0_pdb_inventory.tsv'):(pre/name).write_text('header\n')
   ref=root/'bad_reference';ref.mkdir()
   done=subprocess.run([sys.executable,'-B',str(ROOT/'run_manifest.py'),'--preflight-run',str(pre.parent),'--output-run',str(root/'run'),'--reference-inputs',str(ref)],capture_output=True,text=True)
   self.assertNotEqual(done.returncode,0)
   self.assertFalse((root/'run').exists())

if __name__=='__main__':unittest.main()
