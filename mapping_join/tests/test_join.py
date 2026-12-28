import csv
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

ROOT=Path(__file__).resolve().parents[1]

def tsv(path,fields,rows):
 with path.open('w',encoding='utf-8',newline='') as f:
  writer=csv.DictWriter(f,fieldnames=fields,delimiter='\t',lineterminator='\n');writer.writeheader();writer.writerows(rows)

class JoinTests(unittest.TestCase):
 def test_shards_join_and_sequence_mismatch(self):
  with tempfile.TemporaryDirectory() as d:
   root=Path(d);shards=root/'shards';shards.mkdir()
   af=['uniprot_accession','uniprot_residue_number','uniprot_residue_name','pdb_id','selected_chain_id','pdb_residue_number']
   for i in range(64):
    p=shards/'shard_{:03d}'.format(i);p.mkdir();(p/'summary.json').write_text('{}')
    rows=[dict(zip(af,['P12345','10','A','1ABC','A','11']))] if i==0 else []
    tsv(p/'residue_distance_atlas.tsv',af,rows);tsv(p/'failures.tsv',['reason'],[])
   fields=['gps2m_mapping_status','mutation_class','uniprot_accession','residue_position','reference_amino_acid','alternate_amino_acid','protein_sequence','source_record_id','source_dataset']
   data=[dict(zip(fields,['unique','amino_acid_substitution','P12345','10','A','V','AAAAAAAAAA','SRC1','ALE'])),dict(zip(fields,['unique','amino_acid_substitution','P12345','10','C','W','AAAAAAAAAA','SRC2','ALE']))]
   mutations=root/'mutations.tsv';tsv(mutations,fields,data)
   out=root/'run'
   subprocess.run([sys.executable,'-B',str(ROOT/'run_join.py'),'--distance-shards',str(shards),'--mutations',str(mutations),'--output-run',str(out)],check=True,capture_output=True,text=True)
   with (out/'merged/mutation_site_distance.tsv').open(encoding='utf-8',newline='') as f:rows=list(csv.DictReader(f,delimiter='\t'))
   self.assertEqual(len(rows),2)
   self.assertEqual({x['reference_amino_acid']:x['coverage_status'] for x in rows},{'A':'mapped','C':'unmapped'})
   self.assertEqual(next(x for x in rows if x['reference_amino_acid']=='C')['coverage_reason'],'reference_sequence_mismatch')
   self.assertFalse((root/'current').exists())
   self.assertTrue((shards/'shard_000/residue_distance_atlas.tsv').is_file())

 def test_reference_summary_rejects_changed_mutations(self):
  sys.path.insert(0,str(ROOT));import run_join
  with tempfile.TemporaryDirectory() as d:
   root=Path(d);mutation=root/'mut.tsv';mutation.write_text('mutations')
   summary=root/'summary.json';summary.write_text(json.dumps({'script_sha256':run_join.ORIGINAL_SCRIPT_SHA,'mutation_input_sha256':'0'*64,'archived_outputs':{}}))
   with self.assertRaisesRegex(ValueError,'Mutation input fingerprint differs'):
    run_join.reference_hashes(root,summary,mutation)

if __name__=='__main__':unittest.main()
