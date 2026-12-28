#!/usr/bin/env python3
"""Build the Stage 8F1 manifest from a supplied frozen preflight."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import sys

ROOT=Path(__file__).resolve().parent
REFERENCE={
 'stage8f1_mapped_mutation_sites.tsv':'183cc07067484c9fdbcf8cdc99648fcf1b172aba58843d02afa120f2daef92aa',
 'stage8f1_pdb_shard_manifest.tsv':'6492266b044c7b47a95ebe59c4c1c2ab8546c350aae71d9c6a3d6e59fe7158b3',
}

def sha(path):
 h=hashlib.sha256()
 with path.open('rb') as f:
  for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
 return h.hexdigest()

def verify_package():
 hashes=json.loads((ROOT/'SHA256.json').read_text(encoding='utf-8'))
 for name,expected in hashes.items():
  path=ROOT/name
  if not path.is_file() or sha(path)!=expected:raise ValueError('Missing or changed package file: '+name)
 print('PASS: {} package files match SHA-256'.format(len(hashes)),flush=True)

def main():
 parser=argparse.ArgumentParser(description=__doc__)
 parser.add_argument('--preflight-run',required=True,type=Path,help='Existing preflight run with its outputs directory')
 parser.add_argument('--output-run',required=True,type=Path,help='New run directory outside the package and inputs')
 parser.add_argument('--reference-inputs',type=Path,help='Optional archived input directory for exact comparison')
 parser.add_argument('--n-shards',type=int,default=128)
 args=parser.parse_args();pre=args.preflight_run.resolve();out=args.output_run.resolve()
 reference=args.reference_inputs.resolve() if args.reference_inputs else None
 if not pre.is_dir():parser.error('Preflight run directory does not exist')
 if args.n_shards<1:parser.error('n-shards must be positive')
 protected=[ROOT,pre]+([reference] if reference else [])
 if out.exists() or any(out==p or p in out.parents for p in protected):parser.error('Choose a new output directory outside the package and input directories')
 for name in ('stage8f0_experimental_assembly_candidates.tsv','stage8f0_pdb_inventory.tsv'):
  if not (pre/'outputs'/name).is_file():parser.error('Missing preflight table: '+name)
 verify_package()
 if reference:
  for name,expected in REFERENCE.items():
   path=reference/name
   if not path.is_file() or sha(path)!=expected:raise ValueError('Missing or changed archived reference: '+name)
 subprocess.run([sys.executable,'-B',str(ROOT/'sources/build_stage8f1_manifest.py'),'--preflight-run',str(pre),'--run-dir',str(out),'--n-shards',str(args.n_shards)],check=True)
 if reference:
  for name,expected in REFERENCE.items():
   if sha(out/'inputs'/name)!=expected:raise ValueError('Rebuilt file differs from archived reference: '+name)
  print('PASS: Both rebuilt files match archived references byte for byte',flush=True)
 else:
  print('Reference comparison not requested.',flush=True)
 print('Outputs: '+str(out/'inputs'),flush=True)
 print('This starts from existing mappings; it does not rebuild sequence-to-PDB mapping.',flush=True)

if __name__=='__main__':main()
