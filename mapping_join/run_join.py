#!/usr/bin/env python3
"""Join normalized mutation records to existing structural-distance shards."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import sys

ROOT=Path(__file__).resolve().parent
ORIGINAL_SCRIPT_SHA='e21957bb4e314a235d936c7d1861dc3c621c74348d8de8051bb5daccad3b8497'
NAMES=('residue_distance_atlas.tsv','mutation_event_distance.tsv','mutation_site_distance.tsv')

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

def reference_hashes(reference,summary,mutations):
 if reference is None:
  if summary is not None:raise ValueError('Reference summary requires reference directory')
  return None
 if not reference.is_dir():raise ValueError('Reference directory does not exist')
 if summary is None:
  hashes={name:sha(reference/name) for name in NAMES}
  print('Comparing with supplied references; their hashes are not independently pinned.',flush=True)
  return hashes
 data=json.loads(summary.read_text(encoding='utf-8'))
 if data.get('script_sha256')!=ORIGINAL_SCRIPT_SHA:raise ValueError('Reference summary script fingerprint differs')
 if data.get('mutation_input_sha256')!=sha(mutations):raise ValueError('Mutation input fingerprint differs from reference summary')
 entries=data.get('archived_outputs',{})
 hashes={}
 for name in NAMES:
  expected=entries.get(name,{}).get('sha256','')
  if not isinstance(expected,str) or len(expected)!=64 or sha(reference/name)!=expected:
   raise ValueError('Archived reference differs from verified summary: '+name)
  hashes[name]=expected
 return hashes

def main():
 parser=argparse.ArgumentParser(description=__doc__)
 parser.add_argument('--distance-shards',required=True,type=Path,help='Directory containing 64 original distance-shard folders')
 parser.add_argument('--mutations',required=True,type=Path,help='Normalized mutation-to-UniProt table')
 parser.add_argument('--output-run',required=True,type=Path,help='New run directory outside source inputs')
 parser.add_argument('--reference-dir',type=Path,help='Optional archived merged directory')
 parser.add_argument('--reference-summary',type=Path,help='Optional earlier audit summary binding source fingerprints')
 args=parser.parse_args();shards=args.distance_shards.resolve();mutations=args.mutations.resolve();out=args.output_run.resolve()
 reference=args.reference_dir.resolve() if args.reference_dir else None
 if not shards.is_dir() or not mutations.is_file():parser.error('Distance shards and mutation input must exist')
 protected=[ROOT,shards]+([reference] if reference else [])
 if out.exists() or any(out==p or p in out.parents for p in protected):parser.error('Choose a new output directory outside package and inputs')
 for i in range(64):
  d=shards/'shard_{:03d}'.format(i)
  for name in ('summary.json','residue_distance_atlas.tsv','failures.tsv'):
   if not (d/name).is_file():raise ValueError('Missing shard input: '+str(d/name))
 verify_package()
 hashes=reference_hashes(reference,args.reference_summary,mutations)
 out.mkdir(parents=True,exist_ok=False)
 (out/'distance_shards').symlink_to(shards,target_is_directory=True)
 subprocess.run([sys.executable,'-B',str(ROOT/'sources/merge_and_join_mutations.py'),'--run-dir',str(out),'--mutations',str(mutations)],check=True)
 if hashes:
  for name,expected in hashes.items():
   if sha(out/'merged'/name)!=expected:raise ValueError('Rebuilt file differs from supplied archived reference: '+name)
  print('PASS: All three rebuilt tables match supplied references byte for byte',flush=True)
 else:print('Reference comparison not requested.',flush=True)
 print('Outputs: '+str(out/'merged'),flush=True)
 print('This uses existing distance shards; it does not rebuild raw SIFTS mappings.',flush=True)

if __name__=='__main__':main()
