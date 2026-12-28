#!/usr/bin/env python3
"""Replay frozen atlas geometry using supplied local PDB coordinates."""
import argparse
import concurrent.futures
import importlib.util
import json
import multiprocessing
import os
import re
import resource
import sys
import time
from collections import Counter
from pathlib import Path
import pandas as pd
import comparison as comp

ROOT=Path(__file__).resolve().parent
FROZEN={
 'stage8f1_pdb_qc.tsv':'4041039cfb5157ddd4fbaf0fd1f17add7a934aa4f905bb502d132a98893d0206',
 'stage8f1_mutation_interface_features.tsv.gz':'e22ec83c2b1aedcd219f891872d94dc9cc2c9510c1e6eceb8540b907632d3538',
 'stage8f1_residue_interface_universe.tsv.gz':'58538b92f465913a5d9bfd682a7c2c2a4549fd240b071d30d0661385e0e80198',
}
G={}

def load_module(name,path):
 spec=importlib.util.spec_from_file_location(name,path);obj=importlib.util.module_from_spec(spec);sys.modules[name]=obj;spec.loader.exec_module(obj);return obj

def verify_package():
 hashes=json.loads((ROOT/'SHA256.json').read_text(encoding='utf-8'))
 for name,expected in hashes.items():
  path=ROOT/name
  if not path.is_file() or comp.sha(path)!=expected:raise ValueError('Missing or changed package file: '+name)
 print('PASS: {} package files match SHA-256'.format(len(hashes)),flush=True)

def read_coordinate_reference(path,ids):
 if path is None:return None
 data=json.loads(path.read_text(encoding='utf-8'))
 records=data.get('results',[])
 if len(records)!=len(ids) or any(not row.get('match') for row in records):raise ValueError('Coordinate reference is incomplete')
 mapping={str(row['pdb_id']).upper():row['coordinate_sha256'] for row in records}
 if set(mapping)!=ids or any(not re.fullmatch(r'[0-9a-f]{64}',str(x)) for x in mapping.values()):raise ValueError('Coordinate reference identifiers or hashes differ')
 return mapping

def run_one(record):
 pdb=str(record['pdb_id']).upper();start=time.monotonic()
 try:
  oldm=G['mutations'][pdb];oldr=G['residues'][pdb];coord=G['coordinates']/(pdb.lower()+'.cif.gz')
  if not coord.is_file():raise ValueError('Missing coordinate file')
  digest=comp.sha(coord)
  if G['reference'] is not None and digest!=G['reference'][pdb]:raise ValueError('Coordinate fingerprint differs')
  sites=oldm[['pdb_id','selected_chain_id','pdb_residue_number']].copy()
  inp={'pdb_id':pdb,'local_coordinate_path':str(coord)}
  if pd.notna(record.get('repair_version')):newm,newr,newq=G['repair'].analyze_pdb_repair(G['base'],inp,sites)
  else:newm,newr,newq=G['base'].analyze_pdb(inp,sites)
  if newq['status']!=str(record['status']):raise ValueError('QC status differs: '+str(newq['status'])+' vs '+str(record['status']))
  for col in ('assembly_copy_count','assembly_protein_atom_count','assembly_all_metal_atom_count','assembly_transition_cofactor_metal_atom_count','selected_chain_count','site_rows_requested','site_rows_mapped','residue_universe_rows'):
   if int(newq[col])!=int(record[col]):raise ValueError('QC mismatch: '+col)
  if comp.site_signatures(newm)!=comp.site_signatures(oldm):raise ValueError('Site keys or mapping statuses differ')
  original_keys=comp.KEYS.copy();residue_keys=original_keys+['residue_name']
  if newr.duplicated(residue_keys).any() or oldr.duplicated(residue_keys).any():raise ValueError('Duplicate residue key even after including residue name')
  try:
   comp.KEYS=residue_keys
   diff_r=comp.compare(newr,oldr,pdb+' residue universe',False)
  finally:comp.KEYS=original_keys
  if newm.duplicated(original_keys).any() or oldm.duplicated(original_keys).any():raise ValueError('Duplicate mapped site key')
  diff_m=comp.compare(newm,oldm,pdb+' mapped sites',True)
  return {'pdb_id':pdb,'match':True,'qc_status':newq['status'],'sites':len(oldm),'mapped':int(newq['site_rows_mapped']),'residues':len(oldr),'differences':diff_r+diff_m,'coordinate_sha256':digest,'seconds':round(time.monotonic()-start,2),'worker_peak_MiB':round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024,1)}
 except Exception as exc:
  return {'pdb_id':pdb,'match':False,'error':type(exc).__name__+': '+str(exc),'seconds':round(time.monotonic()-start,2)}

def main():
 parser=argparse.ArgumentParser(description=__doc__)
 parser.add_argument('--atlas-outputs',required=True,type=Path,help='Directory containing three frozen atlas output files')
 parser.add_argument('--coordinates-dir',required=True,type=Path,help='Directory containing lower-case PDB .cif.gz files')
 parser.add_argument('--reference-coordinates',type=Path,help='Optional prior full replay summary.json containing coordinate hashes')
 parser.add_argument('--output',required=True,type=Path,help='New output directory outside all input and package directories')
 parser.add_argument('--workers',type=int,default=4)
 args=parser.parse_args();atlas=args.atlas_outputs.resolve();coords=args.coordinates_dir.resolve();out=args.output.resolve()
 if args.workers<1 or args.workers>32:parser.error('workers must be between 1 and 32')
 if not atlas.is_dir() or not coords.is_dir():parser.error('Atlas output and coordinate directories must exist')
 if out.exists() or any(out==p or p in out.parents for p in (ROOT,atlas,coords)):parser.error('Choose a new output directory outside the package and inputs')
 verify_package()
 for name,expected in FROZEN.items():
  path=atlas/name
  if not path.is_file() or comp.sha(path)!=expected:raise ValueError('Missing or changed frozen input: '+str(path))
 q=pd.read_csv(atlas/'stage8f1_pdb_qc.tsv',sep='\t',low_memory=False)
 m=pd.read_csv(atlas/'stage8f1_mutation_interface_features.tsv.gz',sep='\t',compression='gzip',low_memory=False)
 r=pd.read_csv(atlas/'stage8f1_residue_interface_universe.tsv.gz',sep='\t',compression='gzip',low_memory=False)
 if len(q)!=666 or q['pdb_id'].astype(str).str.upper().duplicated().any():raise ValueError('Unexpected archived QC entries')
 m['pdb_id']=m['pdb_id'].astype(str).str.upper();r['pdb_id']=r['pdb_id'].astype(str).str.upper()
 mut={key:group.copy() for key,group in m.groupby('pdb_id',sort=False)}
 res={key:group.copy() for key,group in r.groupby('pdb_id',sort=False)}
 ids=set(q['pdb_id'].astype(str).str.upper())
 if any(not re.fullmatch(r'[0-9][A-Z0-9]{3}',x) for x in ids):raise ValueError('Unexpected PDB ID format')
 if set(mut)!=ids or set(res)!=ids:raise ValueError('Atlas PDB coverage differs across tables')
 if set(r.columns)!=set(comp.KEYS+comp.NUMERIC+comp.TEXT):raise ValueError('Residue columns differ from the calibrated comparison')
 missing=[pdb for pdb in ids if not (coords/(pdb.lower()+'.cif.gz')).is_file()]
 if missing:raise ValueError('Missing coordinate files: {}'.format(len(missing)))
 reference=read_coordinate_reference(args.reference_coordinates,ids)
 G.update(base=load_module('gps2m_atlas_base',ROOT/'sources/analyze_stage8f1_assembly_shard.py'),repair=load_module('gps2m_atlas_repair',ROOT/'sources/analyze_stage8f1r_repair_shard.py'),mutations=mut,residues=res,coordinates=coords,reference=reference)
 out.mkdir(parents=True,exist_ok=False)
 records=q.to_dict('records');results=[];start=time.monotonic()
 print('Replaying {} PDB entries with {} workers'.format(len(records),args.workers),flush=True)
 with concurrent.futures.ProcessPoolExecutor(max_workers=args.workers,mp_context=multiprocessing.get_context('fork')) as pool:
  futures={pool.submit(run_one,row):str(row['pdb_id']) for row in records}
  for future in concurrent.futures.as_completed(futures):
   try:item=future.result()
   except Exception as exc:item={'pdb_id':futures[future],'match':False,'error':type(exc).__name__+': '+str(exc)}
   results.append(item)
   if not item['match']:print('MISMATCH {}: {}'.format(item['pdb_id'],item['error']),flush=True)
   if len(results)%20==0 or len(results)==len(records):print('Progress: {}/{} | mismatches {} | elapsed {:.1f} min'.format(len(results),len(records),sum(not x['match'] for x in results),(time.monotonic()-start)/60),flush=True)
 successful=[x for x in results if x['match']];failed=[x for x in results if not x['match']]
 statuses=Counter(x['qc_status'] for x in successful);differences=Counter()
 for item in successful:
  for d in item['differences']:differences[d['field']+' | '+d['difference']]+=d['rows']
 summary={'scope':'Full PDB-coordinate geometry replay using archived site mappings; not raw mapping reconstruction','pdb_expected':len(records),'pdb_matched':len(successful),'pdb_mismatched':len(failed),'qc_statuses_for_matched':dict(statuses),'recorded_representation_differences':dict(differences),'elapsed_seconds':round(time.monotonic()-start,1),'workers':args.workers,'largest_worker_peak_MiB':max((x.get('worker_peak_MiB',0) for x in successful),default=0),'coordinates_checked_against_reference':reference is not None,'results':sorted(results,key=lambda x:x['pdb_id'])}
 (out/'summary.json').write_text(json.dumps(summary,indent=2,sort_keys=True)+'\n',encoding='utf-8')
 print('QC statuses reproduced:',dict(statuses),flush=True)
 print('Representation differences:',dict(differences),flush=True)
 print('Largest worker peak: {} MiB'.format(summary['largest_worker_peak_MiB']),flush=True)
 print('Summary:',out/'summary.json',flush=True)
 if failed:raise SystemExit('STOP: {} PDB replays need review; inputs unchanged'.format(len(failed)))
 print('PASS: All 666 entries matched their archived QC and compared geometry.',flush=True)
 print('Archived warnings/failure remain warnings/failure. Site mapping was not rebuilt.',flush=True)

if __name__=='__main__':main()
