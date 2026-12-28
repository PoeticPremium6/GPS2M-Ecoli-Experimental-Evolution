#!/usr/bin/env python3
"""Read-only public-mask control reconstruction. Run as a Slurm job."""
import argparse, csv, gzip, hashlib, heapq, importlib.util, json, os, re, sys
from collections import Counter, defaultdict
from pathlib import Path
import pandas as pd

OUTCOMES = ['direct_transition_contact_3a','interface_contact_5a',
 'interface_near_8a','metal_adjacent_interface_10a','metal_adjacent_interface_8a',
 'transition_metal_near_8a']
ATLAS = 'data/interim/experimental_assembly_atlas/20260730T190758Z_stage8f1r/outputs'
SCRIPTS = 'scripts/analysis/run_stage8f2_matched_null_statistics.py'
LOCKED = {
 SCRIPTS:'5e1869c8dde5e74f59e6d6dc18fed353855320a06b0109c46c618599849a8c10',
 ATLAS+'/stage8f1_mutation_interface_features.tsv.gz':'e22ec83c2b1aedcd219f891872d94dc9cc2c9510c1e6eceb8540b907632d3538',
 ATLAS+'/stage8f1_residue_interface_universe.tsv.gz':'58538b92f465913a5d9bfd682a7c2c2a4549fd240b071d30d0661385e0e80198',
 ATLAS+'/stage8f1_pdb_qc.tsv':'4041039cfb5157ddd4fbaf0fd1f17add7a934aa4f905bb502d132a98893d0206',
 'manuscript/release_candidate_v9_0/reproducibility/inputs/matched_counts.tsv':'0cfabcede64b4dd96dab7691006d55b6b646ff188ffc0c51bb6a3eb9bba1544c',
}
def log(s): print(s,flush=True)
def require(ok,msg):
 if not ok: raise ValueError(msg)
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for block in iter(lambda:f.read(1024**2),b''): h.update(block)
 return h.hexdigest()
def read(p):
 with p.open(encoding='utf-8-sig',newline='') as f: yield from csv.DictReader(f,delimiter='\t')
def norm(v):
 if pd.isna(v):return ''
 s=str(v).strip()
 if s.lower() in ('nan','none','null'):return ''
 return s[:-2] if re.fullmatch(r'-?\d+\.0+',s) else s
def site_key(r):
 return (norm(r['uniprot_accession']),norm(r['pdb_id']).upper(),
  norm(r['selected_chain_id']),norm(r['pdb_residue_number']),norm(r.get('insertion_code','')))
def residue_key(r):
 return (r.pdb_id,r.selected_chain_id,int(r.pdb_residue_number),r.insertion_code)
def choose(pool,aa,cls,decile,sid,*,with_pool=False):
 # Independent implementation of the documented seven-tier selection.
 a=pool.aa1.eq(aa)
 c=pool.aa_class.eq(cls)
 d=pool.chain_position_decile
 near=d.between(max(1,decile-1),min(10,decile+1))
 masks=[a & d.eq(decile),a & near,a,c & near,c,near,pd.Series(True,index=pool.index)]
 candidates=[pool.loc[m] for m in masks]
 tier=next((i for i,p in enumerate(candidates) if len(p)>=20),None)
 if tier is None: tier=max(range(7),key=lambda i:len(candidates[i]))
 p=candidates[tier]
 def score(r):
  key=f'20260730|{sid}|{r.pdb_id}|{r.selected_chain_id}|{int(r.pdb_residue_number)}|{r.insertion_code}'
  return int(hashlib.sha256(key.encode()).hexdigest()[:16],16)
 # Stable ordering preserves input order for any tied scores.
 records=list(p.itertuples(index=False))
 picked = heapq.nsmallest(20,records,key=score)
 return (tier+1,picked,p) if with_pool else (tier+1,picked)

def main(root,out):
 root=root.resolve();out=out.resolve()
 require(root.name=='GPS2M','Expected GPS2M repository root')
 out.mkdir(parents=True,exist_ok=True)
 hashes={}
 for rel,h in LOCKED.items():
  p=root/rel
  require(p.is_file(),f'Missing input: {rel}')
  hashes[rel]=sha(p)
  require(hashes[rel]==h,f'Fingerprint mismatch: {rel}')
 log('[PASS] Frozen atlas, matching source and manuscript count fingerprints')
 source=root/'data/interim/ale_ltee_legacy/combined_mutations.tsv'
 ale=root/'audits/gps2m_stage2/binhuan_matched_v1_20261121T202904Z/case_strata.tsv'
 ltee=root/'audits/gps2m_stage3/ltee_structural_v1_20261121T204002Z_lH57Qz/ltee_population_protein_sites.tsv'
 for p in (source,ale,ltee):
  require(p.is_file(),'Missing cohort input '+p.name)
  hashes[str(p.relative_to(root))]=sha(p)
 (out/'input_hashes.json').write_text(json.dumps(hashes,indent=2)+'\n')
 spec=importlib.util.spec_from_file_location('gps2m_stage8_original',root/SCRIPTS)
 mod=importlib.util.module_from_spec(spec);sys.modules[spec.name]=mod
 spec.loader.exec_module(mod)
 log('[1/3] Loading atlas and normalizing coordinates with archived preparation code')
 ap=root/ATLAS
 features=pd.read_csv(ap/'stage8f1_mutation_interface_features.tsv.gz',sep='\t',low_memory=False)
 universe=pd.read_csv(ap/'stage8f1_residue_interface_universe.tsv.gz',sep='\t',low_memory=False)
 qc=pd.read_csv(ap/'stage8f1_pdb_qc.tsv',sep='\t',low_memory=False)
 residues,_=mod.prepare_residue_universe(universe)
 cases,_=mod.prepare_mutations(features,residues,qc)
 del universe,qc
 cases['mutation_id']=cases['mutation_id'].astype(str)
 require(cases.mutation_id.is_unique,'Nonunique prepared case IDs')
 srcclass={}
 for r in read(source):
  srcclass[r['source_record_id']]=('LTEE' if r['source_dataset']=='LTEE'
    else 'public_ALE' if r['data_published'].strip()=='pub' else 'other_ALE')
 allowed=set()
 for _,r in features.iterrows():
  if norm(r.get('assembly_residue_mapped'))!='1':continue
  ids=set(re.findall(r'SRCMUT_[0-9A-F]+',str(r.get('source_record_ids','')),re.I))
  if any(srcclass.get(i) in ('public_ALE','LTEE') for i in ids):allowed.add(site_key(r))
 allowed_cases=cases.loc[[site_key(r) in allowed for _,r in cases.iterrows()]]
 require(len(allowed_cases)==2501,'Public-mask case count differs')
 marked={residue_key(r) for r in allowed_cases.itertuples(index=False)}
 keep=[residue_key(r) not in marked for r in residues.itertuples(index=False)]
 pool=residues.loc[keep].copy()
 groups={k:g for k,g in pool.groupby('chain_id',sort=False)}
 units={'Public ALE':{r['stratum_id'] for r in read(ale) if r['tier']=='primary_candidate'},
        'LTEE':{r['stratum_id'] for r in read(ltee)}}
 require([len(v) for v in units.values()]==[553,1359],'Cohort counts differ')
 lookup=cases.set_index('mutation_id')
 expected=defaultdict(Counter)
 ref=root/'manuscript/release_candidate_v9_0/reproducibility/inputs/matched_counts.tsv'
 for r in read(ref):
  if r['selection'] in units:
   key=(r['selection'],r['outcome'],int(r['controls_positive_of_20']))
   expected[key]['sites']+=int(r['sites'])
   expected[key]['observed']+=int(r['observed_positive'])
 actual=defaultdict(Counter); tiers=Counter()
 log('[2/3] Rebuilding seven-tier, hash-ranked controls independently')
 for cohort,ids in units.items():
  require(ids.issubset(set(lookup.index)),'Missing prepared cohort cases')
  for sid in sorted(ids):
   r=lookup.loc[sid]
   require(r.chain_id in groups,'Missing control chain')
   tier,controls=choose(groups[r.chain_id],str(r.case_aa1),str(r.case_aa_class),
                        int(r.chain_position_decile),sid)
   require(len(controls)==20,'Fewer than 20 controls')
   tiers[(cohort,tier)]+=1
   for outcome in OUTCOMES:
    vals=[getattr(c,outcome) for c in controls]
    obs=r[outcome]
    require(all(v in (0,1) for v in vals) and obs in (0,1),'Nonbinary feature')
    key=(cohort,outcome,int(sum(vals)))
    actual[key]['sites']+=1
    actual[key]['observed']+=int(obs)
 log('[3/3] Comparing full control-count distributions against v9.0')
 differences=[]
 for key in sorted(set(expected)|set(actual)):
  for field in ('sites','observed'):
   a=actual[key][field];b=expected[key][field]
   if a!=b:differences.append((*key,field,b,a))
 with (out/'distribution_differences.tsv').open('w',newline='') as f:
  w=csv.writer(f,delimiter='\t');w.writerow(['cohort','outcome','controls_positive','field','reference','rebuilt']);w.writerows(differences)
 with (out/'tier_counts.tsv').open('w',newline='') as f:
  w=csv.writer(f,delimiter='\t');w.writerow(['cohort','tier','sites'])
  w.writerows((c,t,n) for (c,t),n in sorted(tiers.items()))
 result={'status':'PASS' if not differences else 'REVIEW',
         'cohort_sites':{c:len(s) for c,s in units.items()},
         'distribution_differences':len(differences),
         'scope':'Independent control selection; shared archived coordinate preparation and frozen atlas.'}
 (out/'summary.json').write_text(json.dumps(result,indent=2)+'\n')
 log('[%s] Distribution differences: %d'%(result['status'],len(differences)))
 log('[REPORT] '+str(out))
 log('[LIMIT] Does not rebuild the atlas or validate biological independence.')
 return 0 if not differences else 3
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--root',type=Path,required=True);p.add_argument('--out',type=Path,required=True)
 a=p.parse_args()
 try:sys.exit(main(a.root,a.out))
 except Exception as e:
  log('[STOP] '+type(e).__name__+': '+str(e));sys.exit(2)
