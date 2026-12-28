import hashlib
from collections import Counter
import numpy as np
import pandas as pd

KEYS=['pdb_id','selected_chain_id','pdb_residue_number','insertion_code']

NUMERIC=['pdb_residue_number','assembly_copy_count_for_selected_chain','mapped_assembly_copy_count','mutation_to_interface_distance_a','interface_contact_5a','interface_near_8a','interface_partner_residue_count_5a','nearest_partner_residue_number','mutation_to_any_metal_distance_a','mutation_to_transition_cofactor_metal_distance_a','interface_partner_to_transition_cofactor_metal_distance_a','interface_metal_context_distance_a','metal_adjacent_interface_8a','metal_adjacent_interface_10a']

TEXT=['assembly_name','assembly_source','residue_name','nearest_partner_copy_id','nearest_partner_source_chain','nearest_partner_residue_name','nearest_any_metal_element','nearest_transition_cofactor_metal_element','interface_partner_nearest_transition_cofactor_metal_element']

ZERO_FLAGS={'interface_contact_5a','metal_adjacent_interface_8a','metal_adjacent_interface_10a'}

def sha(path):
 h=hashlib.sha256()
 with path.open('rb') as f:
  for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
 return h.hexdigest()

def normal(frame, unique=True):
 d=frame.copy()
 for k in ('pdb_id','selected_chain_id','insertion_code'):d[k]=d[k].fillna('').astype(str)
 d['pdb_residue_number']=pd.to_numeric(d['pdb_residue_number'],errors='raise').astype(int)
 if unique and d.duplicated(KEYS).any():raise ValueError('Duplicate structural residue key')
 return d.sort_values(KEYS).reset_index(drop=True)

def site_signatures(frame):
 d=normal(frame,unique=False)
 d['assembly_residue_mapped']=pd.to_numeric(d['assembly_residue_mapped'],errors='raise').astype(int)
 return Counter(d[KEYS+['assembly_residue_mapped']].itertuples(index=False,name=None))

def compare(actual,reference,label,is_site):
 a=normal(actual.drop_duplicates(KEYS));b=normal(reference.drop_duplicates(KEYS))
 if len(a)!=len(b) or not a[KEYS].equals(b[KEYS]):raise ValueError(label+': keys differ')
 if is_site:
  mapped_a=pd.to_numeric(a['assembly_residue_mapped'],errors='raise').astype(int)
  mapped_b=pd.to_numeric(b['assembly_residue_mapped'],errors='raise').astype(int)
  if not np.array_equal(mapped_a,mapped_b):raise ValueError(label+': mapping status differs')
 else:
  mapped_a=mapped_b=None
 differences=[]
 for col in NUMERIC:
  x=pd.to_numeric(a[col],errors='coerce').to_numpy(float);y=pd.to_numeric(b[col],errors='coerce').to_numpy(float)
  match=np.isclose(x,y,rtol=1e-6,atol=1e-6,equal_nan=True)
  allowed=np.zeros(len(a),dtype=bool)
  if is_site and col in ZERO_FLAGS:
   allowed=(mapped_a.to_numpy()==0)&(mapped_b.to_numpy()==0)&np.isnan(x)&(y==0)
  if np.any(~match & ~allowed):raise ValueError(label+': unexpected numeric mismatch '+col+' rows='+str(int((~match & ~allowed).sum())))
  n=int((~match & allowed).sum())
  if n:differences.append({'field':col,'difference':'unmapped computed missing; archived zero','rows':n})
 for col in TEXT:
  x=a[col].fillna('').astype(str);y=b[col].fillna('').astype(str)
  if col=='assembly_name':x=x.str.replace(r'\.0+$','',regex=True);y=y.str.replace(r'\.0+$','',regex=True)
  diff=x.ne(y)
  allowed=(x.eq('NA') & y.eq('')) if col=='nearest_any_metal_element' else pd.Series(False,index=x.index)
  if (diff & ~allowed).any():raise ValueError(label+': unexpected text mismatch '+col+' rows='+str(int((diff & ~allowed).sum())))
  n=int((diff & allowed).sum())
  if n:differences.append({'field':col,'difference':'computed sodium NA; archived blank','rows':n})
 return differences

