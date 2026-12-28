"""Capture allowlisted original project scripts to a PRIVATE sibling directory.

No source datasets are copied and no scripts are executed. This is a provenance
snapshot, not a portable raw-data pipeline. Review all files before sharing.
"""
import argparse, hashlib, json, os, re, shutil
from pathlib import Path
NAMES=[
 'analyze_stage8f1_assembly_shard.py','analyze_stage8f1r_repair_shard.py',
 'run_stage8f2_matched_null_statistics.py','gps2m_stage4_public_background_v1.py',
 'gps2m_stage5_public_mask_bootstrap_v1.py','gps2m_stage8e_atomic_metal_validation_v1.py',
 'gps2m_stage8a_nar_allele_hypotheses_v1.py','gps2m_stage8h_numeric_context_v1.py',
 'gps2m_stage11h_source_reconciliation_v1.py'
]
SECRET=re.compile(r'-----BEGIN (?:RSA |EC |OPENSSH )?PRIVATE KEY-----|\bgh[pousr]_[A-Za-z0-9]{20,}|\bgithub_pat_[A-Za-z0-9_]{20,}|\bsk-[A-Za-z0-9]{24,}|(?i:password|api_key|access_token)\s*=\s*["\'][^"\'\n]{8,}["\']')
def capture(root,out):
 root=root.resolve();out=out.resolve()
 if out.exists():raise ValueError('Snapshot already exists')
 if out==root or root in out.parents:raise ValueError('Snapshot must be outside original checkout')
 out.mkdir(mode=0o700,parents=True)
 found=[];missing=[];skipped=[]
 scripts=root/'scripts'
 for name in NAMES:
  paths=([root/name] if (root/name).is_file() else [])
  if scripts.is_dir():paths+=list(scripts.rglob(name))
  paths=[p for p in paths if p.is_file() and not p.is_symlink() and p.stat().st_size<=2_000_000]
  if not paths:missing.append(name)
  for p in paths:
   text=p.read_text(encoding='utf-8',errors='strict')
   rel=p.relative_to(root)
   if SECRET.search(text):
    skipped.append(str(rel));continue
   target=out/'scripts'/rel
   target.parent.mkdir(parents=True,exist_ok=True)
   shutil.copyfile(p,target)
   found.append({'path':str(rel),'sha256':hashlib.sha256(p.read_bytes()).hexdigest()})
 (out/'inventory.json').write_text(json.dumps({'captured':found,'missing_names':missing,'skipped_flagged':skipped},indent=2)+'\n')
 (out/'README.txt').write_text('PRIVATE source snapshot. Original scripts may contain local paths or sensitive information. Review before sharing. No datasets copied. Scripts are historical and may require original environments and inputs.\n')
 return len(found),missing,skipped
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--root',type=Path,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args()
 n,m,s=capture(a.root,a.out);print('[PRIVATE SNAPSHOT]',n,'scripts | missing',len(m),'| flagged',len(s))
