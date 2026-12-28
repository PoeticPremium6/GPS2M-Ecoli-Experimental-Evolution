"""Verify the SHA-256 manifest for the distributed release files."""
import hashlib
from pathlib import Path
root=Path(__file__).resolve().parents[1]
manifest=root/'provenance/SHA256SUMS.txt'
n=0
for line in manifest.read_text(encoding='utf-8').splitlines():
 digest,rel=line.split('  ',1)
 p=root/rel
 if not p.is_file():raise SystemExit('[FAIL] Missing '+rel)
 h=hashlib.sha256()
 with p.open('rb') as f:
  for block in iter(lambda:f.read(1024**2),b''):h.update(block)
 if h.hexdigest()!=digest:raise SystemExit('[FAIL] Changed '+rel)
 n+=1
print('[PASS]',n,'release files match SHA-256')
