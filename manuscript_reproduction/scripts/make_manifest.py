"""Refresh the release manifest after intentional, reviewed changes."""
import hashlib
from pathlib import Path
root=Path(__file__).resolve().parents[1]
dest=root/'provenance/SHA256SUMS.txt'
skip={'.git','build','.venv','venv','__pycache__','.pytest_cache'}
rows=[]
for p in sorted(root.rglob('*')):
 if not p.is_file() or p==dest or any(x in skip for x in p.relative_to(root).parts):continue
 if p.is_symlink():raise ValueError('Symlink '+str(p))
 h=hashlib.sha256(p.read_bytes()).hexdigest()
 rows.append(h+'  '+p.relative_to(root).as_posix())
dest.write_text('\n'.join(rows)+'\n',encoding='utf-8')
print('[MANIFEST]',len(rows),'files')
