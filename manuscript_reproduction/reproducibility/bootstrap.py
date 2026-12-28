"""Recreate published resampling intervals from anonymous aggregate pairs. Requires NumPy."""
import numpy as np
from pathlib import Path
import csv,hashlib
from collections import defaultdict
root=Path(__file__).resolve().parents[1]
def data(p):
    with open(p,encoding='utf-8') as fp:return list(csv.DictReader(fp,delimiter='\t'))
groups=defaultdict(list)
for r in data(root/'reproducibility/inputs/resampling_totals.tsv'):
    groups[(r['selection'],r['outcome'],r['unit'])].append([float(r['observed']),float(r['expected'])])
n=0
for ix in [4,5]:
    for row in data(next((root/'tables').glob('Table_S%d_*.tsv'%ix))):
        for unit in ['protein','label']:
            key=row['selection'],row['outcome'],unit
            if row[unit+'_low']=='NA':continue
            vals=np.array(groups[key])
            cohort='LTEE' if key[0]=='LTEE' else 'Public ALE'
            seed=int(hashlib.sha256((cohort+'|'+key[1]).encode()).hexdigest()[:8],16)
            rng=np.random.default_rng(seed+int(unit=='protein'))
            er=[]
            for _ in range(20):
                sums=vals[rng.integers(0,len(vals),size=(250,len(vals)))].sum(axis=1)
                sums=sums[sums[:,1]>0]
                er.extend(sums[:,0]/sums[:,1])
            ci=np.quantile(er,[.025,.975])
            if len(er)!=int(row['valid_'+unit+'_draws']) or not np.allclose(ci,[float(row[unit+'_low']),float(row[unit+'_high'])],atol=1e-10,rtol=0):raise ValueError(key)
            n+=1
if n!=38:raise ValueError(n)
print('[CHECKED] 38 grouped intervals, 5,000 resamples per series')

