"""Generate the eight displayed rows in Table 1 from the checked S5 files."""
import csv
from pathlib import Path
import sys
ROOT=Path(__file__).resolve().parents[1]
def read(name):
    with (ROOT/'tables/support'/('S5_'+name+'.tsv')).open(encoding='utf-8') as f:
        return list(csv.DictReader(f,delimiter='\t'))

def rows():
    yield ['ALE selection','Sites','Obs.','Exp.','Ratio (95% interval)','q (6)','q (42)','q (24)','q (66)']
    a=read('interface_summary')
    b={r['subset']:r for r in read('assembly_and_matching')
       if r['cohort']=='Public ALE' and r['outcome']=='interface_near_8a'}
    other={r['subset']:r for r in read('RpoB_by_subset')}
    def minus(key):
        return {k[len('remaining_'):]:v for k,v in other[key].items() if k.startswith('remaining_')}
    if [v['selection'] for v in a]!=['Public ALE','Exact SIFTS','Excluding RpoB','Exact SIFTS without RpoB']:
        raise ValueError('Interface summary order')
    for title,r in [('All sites',a[0]),('All except RpoB',a[2]),('Exact SIFTS',a[1]),
                    ('Exact except RpoB',a[3]),('First annotated',b['original']),
                    ('First except RpoB',minus('original')),('Same amino acid',b['identity']),
                    ('Same except RpoB',minus('identity'))]:
        interval='{:.3f} ({:.3f}–{:.3f})'.format(*(float(r[k]) for k in ('ratio','protein_low','protein_high')))
        vals=[r.get(k,'NA') for k in ('q_six','q_42','q_24','q_66')]
        yield [title,r['sites'],r['observed'],format(float(r['expected']),'.2f'),interval,
               *['—' if v=='NA' else format(float(v),'.4f') for v in vals]]

if __name__=='__main__':
    csv.writer(sys.stdout,delimiter='\t',lineterminator='\n').writerows(rows())
