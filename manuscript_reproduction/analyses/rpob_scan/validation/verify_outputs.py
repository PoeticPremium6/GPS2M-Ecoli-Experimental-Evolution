#!/usr/bin/env python3
"""Compare a full deposited-count replay against v10.0's canonical tables and plots."""
import argparse,hashlib
from pathlib import Path
from PIL import Image,ImageChops
BASE=Path(__file__).resolve().parent
ROOT=BASE.parents[2]
def digest(p):return hashlib.sha256(p.read_bytes()).digest()
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--rerun",type=Path,required=True)
    p.add_argument("--results-only",action="store_true")
    a=p.parse_args()
    pairs=[(f,a.rerun/'results'/f.name) for f in sorted((BASE/'results').glob('*.csv'))]
    table=ROOT/'tables/Table_S12_RpoB_scan_glucose.tsv'
    pairs.append((table,a.rerun/'results'/table.name))
    if not a.results_only:
        pairs.extend((f,a.rerun/'figures/source_data'/f.name) for f in
            sorted((ROOT/'figures/source_data/supplementary/Figure_S8').glob('*.csv')))
    for x,y in pairs:
        if not y.is_file() or digest(x)!=digest(y):
            raise ValueError('Result/source mismatch: '+x.name)
    if len(pairs)!=(7 if a.results_only else 15):
        raise ValueError('Unexpected table count')
    n=0
    if not a.results_only:
        figs=[ROOT/'figures/supplementary/Figure_S8.png']+list(sorted((ROOT/'figures/panels/Figure_S8').glob('*.png')))
        for f in figs:
            with Image.open(f).convert('RGB') as x, Image.open(a.rerun/'figures'/f.name).convert('RGB') as y:
                if x.size!=y.size or ImageChops.difference(x,y).getbbox() is not None:
                    raise ValueError('PNG pixels differ: '+f.name)
            n+=1
        if n!=5:raise ValueError('Unexpected image count')
    print(f'[PASS] RpoB deposited-count replay: {len(pairs)} result/source tables byte-identical; {n} PNGs pixel-identical')
if __name__=='__main__':main()
