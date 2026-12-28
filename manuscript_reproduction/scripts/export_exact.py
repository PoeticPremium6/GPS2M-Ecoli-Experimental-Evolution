"""Export the exact structural tests from bundled grouped control counts."""
import argparse, csv, sys
from pathlib import Path
sys.dont_write_bytecode=True
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'reproducibility'))
from exact import results, cols, adjusted

def main():
 p=argparse.ArgumentParser()
 p.add_argument('--output',type=Path,required=True)
 a=p.parse_args()
 rows=list(results(ROOT/'reproducibility/inputs/matched_counts.tsv'))
 require=len(rows)==54
 if not require: raise ValueError('Expected 54 tests')
 subset=[r for r in rows if r[0] not in ('Public ALE','LTEE')]
 if len(subset)!=42: raise ValueError('Expected 42 original subset tests')
 q=dict(zip([r[:2] for r in subset],adjusted([r[-2] for r in subset])))
 a.output.parent.mkdir(parents=True,exist_ok=True)
 with a.output.open('x',encoding='utf-8',newline='') as f:
  w=csv.writer(f,delimiter='\t')
  w.writerow(cols+['bh_q_all_42_sensitivity_tests'])
  for r in rows:w.writerow(list(r)+[q.get(r[:2],'NA')])
 print('[PASS] Exported 54 exact tests to',a.output)
if __name__=='__main__':main()
