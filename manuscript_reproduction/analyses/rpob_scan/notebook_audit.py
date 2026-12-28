#!/usr/bin/env python3
"""Verify author notebooks and reproduce their glucose filter and selected slopes."""
import argparse,csv,hashlib,math,json
from pathlib import Path
from collections import Counter
A=('E546V','I572F','I572L','I572N','I966S')
TIMES=('Zero','One','Two','Three','Four','Five','Six')
def digest(p,alg):
 h=hashlib.new(alg)
 with p.open('rb') as f:
  for b in iter(lambda:f.read(1048576),b''): h.update(b)
 return h.hexdigest()
def fit(xs,ys,ws):
 sw=sum(ws);mx=sum(x*w for x,w in zip(xs,ws))/sw;my=sum(y*w for y,w in zip(ys,ws))/sw
 slope=sum(w*(x-mx)*(y-my) for x,y,w in zip(xs,ys,ws))/sum(w*(x-mx)**2 for x,w in zip(xs,ws))
 intercept=my-slope*mx
 return slope,sum((y-intercept-slope*x)**2 for x,y in zip(xs,ys))/len(xs)
def calc(row,ref,rep):
 vals=[]
 for t in TIMES:
  a=float(row['Glc'+rep+'_'+t]);b=float(ref['Glc'+rep+'_'+t])
  vals.append((math.log((a+.5)/(b+.5)),1/(1/(a+.5)+1/(b+.5))))
 for ix in ((1,2,3,4,5),(1,2,3,4),(1,2,3),(0,1,2)):
  s,m=fit([5*i for i in ix],[vals[i][0] for i in ix],[vals[i][1] for i in ix])
  if m<.2 or ix==(0,1,2):return s,m
def main():
 p=argparse.ArgumentParser()
 p.add_argument('--input',type=Path,required=True)
 p.add_argument('--notebook3',type=Path,required=True)
 p.add_argument('--notebook4',type=Path,required=True)
 p.add_argument('--output',type=Path,required=True)
 args=p.parse_args()
 assert digest(args.input,'sha256')=='a720379265833a5d7b3a139d1506c939f19f44deb1cd9ae41eed3b6cdbba4956'
 assert digest(args.notebook3,'md5')=='dfde37619ed39ee2c67700469d50e78e'
 assert digest(args.notebook4,'md5')=='eada9d036f5b09875db4ac8cd1816aba'
 cols=[q for rep in 'AB' for q in (['pre'+rep]+['Glc'+rep+'_'+t for t in TIMES])]
 def val(s):
  try:return float(s)
  except (TypeError,ValueError):return 0.0
 stop=[];target=[];refs=[]
 with args.input.open(newline='',encoding='utf-8-sig') as f:
  for r in csv.DictReader(f):
   total=sum(val(r[x]) for x in cols)
   if '*' in (r['aa_change'] or ''):stop.append(total)
   if r['Cluster']=='C135G':refs.append(r)
   if r['Non_syn_mutations'] in A and r['No_nonsyn_mutations']=='1':
    target.append((r,total))
 assert len(refs)==1
 stop.sort();loc=(len(stop)-1)*.99;lo=math.floor(loc);hi=math.ceil(loc)
 cutoff=stop[lo]+(stop[hi]-stop[lo])*(loc-lo)
 assert abs(cutoff-919.6)<1e-8
 result=[]
 for allele in A:
  for r,total in target:
   if r['Non_syn_mutations']!=allele:continue
   tokens=r['aa_change'].split(',')
   strict=Counter(tokens)==Counter((allele,'T563T')) and 'C135G' in r['Cluster'].split(',') and len(r['Cluster'].split(','))==2
   if not strict:continue
   for rep in 'AB':
    sl,mse=calc(r,refs[0],rep)
    stored=float(r['Glc'+rep+'_slope_weigted'])
    assert abs(sl-stored)<1e-8,(allele,rep,sl,stored)
    assert abs(mse-float(r['Glc'+rep+'_meansquared']))<1e-8
    result.append(dict(allele=allele,cluster=r['Cluster'],aa_change=r['aa_change'],replicate=rep,glucose_total_reads=total,stop_99_cutoff=cutoff,passes_code4_filter=total>cutoff,passes_code3_glucose_mse_both=float(r['GlcA_meansquared'])<=.1 and float(r['GlcB_meansquared'])<=.1,slope=stored,recalculated_slope=sl,recalculated_mse=mse))
 assert len(result)==8
 out=args.output;out.mkdir(parents=True,exist_ok=True)
 with (out/'pam_reference_glucose.tsv').open('w',newline='',encoding='utf8') as f:
  w=csv.DictWriter(f,fieldnames=list(result[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(result)
 counts={a:sum(r['Non_syn_mutations']==a and t>cutoff and '*' not in r['aa_change'] for r,t in target) for a in A}
 meta={'stop_variants':len(stop),'glucose_stop_percentile_99':cutoff,'qualifying_glucose_rows_by_allele':counts,'pam_reference_alleles':4,'slope_and_mse_reproduced':len(result),'scope':'Code 4 filter only, and Code 3 MSE condition reported separately. Target sites curated from Table S11, not unbiased. Do not treat synonymous-background records as independent biological replicates.'}
 (out/'notebook_audit_summary.json').write_text(json.dumps(meta,indent=2)+'\n')
 print(json.dumps(meta,indent=2))
if __name__=='__main__':main()
