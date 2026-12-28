"""Reproduce the conditional structural results from counts, using only the standard library."""
from pathlib import Path
import math,csv,sys
from collections import defaultdict
def adjusted(p):
    order=sorted(range(len(p)),key=p.__getitem__)
    q=[1.0]*len(p)
    last=1.
    for i in reversed(range(len(p))):
        k=order[i]
        last=min(last,len(p)*p[k]/(i+1))
        q[k]=last
    return q
def calculate(rows):
    # Polynomial coefficients for the sum of independent, nonidentical Bernoulli draws
    total=obs=units=0
    dist=[1.0]
    for k,n,h in rows:
        if not (0<=k<=20 and 0<=h<=n):raise ValueError('Invalid aggregate')
        total+=n
        obs+=h
        units+=n*k
        p=k/20
        if k==0: continue
        for _ in range(n):
            dist=[a*(1-p)+b*p for a,b in zip(dist+[0.0],[0.0]+dist)]
    if abs(math.fsum(dist)-1)>1e-10:raise ArithmeticError('Mass error')
    # Compare integer distances from the conditional mean to keep ties inclusive
    p=min(1.,math.fsum(v for j,v in enumerate(dist) if abs(20*j-units)>=abs(20*obs-units)))
    return (total,obs,units/20,obs*20/units if units else None,p)
def results(path):
    sets=defaultdict(lambda:defaultdict(list))
    with open(path,encoding='utf-8') as fp:
        for x in csv.DictReader(fp,delimiter='\t'):
            sets[x['selection']][x['outcome']].append(tuple(int(x[k]) for k in ('controls_positive_of_20','sites','observed_positive')))
    for name,data in sets.items():
        if len(data)!=6:raise ValueError('Incomplete test family')
        z=[(name,k,*calculate(rows)) for k,rows in data.items()]
        for row,q in zip(z,adjusted([x[-1] for x in z])):yield row+(q,)
cols=['selection','outcome','sites','observed','expected','enrichment_ratio','exact_p','bh_q_six']
if __name__=='__main__':
    w=csv.writer(sys.stdout,delimiter='\t',lineterminator='\n')
    w.writerow(cols)
    w.writerows(results(Path(__file__).parent/'inputs/matched_counts.tsv'))
