"""Re-select the primary controls from normalized, post-exclusion positions. Python 3 standard library."""
from collections import Counter, defaultdict, namedtuple
from pathlib import Path
import csv, hashlib, heapq, argparse, json

BASE=Path(__file__).resolve().parent
OUTCOMES='direct_transition_contact_3a interface_contact_5a interface_near_8a metal_adjacent_interface_10a metal_adjacent_interface_8a transition_metal_near_8a'.split()
Row=namedtuple('Row','key chain source aa group decile partner flags')
def check(ok,why):
    if not ok: raise ValueError(why)
def rows(path):
    with path.open(encoding='utf-8',newline='') as f:yield from csv.DictReader(f,delimiter='\t')
def parse(r):
    chain=(r['pdb'],r['chain'])
    key=chain+(int(r['residue_number']),r['insertion'])
    row=Row(key,chain,r['assembly'],r['aa'],r['aa_group'],int(r['decile']),r['partner'],tuple(int(r[k]) for k in OUTCOMES))
    check(1<=row.decile<=10 and set(row.flags)<={0,1},'Invalid position')
    return row
def select(pool,case,sid):
    by=[[] for _ in range(7)]
    for p in pool:
        same=p.aa==case.aa
        group=p.group==case.group
        delta=abs(p.decile-case.decile)
        for t,keep in enumerate((same and delta==0,same and delta<=1,same,group and delta<=1,group,delta<=1,True)):
            if keep:by[t].append(p)
    def score(p):
        key='|'.join(['20260730',sid,*map(str,p.key)])
        return hashlib.sha256(key.encode('utf-8')).digest()[:8]
    for tier,candidates in enumerate(by,1):
        if len(candidates)>=20:
            return tier,heapq.nsmallest(20,candidates,key=score),candidates
    raise ValueError('Insufficient controls')
def replay(dest):
    if dest.exists():raise ValueError('Choose a new output directory')
    pool=defaultdict(list)
    positions=set()
    for r in rows(BASE/'controls/pool.tsv'):
        p=parse(r)
        check(p.key not in positions,'Repeated pool key')
        positions.add(p.key)
        pool[p.chain].append(p)
    print('[POOL]',len(positions),'positions in',len(pool),'chains',flush=True)
    counts,bench,partners,tiers,size,primary=map(lambda _:Counter(),range(6))
    used=defaultdict(Counter)
    proteins=defaultdict(Counter)
    seen=set()
    for r in rows(BASE/'controls/sites.tsv'):
        c=parse(r)
        co,sid,protein=(r[k] for k in ('cohort','site_key','protein'))
        check((co,sid) not in seen and c.key not in positions,'Repeated case or case in pool')
        seen.add((co,sid))
        size[co]+=1
        rpob=int(protein=='P0A8V2')
        t,controls,eligible=select(pool[c.chain],c,sid)
        check(len({p.key for p in controls})==20 and all(p.source==c.source for p in eligible),'Assignment consistency')
        tiers[co,t]+=1
        used[co].update(p.key for p in controls)
        partners[co,rpob,'observed',c.partner]+=1
        partners.update((co,rpob,'controls',p.partner) for p in controls)
        for j,o in enumerate(OUTCOMES):
            y=c.flags[j]
            n=sum(p.flags[j] for p in controls)
            counts[co,c.source,t,rpob,o,n,y]+=1
            bench[co,rpob,o,len(eligible),sum(p.flags[j] for p in eligible),n,y]+=1
            primary[co,o,n,'sites']+=1
            primary[co,o,n,'obs']+=y
            for selection,keep in [('original',c.source=='original'),('identity',t<=3)]:
                if keep:proteins[co,selection,o,rpob,protein].update(sites=1,observed=y,controls=n)
    check(size=={'LTEE':1359,'Public ALE':553},'Cohort counts')
    expected=Counter({(r['cohort'],int(r['category'][0])):int(r['sites']) for r in rows(BASE.parent/'tables/Table_S2_Mapping_and_matching.tsv') if r['classification']=='public_mask'})
    check(tiers==expected,'Matching tiers')
    reference=Counter()
    for r in rows(BASE/'inputs/matched_counts.tsv'):
        co=r['selection']
        if co in size:
            key=co,r['outcome'],int(r['controls_positive_of_20'])
            reference[key+('sites',)]=int(r['sites'])
            reference[key+('obs',)]=int(r['observed_positive'])
    check(primary==reference,'Primary distributions differ')
    groups=Counter((co,s,o,b,v['sites'],v['observed'],v['controls']) for (co,s,o,b,_),v in proteins.items())
    freq=Counter((co,n) for co,assign in used.items() for n in assign.values())
    dest.mkdir(parents=True)
    for name,data in [('counts',counts),('pools',bench),('proteins',groups),('partners',partners),('reuse',freq)]:
        path=BASE/'inputs'/('focus_'+name+'.tsv')
        with path.open(encoding='utf-8') as f:header=f.readline().rstrip('\n').split('\t')
        out=dest/path.name
        with out.open('x',encoding='utf-8',newline='') as f:
            writer=csv.writer(f,delimiter='\t',lineterminator='\n')
            writer.writerow(header)
            writer.writerows([*k,n] for k,n in sorted(data.items()))
        check(out.read_bytes()==path.read_bytes(),'Summary differs '+name)
    report={'cohort_sites':dict(size),'post_mask_positions':len(positions),'chains':len(pool),
            'assignments':sum(sum(v.values()) for v in used.values()),'outcomes':len(OUTCOMES),
            'matched_primary_counts':True,'identical_aggregate_files':5,
            'scope':'Starts with selected sites and post-exclusion chain pools. Does not rebuild the atlas, decide eligibility or prove the identity of historical controls.'}
    (dest/'report.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
    print('[PASS]',len(seen),'sites,',report['assignments'],'assignments, all primary distributions and five summaries')
if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out',type=Path,required=True)
    replay(parser.parse_args().out)
