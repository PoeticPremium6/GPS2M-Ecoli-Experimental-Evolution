"""Recompute the assembly, identity, influence and partner sensitivity tables."""
import argparse
import hashlib
import json
from pathlib import Path
import numpy as np
import pandas as pd
from exact import calculate, adjusted, results

ROOT = Path(__file__).resolve().parents[1]
INPUT = ROOT / 'reproducibility/inputs'
COHORTS = ('Public ALE','LTEE')
INTERFACE = 'interface_near_8a'
METAL = 'transition_metal_near_8a'
T = ROOT / 'tables'
OUTCOMES = sorted(pd.read_csv(T/'Table_S4_Matched_structural_outcomes.tsv',sep='\t').outcome.unique())


def check(test, why):
    if not test:
        raise ValueError(why)


def read(path):
    return pd.read_csv(path, sep='\t')


def stats(frame):
    rows = frame.groupby('positive_controls')[['sites','cases']].sum().reset_index()
    return calculate(rows.itertuples(index=False,name=None))


def bootstrap(groups, cohort, outcome, expected_stats):
    # Reuse the original seed rule. Sort aggregate tuples, independent of source row order.
    mat = groups.sort_values(['rpob','sites','observed','positive_controls'])
    z = np.repeat(mat[['sites','observed','positive_controls']].to_numpy(dtype=np.int64),
                  mat.proteins.to_numpy(dtype=np.int64), axis=0)
    n,obs,k = z.sum(axis=0)
    check((n,obs,k/20) == expected_stats[:3], 'Protein sums do not reconcile')
    seed = int(hashlib.sha256((cohort+'|'+outcome).encode()).hexdigest()[:8],16) + 1
    gen = np.random.default_rng(seed)
    ratios = []
    for _ in range(20):
        totals = z[gen.integers(len(z), size=(250,len(z)))].sum(axis=1)
        good = totals[totals[:,2]>0]
        ratios.extend(20 * good[:,1] / good[:,2])
    lo,hi = np.quantile(ratios,[.025,.975]) if ratios else (np.nan,np.nan)
    return dict(proteins=len(z), valid_draws=len(ratios), protein_low=lo, protein_high=hi)


def pool_diagnostics(d):
    # Every site has equal weight, irrespective of the size of its eligible pool.
    b = read(INPUT/'focus_pools.tsv')
    keys = ['cohort','rpob','outcome','observed','positive_controls']
    pd.testing.assert_series_equal(b.groupby(keys).sites.sum(), d.groupby(keys).sites.sum())
    check((b.eligible.ge(20) & b.positive_in_pool.ge(b.positive_controls) &
           (b.eligible-b.positive_in_pool).ge(20-b.positive_controls) & b.sites.gt(0)).all(),
          'Selected controls must be a subset of the full matching tier')
    out = []
    for (co,kind),group in b.groupby(['cohort','outcome']):
        for scope in ['all','without_RpoB'] if co=='Public ALE' and kind==INTERFACE else ['all']:
            z = group if scope=='all' else group[group.rpob==0]
            observed = int(z.sites @ z.observed)
            zero = z.positive_in_pool.eq(0)
            missed = z.positive_controls.eq(0)
            sampled = int(z.sites @ z.positive_controls) / 20
            full = sum(int(r.sites)*int(r.positive_in_pool)/int(r.eligible) for r in z.itertuples())
            out.append(dict(cohort=co, outcome=kind, scope=scope, sites=int(z.sites.sum()),
                            observed=observed, expected_20=sampled, expected_full=full,
                            ratio_20=observed/sampled, ratio_full=observed/full,
                            zero_in_20=int(z.loc[missed,'sites'].sum()),
                            zero_in_pool=int(z.loc[zero,'sites'].sum()),
                            positive_in_pool_only=int(z.loc[missed & ~zero,'sites'].sum()),
                            observed_with_zero_in_pool=int(z.loc[zero,'sites'] @ z.loc[zero,'observed'])))
    return pd.DataFrame(out)


def analyze():
    d = read(INPUT/'focus_counts.tsv')
    g = read(INPUT/'focus_proteins.tsv')
    check(len(OUTCOMES)==6 and set(d.cohort)==set(COHORTS) and set(d.outcome)==set(OUTCOMES),
          'Cohorts or outcomes')
    check(d.sites.gt(0).all() and d.tier.between(1,7).all() and d.positive_controls.between(0,20).all()
          and d.rpob.isin([0,1]).all() and d.observed.isin([0,1]).all()
          and set(d.source)=={'repair','original'},'Invalid frequency cells')
    d['cases'] = d.sites * d.observed
    freq = read(INPUT/'matched_counts.tsv')
    ref = freq[freq.selection.isin(COHORTS)].copy()
    check(len(ref)>0, 'Primary frequencies missing')
    test = d.groupby(['cohort','outcome','positive_controls'])[['sites','cases']].sum().reset_index()
    test.columns = ref.columns
    pd.testing.assert_frame_equal(test, ref.sort_values(list(ref.columns[:3])).reset_index(drop=True))
    coverage = json.loads((ROOT/'provenance/ATLAS_COHORT_COVERAGE_REPORTED.json').read_text())['cohorts']
    tiers = read(next(T.glob('Table_S2_*')))
    summaries, influence, checks = [], [], []
    for co in COHORTS:
        frame = d[d.cohort.eq(co)]
        for row in tiers[(tiers.cohort==co)&(tiers.classification=='public_mask')].itertuples():
            counted = frame[frame.tier==int(row.category[0])].groupby('outcome').sites.sum()
            check(all(counted.get(o,0)==row.sites for o in OUTCOMES), 'Tier count')
        for s in ('full','original','repair','identity'):
            v = frame if s=='full' else frame[frame.tier<=3] if s=='identity' else frame[frame.source==s]
            for o in OUTCOMES:
                group = v[v.outcome==o]
                values = stats(group)
                n,y,e,r,p = values
                if s in ('original','repair'):
                    k = 'original_preferred_annotated' if s=='original' else 'annotated_target_coverage'
                    item = coverage[co]['sources'][k]
                    check(n==item['rows'],'Source size')
                    field = {INTERFACE:'interface_8',METAL:'metal_8','interface_contact_5a':'interface_5'}.get(o)
                    if field:
                        check(y==item[field], 'Source observations')
                if s!='full':
                    rec = dict(cohort=co, subset=s, outcome=o, sites=n, observed=y, expected=e, ratio=r)
                    if s!='repair':
                        agg = g[(g.cohort==co)&(g.subset==s)&(g.outcome==o)]
                        rec.update(exact_p=p, **bootstrap(agg, co, o, values))
                        checks.append(rec)
                    summaries.append(rec)
                if o==INTERFACE and co=='Public ALE':
                    m = group[group.rpob==1]
                    a,b,c,_,_ = stats(m)
                    n0,y0,e0,r0,_ = stats(group[group.rpob==0])
                    check((n-a,y-b,round(e-c,2))==(n0,y0,e0), 'RpoB partition')
                    rec = dict(subset=s,sites=n,observed=y,expected=e,ratio=r,
                               RpoB_sites=a,RpoB_observed=b,RpoB_expected=c,
                               RpoB_excess=b-c,share_of_excess=(b-c)/(y-e) if a and y!=e else np.nan,
                               remaining_sites=n0,remaining_observed=y0,remaining_expected=e0,remaining_ratio=r0)
                    if s in ('original','identity'):
                        other = bootstrap(agg[agg.rpob==0],co,o,(n0,y0,e0))
                        rec.update({'remaining_'+k:v for k,v in other.items()})
                    influence.append(rec)
    # Report the original six/42, the follow-up family of 24, and pooled 66 exploratory tests.
    previous = list(results(INPUT/'matched_counts.tsv'))
    prior = [r for r in previous if r[0] not in COHORTS]
    check(len(prior)==42 and len(checks)==24 and len(summaries)==36,'Unexpected family size')
    for i in range(0,24,6):
        group = checks[i:i+6]
        check(len({(r['cohort'],r['subset']) for r in group})==1,'Mixed family')
        for r,q in zip(group,adjusted([x['exact_p'] for x in group])):
            r['q_six']=q
    pnew = [x['exact_p'] for x in checks]
    pprev = [x[-2] for x in prior]
    pooled = adjusted(pprev+pnew)
    for r,q,z in zip(checks,adjusted(pnew),pooled[42:]):
        r.update(q_24=q,q_66=z)
    old = pd.DataFrame(prior,columns=['selection','outcome','sites','observed','expected','ratio','exact_p','q_six'])
    old['q_42']=adjusted(pprev)
    old['q_66']=pooled[:42]
    focus = pd.DataFrame(summaries)
    ref4 = read(next(T.glob('Table_S4_*')))
    ref5 = read(next(T.glob('Table_S5_*')))
    comparison=[]
    for name in ['Public ALE','Exact SIFTS','Excluding RpoB','Exact SIFTS without RpoB']:
        x = pd.concat([ref4,ref5]).query('selection == @name and outcome == @INTERFACE').iloc[0]
        qpool = old[(old.selection==name)&(old.outcome==INTERFACE)].q_66
        comparison.append(dict(selection=name, sites=x.sites, observed=x.observed,expected=x.expected,
                               ratio=x.enrichment_ratio, protein_low=x.protein_low,protein_high=x.protein_high,
                               exact_p=x.exact_p,q_six=x.bh_q_six,q_42=x.bh_q_all_42_sensitivity_tests,
                               q_66=qpool.iloc[0] if len(qpool) else np.nan))
    control=[]
    for co,group in read(INPUT/'focus_reuse.tsv').groupby('cohort'):
        n = int(group.distinct_positions.sum())
        once = int(group.loc[group.uses==1,'distinct_positions'].sum())
        uses = int(group.uses @ group.distinct_positions)
        check(uses==20*coverage[co]['sites'] and 0<once<=n<=uses, 'Reuse counts')
        control.append(dict(cohort=co,slots=uses,distinct_positions=n,used_once=once,
                            reused_positions=n-once,slots_beyond_first=uses-n,max_uses=group.uses.max()))
    partners = read(INPUT/'focus_partners.tsv')
    part=[]
    for co in COHORTS:
        for scope in ['all','RpoB','other']:
            v = partners[partners.cohort==co]
            if scope!='all':
                v=v[v.rpob==int(scope=='RpoB')]
            pic = v.groupby(['sample','nearest_partner'])['count'].sum()
            part0=[]
            for kind in ('amino_acid','nucleotide','unclassified'):
                y = int(pic.get(('observed',kind),0))
                m = int(pic.get(('controls',kind),0))
                part0.append(dict(cohort=co,scope=scope,partner=kind,observed=y,
                                  positive_control_slots=m,expected=m/20,excess=y-m/20))
            sub=d[(d.cohort==co)&(d.outcome==INTERFACE)]
            if scope!='all':
                sub=sub[sub.rpob==int(scope=='RpoB')]
            n,y,e,_,_=stats(sub)
            check(sum(x['observed'] for x in part0)==y and sum(x['positive_control_slots'] for x in part0)==round(e*20)
                  and pic.loc['observed'].sum()==n and pic.loc['controls'].sum()==n*20, 'Nearest partner partition')
            part.extend(part0)
    return {'S4_eligible_pool_diagnostics':pool_diagnostics(d),
            'S2_control_reuse':pd.DataFrame(control),'S4_nearest_partners':pd.DataFrame(part),
            'S5_assembly_and_matching':focus,'S5_RpoB_by_subset':pd.DataFrame(influence),
            'S5_interface_summary':pd.DataFrame(comparison),'S5_exploratory_adjustment':old}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out',type=Path,required=True)
    opt=parser.parse_args()
    outputs=analyze()
    opt.out.mkdir(parents=True,exist_ok=False)
    for name,table in outputs.items():
        dest=opt.out/(name+'.tsv')
        table.to_csv(dest,sep='\t',index=False,na_rep='NA',float_format='%.12g',lineterminator='\n')
        frozen = T/'support'/dest.name
        if not frozen.exists() or dest.read_bytes()!=frozen.read_bytes():
            raise ValueError('Check generated table against frozen file: '+dest.name)
    print('[PASS] Assembly sources, identity matches, control reuse, pool diagnostics, nearest partners, RpoB influence')
    print('[PASS] 24 additional tests, 66 pooled exploratory adjustments and 26 grouped intervals')


if __name__=='__main__':
    main()
