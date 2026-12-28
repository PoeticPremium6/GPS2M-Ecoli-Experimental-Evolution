"""Rebuild descriptive Table S11. Reuse the published matching function unchanged."""
from pathlib import Path
import argparse
import csv
import hashlib
import io
import json
import re
from collections import defaultdict
import rematch

BASE = Path(__file__).resolve().parent
REF = BASE / 'inputs/rpob_evidence.json'
TABLE = BASE.parent / 'tables/Table_S11_RpoB_experimental_context.tsv'
FIELDS = ['reference_site','studied_substitutions','pdb_chain','within_interface_8A',
          'positive_controls_of_20','expected_interface','study_background','study_readout',
          'published_observation','data_accession','study_doi','study_location']
check = rematch.check

def observations(studies):
    by_site = defaultdict(list)
    links = set()
    for row in studies:
        site = row['site']
        check(re.fullmatch('[A-Z][1-9][0-9]*',site), 'Invalid reference site')
        for aa in row['alleles']:
            check(aa[:-1]==site and aa[-1] in 'ACDEFGHIKLMNPQRSTVWY' and aa[-1]!=aa[0],
                  'Reference or alternate residue mismatch')
            key = aa, row['doi']
            check(key not in links, 'Duplicate study and substitution')
            links.add(key)
        by_site[site].append(row)
    check(len(links)==6 and len({a for a,_ in links})==5 and len(by_site)==3,
          'Expected six study links, five substitutions, three sites')
    return by_site

def build():
    data = json.loads(REF.read_text(encoding='utf-8'))
    studies = observations(data['studies'])
    cases = {}
    for r in rematch.rows(BASE/'controls/sites.tsv'):
        if r['cohort']!='Public ALE' or r['protein']!=data['reference']:
            continue
        accession, pos, pdb, chain, *_ = r['site_key'].split('|')
        site = r['aa']+pos
        check(site not in cases and accession==data['reference'] and
              (pdb,chain)==(r['pdb'],r['chain']), 'Missing or duplicate structure key')
        cases[site]=(rematch.parse(r), r['site_key'])
    check(len(cases)==67 and set(studies)<=set(cases), 'Primary RpoB site set mismatch')
    chains={p.chain for p,_ in cases.values()}
    pool=defaultdict(list)
    for row in rematch.rows(BASE/'controls/pool.tsv'):
        if (row['pdb'],row['chain']) in chains:
            p=rematch.parse(row)
            pool[p.chain].append(p)
    key=rematch.OUTCOMES.index('interface_near_8a')
    out=io.StringIO(newline='')
    writer=csv.writer(out,delimiter='\t',lineterminator='\n')
    writer.writerow(FIELDS)
    obs=positive=selected_obs=selected_positive=0
    for site in sorted(cases,key=lambda s:int(s[1:])):
        case,identity=cases[site]
        _,controls,_=rematch.select(pool[case.chain],case,identity)
        check(len({v.key for v in controls})==20, 'Repeated controls within site')
        n=sum(v.flags[key] for v in controls)
        obs+=case.flags[key]
        positive+=n
        if site not in studies:
            continue
        selected_obs+=case.flags[key]
        selected_positive+=n
        items=studies[site]
        aa=sorted({v for z in items for v in z['alleles']})
        writer.writerow([site,', '.join(aa),' '.join(case.chain),case.flags[key],
                         n,format(n/20,'.2f')]+[' | '.join(z[k] for z in items)
                         for k in ('strain','assay','observation','accession','doi','locator')])
    check((obs,positive,selected_obs,selected_positive)==(36,407,2,15),
          'Unexpected observed or matched counts')
    info={'sites':len(studies),'unique_substitutions':5,'literature_reports':3,
          'selected_observed':selected_obs,'selected_expected':selected_positive/20,
          'all_RpoB_observed':obs,'all_RpoB_expected':positive/20,
          'scope':'Selected examples. No population estimate, new test, or raw expression reanalysis.'}
    return out.getvalue().encode('utf-8'),info

if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--out',type=Path)
    args=cli.parse_args()
    payload,report=build()
    check(payload==TABLE.read_bytes(), 'Table S11 differs')
    report['table_sha256']=hashlib.sha256(payload).hexdigest()
    if args.out:
        args.out.mkdir(parents=True,exist_ok=False)
        (args.out/TABLE.name).write_bytes(payload)
        (args.out/'summary.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
    print('[PASS] Five published substitutions at three RpoB positions. Two meet the interface criterion.')
    print('[PASS] At 67 RpoB positions, 36 observed and 20.35 expected. Table S11 matches.')
