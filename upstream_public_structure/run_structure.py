#!/usr/bin/env python3
"""Rebuild public-mask matched controls and compare six structural outcomes."""
import argparse
import hashlib
import json
from pathlib import Path
import numpy as np
import pandas as pd
import matching

ROOT = Path(__file__).resolve().parent
OUTCOMES = ['interface_contact_5a', 'transition_metal_near_8a',
            'metal_adjacent_interface_8a', 'metal_adjacent_interface_10a',
            'direct_transition_contact_3a', 'interface_near_8a']
SEED = 20261121
DRAWS = 20000

def verify_inputs():
    hashes = json.loads((ROOT / 'SHA256.json').read_text(encoding='utf-8'))
    for name, expected in hashes.items():
        path = ROOT / name
        if not path.is_file():
            raise ValueError('Missing file: ' + name)
        h = hashlib.sha256()
        with path.open('rb') as f:
            for block in iter(lambda: f.read(1024 * 1024), b''):
                h.update(block)
        if h.hexdigest() != expected:
            raise ValueError('Changed file: ' + name)
    print('PASS: {} files match SHA-256'.format(len(hashes)), flush=True)

def montecarlo(probabilities, observed, seed):
    rng = np.random.default_rng(seed)
    expected = float(probabilities.sum())
    extreme = 0
    for start in range(0, DRAWS, 500):
        n = min(500, DRAWS - start)
        counts = (rng.random((n, len(probabilities))) < probabilities).sum(axis=1)
        extreme += int(np.sum(abs(counts - expected) >= abs(observed - expected) - 1e-12))
    return (extreme + 1) / (DRAWS + 1)

def compute(cases, residue, groups):
    if cases['mutation_id'].duplicated().any():
        raise ValueError('Duplicate case IDs')
    index = cases.set_index('mutation_id', drop=False)
    results = []
    for cohort in ('primary_candidate', 'extended_sensitivity_candidate', 'LTEE'):
        ids = sorted(set(groups.loc[groups.cohort == cohort, 'mutation_id']))
        if len(ids) != {'primary_candidate':553,'extended_sensitivity_candidate':135,'LTEE':1359}[cohort] or not set(ids) <= set(index.index):
            raise ValueError('Cohort membership mismatch: ' + cohort)
        subset = index.loc[ids].copy()
        controls, qc = matching.build_matched_controls(subset, residue)
        lookup = {str(sid): group for sid, group in controls.groupby('stratum_id')}
        if set(lookup) != set(ids) or not qc['selected_control_count'].ge(5).all():
            raise ValueError('Missing controls: ' + cohort)
        print('{}: {} cases, {} controls'.format(cohort, len(subset), len(controls)), flush=True)
        for outcome in OUTCOMES:
            observed, probabilities = [], []
            for _, case in subset.iterrows():
                y = pd.to_numeric(pd.Series([case[outcome]]), errors='coerce').iloc[0]
                p = pd.to_numeric(lookup[str(case['mutation_id'])][outcome], errors='coerce').dropna()
                if not np.isfinite(y) or y not in (0,1) or len(p) < 5 or not p.isin([0,1]).all():
                    raise ValueError('Invalid case or control outcome')
                observed.append(float(y)); probabilities.append(float(p.mean()))
            n = int(sum(observed)); expectation = sum(probabilities)
            seed = SEED + int(hashlib.sha256(('mask|' + cohort + '|' + outcome).encode()).hexdigest()[:8],16)
            p = montecarlo(np.asarray(probabilities), n, seed)
            results.append({'cohort':cohort,'outcome':outcome,'n_sites':len(ids),'observed':n,
                            'expected_public_mask':expectation,'enrichment_public_mask':n / expectation if expectation else np.nan,
                            'conditional_p_public_mask':p})
    for cohort in sorted(set(r['cohort'] for r in results)):
        ranked=sorted((r for r in results if r['cohort']==cohort),key=lambda r:r['conditional_p_public_mask'])
        minimum=1.0
        for i in range(len(ranked),0,-1):
            r=ranked[i-1]; minimum=min(minimum,r['conditional_p_public_mask']*len(ranked)/i)
            r['q_public_mask_six_tests']=minimum
    return pd.DataFrame(results)

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True, help='New output TSV outside the package')
    args=parser.parse_args(); out=args.output.resolve()
    if out.exists() or out==ROOT or ROOT in out.parents:
        parser.error('Choose a new output file outside the package')
    verify_inputs()
    cases=pd.read_csv(ROOT/'inputs/public_cases.tsv.gz',sep='\t',keep_default_na=False)
    residue=pd.read_csv(ROOT/'inputs/public_residue_universe.tsv.gz',sep='\t',keep_default_na=False)
    groups=pd.read_csv(ROOT/'inputs/cohorts.tsv',sep='\t',keep_default_na=False)
    result=compute(cases,residue,groups)
    ref=pd.read_csv(ROOT/'reference/public_mask_results.tsv',sep='\t')
    got=result.sort_values(['cohort','outcome']).reset_index(drop=True)
    ref=ref.sort_values(['cohort','outcome']).reset_index(drop=True)
    if len(got)!=18 or len(ref)!=18 or not got[['cohort','outcome']].equals(ref[['cohort','outcome']]):
        raise ValueError('Reference result keys differ')
    for col in ('n_sites','observed','expected_public_mask','enrichment_public_mask','conditional_p_public_mask','q_public_mask_six_tests'):
        if not np.allclose(got[col],ref[col],rtol=1e-7,atol=1e-8,equal_nan=False):
            raise ValueError('Reference result mismatch in '+col)
    out.parent.mkdir(parents=True,exist_ok=True)
    result.to_csv(out,sep='\t',index=False)
    print('PASS: all 18 cohort/outcome results match the archived public-mask replay',flush=True)
    print('Output: '+str(out),flush=True)

if __name__=='__main__':main()
