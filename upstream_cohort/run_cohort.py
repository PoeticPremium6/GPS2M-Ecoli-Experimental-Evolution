#!/usr/bin/env python3
"""Rebuild the public ALE record-inclusion tiers from frozen evidence tables."""
import argparse
import csv
import hashlib
import json
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parent
COUNTS = {'primary_candidate': 3228, 'extended_sensitivity_candidate': 1208, 'held_historical_or_unresolved': 2956}
COLUMNS = ['source_record_id', 'cohort', 'historical_gps2m_names_json',
           'binhuan_experiment_candidate', 'binhuan_condition_candidate',
           'binhuan_group_candidate', 'strict_aledb_ids_json', 'analysis_tier',
           'evidence_reason', 'source_group_interpretation_warning']

def read(path):
    with path.open(encoding='utf-8', newline='') as stream:
        return list(csv.DictReader(stream, delimiter='\t'))

def digest(path):
    h = hashlib.sha256()
    with path.open('rb') as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()

def verify_inputs():
    entries = json.loads((ROOT / 'SHA256.json').read_text(encoding='utf-8'))
    for name, value in entries.items():
        path = ROOT / name
        if not path.is_file() or digest(path) != value:
            raise ValueError('Missing or changed input: ' + name)
    print('PASS: {} files match their SHA-256 fingerprints'.format(len(entries)), flush=True)

def classify(records, links, experiments):
    if (len(records), len(links), len(experiments)) != (7392, 5249, 55):
        raise ValueError('Unexpected evidence table sizes')
    by_exp = {r['gps2m_historical_experiment']: r for r in experiments}
    by_link = {(r['source_record_id'], r['gps2m_experiment']): r for r in links}
    if len(by_exp) != 55 or len(by_link) != 5249:
        raise ValueError('Duplicate experiment or experiment-link keys')
    output = []
    for r in records:
        rid = r['source_record_id']
        names = json.loads(r['historical_gps2m_names_json'])
        policy = r['analysis_condition_policy']
        tier, reason = 'held_historical_or_unresolved', policy
        source_name, condition, group, ids = '', '', '', []
        if len(names) == 1:
            name = names[0]
            annotation = by_exp[name]
            link = by_link[(rid, name)]
            source_name = annotation['binhuan_primary_experiment']
            pairs = json.loads(annotation['binhuan_condition_pairs_json'])
            ids = json.loads(link['strict_aledb_ids_json'])
            if policy == 'direct_primary_evidence':
                if len(ids) != 1 or len(pairs) != 1 or annotation['annotation_status'] != 'direct_binhuan_annotation':
                    raise ValueError('Inconsistent primary inclusion evidence for ' + rid)
                tier, reason = 'primary_candidate', 'direct_binhuan_and_unique_strict_aledb'
                condition, group = pairs[0]
            elif policy == 'hold_provisional_binhuan_alias' and name == 'TOL propanediol':
                if ids != [208] or len(pairs) != 1 or source_name != 'TOL_1,2-propanediol':
                    raise ValueError('Inconsistent alias evidence for ' + rid)
                tier, reason = 'extended_sensitivity_candidate', 'provisional_name_alias_strict_aledb'
                condition, group = pairs[0]
        output.append({
            'source_record_id': rid,
            'cohort': r['cohort'],
            'historical_gps2m_names_json': json.dumps(names),
            'binhuan_experiment_candidate': source_name,
            'binhuan_condition_candidate': condition,
            'binhuan_group_candidate': group,
            'strict_aledb_ids_json': json.dumps(ids),
            'analysis_tier': tier,
            'evidence_reason': reason,
            'source_group_interpretation_warning': 'chemical_tolerance_grouped_as_osmotic' if group == 'Osmotic_stress' and any(n.startswith('TOL ') for n in names) else '',
        })
    if Counter(r['analysis_tier'] for r in output) != COUNTS or len({r['source_record_id'] for r in output}) != 7392:
        raise ValueError('Unexpected inclusion-tier counts or duplicate source records')
    return output

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True, help='New output TSV outside this package')
    args = parser.parse_args()
    dest = args.output.resolve()
    if dest.exists() or dest == ROOT or ROOT in dest.parents:
        parser.error('Choose a new output file outside the package')
    verify_inputs()
    actual = classify(read(ROOT/'inputs/record_policy.tsv'), read(ROOT/'inputs/experiment_links.tsv'), read(ROOT/'inputs/experiment_conditions.tsv'))
    reference = read(ROOT/'reference/public_ale_tiers.tsv')
    if actual != reference:
        raise ValueError('Rebuilt records differ from the archived reference')
    dest.parent.mkdir(parents=True, exist_ok=True)
    with dest.open('x', encoding='utf-8', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=COLUMNS, delimiter='\t')
        writer.writeheader()
        writer.writerows(actual)
    print('PASS: all 7,392 records match the archived inclusion evidence', flush=True)
    for name, n in COUNTS.items():
        print('{}: {}'.format(name, n), flush=True)
    print('Output: ' + str(dest), flush=True)

if __name__ == '__main__':
    main()
