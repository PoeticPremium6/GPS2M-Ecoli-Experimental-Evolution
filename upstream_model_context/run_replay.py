#!/usr/bin/env python3
"""Run and check the isolated GuaD/BioB model context analysis."""
import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
SPECS = {
    'guad_guanine_context.tsv': {
        'key': ('condition_id', 'guanine_uptake_limit'),
        'numeric': ('baseline_growth', 'GUAD_geneKO_growth', 'GUAD_FVA99_min', 'GUAD_FVA99_max'),
        'status': ('baseline_status', 'GUAD_geneKO_status', 'FVA_status', 'pFBA_status'),
    },
    'biob_tolerance_sensitivity.tsv': {
        'key': ('condition_id', 'solver_feasibility_tolerance', 'perturbation'),
        'numeric': ('baseline_growth', 'KO_growth', 'KO_growth_fraction'),
        'status': ('baseline_status', 'KO_status'),
    },
    'biob_bts5_near_optimal_fva.tsv': {
        'key': ('condition_id', 'fraction_of_optimum', 'reaction_id'),
        'numeric': ('baseline_growth', 'minimum_flux', 'maximum_flux'),
        'status': ('fva_status',),
    },
}

def sha256(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b''):
            h.update(chunk)
    return h.hexdigest()

def verify_inputs():
    manifest = json.loads((ROOT / 'SHA256.json').read_text(encoding='utf-8'))
    for name, expected in manifest.items():
        path = ROOT / name
        if not path.is_file() or sha256(path) != expected:
            raise ValueError('Missing or changed input/reference file: ' + name)
    print('PASS: {} inputs, scripts and reference files match SHA-256'.format(len(manifest)), flush=True)

def rows_by_key(path, keys):
    with path.open(encoding='utf-8', newline='') as stream:
        reader = csv.DictReader(stream, delimiter='\t')
        rows = {}
        for row in reader:
            key = tuple(row[name] for name in keys)
            if key in rows:
                raise ValueError('Duplicate key {} in {}'.format(key, path))
            rows[key] = row
    return rows

def compare_table(reference, actual, spec, atol=1e-8, rtol=1e-6):
    expected = rows_by_key(reference, spec['key'])
    observed = rows_by_key(actual, spec['key'])
    errors = []
    if set(expected) != set(observed):
        errors.append('{}: row keys differ (expected {}, observed {})'.format(
            reference.name, len(expected), len(observed)))
    for key in sorted(set(expected) & set(observed)):
        for col in spec['status']:
            if expected[key][col] != observed[key][col]:
                errors.append('{} {} {}: {} != {}'.format(reference.name, key, col, expected[key][col], observed[key][col]))
        for col in spec['numeric']:
            a, b = expected[key][col], observed[key][col]
            if not a and not b:
                continue
            try:
                x, y = float(a), float(b)
                match = math.isfinite(x) and math.isfinite(y) and math.isclose(x, y, abs_tol=atol, rel_tol=rtol)
            except (TypeError, ValueError):
                match = False
            if not match:
                errors.append('{} {} {}: {} != {}'.format(reference.name, key, col, a, b))
    return errors

def verify_results(output):
    qc = json.loads((output / 'qc.json').read_text(encoding='utf-8'))
    expected_qc = json.loads((ROOT / 'reference/qc.json').read_text(encoding='utf-8'))
    errors = []
    for field in ('status', 'conditions', 'biob_sensitivity_rows', 'biob_fva_rows', 'guanine_context_rows', 'guanine_exchange_exists', 'biob_KO_tolerance_sensitive_conditions'):
        if qc.get(field) != expected_qc.get(field):
            errors.append('QC field differs: {}'.format(field))
    for field in ('fva_errors', 'guad_fva_errors'):
        if qc.get(field):
            errors.append('QC reports {}: {}'.format(field, qc[field]))
    for name, spec in SPECS.items():
        errors.extend(compare_table(ROOT / 'reference' / name, output / name, spec))
    if errors:
        raise ValueError('Result comparison failed:\n' + '\n'.join(errors[:30]))
    print('PASS: GuaD growth/FVA and BioB growth/FVA and solver statuses match reference (rtol=1e-6, atol=1e-8).')
    print('PASS: BioB tolerance-sensitive conditions match the reference.')
    print('Note: pFBA flux values can be non-unique and are not compared.')

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True, help='New directory for output files')
    args = parser.parse_args()
    output = args.output.resolve()
    if output.exists():
        parser.error('Output path already exists; choose a new directory: {}'.format(output))
    if output == ROOT or ROOT in output.parents:
        parser.error('Choose an output path outside the source package')
    verify_inputs()
    env = os.environ.copy()
    env['GPS2M_STAGE8H_OUT'] = str(output)
    subprocess.run([sys.executable, '-u', str(ROOT / 'scripts/model_context.py')], env=env, check=True)
    verify_results(output)
    print('Results: ' + str(output))

if __name__ == '__main__':
    main()
