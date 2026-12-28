#!/usr/bin/env python3
"""Recover sodium labels in the frozen atlas using original shard evidence."""
import argparse
import csv
import gzip
import hashlib
import io
import itertools
import json
import math
from collections import Counter
from pathlib import Path

csv.field_size_limit(100000000)
FILES = {
    'stage8f1_residue_interface_universe.tsv.gz': ('58538b92f465913a5d9bfd682a7c2c2a4549fd240b071d30d0661385e0e80198', 226786, 20062),
    'stage8f1_mutation_interface_features.tsv.gz': ('e22ec83c2b1aedcd219f891872d94dc9cc2c9510c1e6eceb8540b907632d3538', 6330, 570),
}
LABEL = 'nearest_any_metal_element'
DIST = 'mutation_to_any_metal_distance_a'
KEYS = ('pdb_id', 'selected_chain_id', 'pdb_residue_number', 'insertion_code')

def sha(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda: f.read(1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()

def finite(value):
    try:
        return math.isfinite(float(value))
    except (ValueError, TypeError):
        return False

def key(row):
    insertion = str(row.get('insertion_code', '')).strip()
    if insertion.lower() in ('', '?', '.', 'nan', 'none'):
        insertion = ''
    return (str(row['pdb_id']).strip().upper(), str(row['selected_chain_id']).strip(),
            int(float(row['pdb_residue_number'])), insertion)

def read_rows(path):
    with gzip.open(path, 'rt', encoding='utf-8', newline='') as f:
        yield from csv.DictReader(f, delimiter='\t')

def targets_from_rows(rows):
    targets = {}
    count = 0
    for row in rows:
        count += 1
        if not row[LABEL].strip() and finite(row[DIST]):
            k = key(row)
            if k in targets:
                raise ValueError('Duplicate affected residue key')
            targets[k] = float(row[DIST])
    return targets, count

def collect_evidence(targets, shards):
    observed = {}
    matched_rows = 0
    pdbs = {k[0] for k in targets}
    required = set(KEYS) | {LABEL, DIST}
    for i, path in enumerate(shards, 1):
        with gzip.open(path, 'rt', encoding='utf-8', newline='') as f:
            reader = csv.DictReader(f, delimiter='\t')
            if not reader.fieldnames or not required.issubset(reader.fieldnames):
                raise ValueError('Shard lacks required columns: ' + str(path))
            for row in reader:
                if str(row['pdb_id']).strip().upper() not in pdbs:
                    continue
                try:
                    k = key(row)
                except (KeyError, TypeError, ValueError):
                    continue
                if k not in targets or not finite(row[DIST]):
                    continue
                if math.isclose(float(row[DIST]), targets[k], rel_tol=1e-6, abs_tol=1e-6):
                    observed.setdefault(k, set()).add(row[LABEL].strip())
                    matched_rows += 1
        if i % 20 == 0:
            print('  Checked {} of {} shards'.format(i, len(shards)), flush=True)
    categories = Counter()
    for k in targets:
        labels = observed.get(k, set())
        if not labels: categories['no_matching_shard_row'] += 1
        elif labels == {'NA'}: categories['sodium_NA_only'] += 1
        elif labels == {''}: categories['blank_only'] += 1
        else: categories['other_or_conflicting_labels'] += 1
    return categories, matched_rows

def repair_row(row, targets):
    result = dict(row)
    if not row[LABEL].strip() and finite(row[DIST]):
        k = key(row)
        if k not in targets or not math.isclose(float(row[DIST]), targets[k], rel_tol=1e-6, abs_tol=1e-6):
            raise ValueError('Affected row is not supported by the verified residue evidence')
        result[LABEL] = 'NA'
    return result

def write_corrected(source, destination, targets):
    written = changed = 0
    with gzip.open(source, 'rt', encoding='utf-8', newline='') as src, destination.open('xb') as raw:
        reader = csv.DictReader(src, delimiter='\t')
        if not reader.fieldnames or not (set(KEYS) | {LABEL, DIST}).issubset(reader.fieldnames):
            raise ValueError('Source lacks required columns: ' + str(source))
        with gzip.GzipFile(filename='', mode='wb', fileobj=raw, mtime=0) as compressed:
            with io.TextIOWrapper(compressed, encoding='utf-8', newline='') as stream:
                writer = csv.DictWriter(stream, fieldnames=reader.fieldnames, delimiter='\t', lineterminator='\n')
                writer.writeheader()
                for row in reader:
                    corrected = repair_row(row, targets)
                    changed += int(corrected[LABEL] != row[LABEL])
                    writer.writerow(corrected)
                    written += 1
    return written, changed

def verify_corrected(source, destination, targets):
    count = changed = 0
    for original, corrected in itertools.zip_longest(read_rows(source), read_rows(destination)):
        if original is None or corrected is None:
            raise ValueError('Row counts differ after writing')
        expected = repair_row(original, targets)
        if expected != corrected:
            raise ValueError('A corrected row differs outside the verified label repair')
        changed += int(original[LABEL] != corrected[LABEL])
        count += 1
    return count, changed

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--atlas-root', required=True, type=Path, help='experimental_assembly_atlas directory containing frozen outputs and original shards')
    parser.add_argument('--output', required=True, type=Path, help='New directory outside atlas root for corrected copies')
    args = parser.parse_args()
    root = args.atlas_root.resolve(); out = args.output.resolve()
    if not root.is_dir(): parser.error('Atlas root does not exist')
    if out.exists() or out == root or root in out.parents: parser.error('Choose a new output directory outside atlas root')
    frozen = root / '20260730T190758Z_stage8f1r/outputs'
    for name, (digest, _, _) in FILES.items():
        source = frozen / name
        if not source.is_file() or sha(source) != digest:
            raise ValueError('Missing or changed frozen input: ' + str(source))
    residue = frozen / 'stage8f1_residue_interface_universe.tsv.gz'
    targets, count = targets_from_rows(read_rows(residue))
    if count != FILES[residue.name][1] or len(targets) != FILES[residue.name][2]:
        raise ValueError('Frozen residue counts differ from the audited snapshot')
    shards = sorted(root.rglob('residue_interface_universe.tsv.gz'))
    if not shards: raise ValueError('No original shard outputs found')
    print('Checking {} affected residues against {} original shards'.format(len(targets), len(shards)), flush=True)
    categories, matched_rows = collect_evidence(targets, shards)
    if categories != Counter({'sodium_NA_only': len(targets)}):
        raise ValueError('Original shards do not uniquely support sodium for every affected row: ' + str(dict(categories)))
    print('PASS: All affected residues match sodium in the original shard evidence', flush=True)
    out.mkdir(parents=True, exist_ok=False)
    results = {}
    for name, (_, expected_rows, expected_changes) in FILES.items():
        source, destination = frozen / name, out / name
        written, changed = write_corrected(source, destination, targets)
        checked = verify_corrected(source, destination, targets)
        if (written, changed) != (expected_rows, expected_changes) or checked != (written, changed):
            raise ValueError('Unexpected repair counts for ' + name)
        results[name] = {'rows': written, 'labels_repaired': changed, 'sha256': sha(destination)}
        print('PASS: {} | {} rows | {} labels restored; all other fields unchanged'.format(name, written, changed), flush=True)
    report = {'scope':'Frozen atlas sodium-label repair; corrected copies only', 'shard_files_checked':len(shards),
              'matching_shard_rows':matched_rows, 'evidence_categories':dict(categories), 'files':results,
              'original_files_modified':False, 'numerical_fields_modified':False}
    (out / 'repair_report.json').write_text(json.dumps(report,indent=2,sort_keys=True)+'\n',encoding='utf-8')
    print('Corrected copies: '+str(out),flush=True)

if __name__ == '__main__':
    main()
