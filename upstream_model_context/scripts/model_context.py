#!/usr/bin/env python3
"""GPS2M Stage 8H: numerical robustness of BioB knockout and guanine-context audit.

Frozen iML1515 and five documented media; modifies models only in transient
COBRA contexts. Does not simulate missense alleles, metal pools, or ROS.
"""
import csv
import hashlib
import json
import math
import os
import time
from datetime import datetime, timezone
from pathlib import Path

import cobra
from cobra.flux_analysis import flux_variability_analysis, pfba

ROOT = Path(__file__).resolve().parents[1]
MODEL = ROOT / 'inputs/iML1515.json'
MEDIA = ROOT / 'inputs/gem_condition_matrix.tsv'
OUT = Path(os.environ['GPS2M_STAGE8H_OUT']).resolve()
PRIOR_8G = ROOT / 'inputs/stage8g'
EXPECTED_MODEL_SHA = 'b0f9199f048779bb08a14dfa6c09ec56d35b8750d2f99681980d0f098355fbf5'
EXPECTED_MEDIA_SHA = '411ed4bce97aa09416123b48e8e4dd7312a92810c321b25607eef393384635bb'
EXCHANGES = {
    'glucose_uptake': 'EX_glc__D_e',
    'oxygen_uptake': 'EX_o2_e',
    'nitrate_uptake': 'EX_no3_e',
    'formate_uptake': 'EX_for_e',
}
TOLERANCES = (1e-7, 1e-8, 1e-9)
GUANINE_UPTAKE_CAPS = (0.0, 1.0, 10.0)


def log(message):
    print(datetime.now(timezone.utc).strftime('%H:%M:%S UTC'), message, flush=True)


def read(path):
    with path.open(encoding='utf-8', newline='') as stream:
        return list(csv.DictReader(stream, delimiter='\t'))


def save(name, records, columns):
    with (OUT / name).open('w', encoding='utf-8', newline='') as stream:
        writer = csv.DictWriter(stream, delimiter='\t', fieldnames=columns, extrasaction='raise')
        writer.writeheader()
        writer.writerows(records)


def hash_file(path):
    digest = hashlib.sha256()
    with path.open('rb') as stream:
        for block in iter(lambda: stream.read(1 << 20), b''):
            digest.update(block)
    return digest.hexdigest()


def apply_medium(model, row):
    for column, exchange in EXCHANGES.items():
        value = float(row[column])
        if not math.isfinite(value) or not 0 <= value < 100000:
            raise ValueError(f'Invalid medium {row["condition_id"]} {column}: {value}')
        model.reactions.get_by_id(exchange).lower_bound = -value


def solve(model):
    sol = model.optimize()
    return sol.status, float(sol.objective_value) if sol.status == 'optimal' else None


def fva(model, reaction_id, fraction):
    try:
        table = flux_variability_analysis(model, reaction_list=[reaction_id],
                                          fraction_of_optimum=fraction, processes=1)
        minimum = float(table.loc[reaction_id, 'minimum'])
        maximum = float(table.loc[reaction_id, 'maximum'])
        if not all(map(math.isfinite, (minimum, maximum))):
            raise ValueError('Non-finite FVA bounds')
        return minimum, maximum, 'ok'
    except Exception as err:
        return None, None, f'{type(err).__name__}: {err}'


def find_gene_id(rows, gene):
    matches = [r for r in rows if r.get('gene', '').casefold() == gene.casefold()]
    if len(matches) != 1:
        raise ValueError(f'Stage8G mapping expected one {gene}; got {len(matches)}')
    return matches[0]['model_gene_id']


def main():
    start = time.monotonic()
    OUT.mkdir(parents=True, exist_ok=True)
    log('1/4 Checking immutable sources and Stage 8G completion')
    for path, expected in ((MODEL, EXPECTED_MODEL_SHA), (MEDIA, EXPECTED_MEDIA_SHA)):
        observed = hash_file(path)
        if observed != expected:
            raise RuntimeError(f'Frozen input SHA mismatch: {path}: {observed}')
    prior_dir = PRIOR_8G
    prior_qc_path = prior_dir / 'qc.json'
    prior_mapping_path = prior_dir / 'structural_to_GEM_mapping.tsv'
    prior_qc = json.loads(prior_qc_path.read_text())
    if prior_qc.get('status') != 'PASS_FLUX_CONTEXT':
        raise RuntimeError(f'Stage8G is not a completed source: {prior_qc.get("status")}')
    mapping = read(prior_mapping_path)
    media = read(MEDIA)
    if len(media) != 5 or len({r['condition_id'] for r in media}) != 5:
        raise RuntimeError('Expected exactly five distinct frozen media conditions')
    source = cobra.io.load_json_model(str(MODEL))
    source.solver = 'glpk'
    biob_id = find_gene_id(mapping, 'bioB')
    guad_id = find_gene_id(mapping, 'guaD')
    for gene_id, reaction in ((biob_id, 'BTS5'), (guad_id, 'GUAD')):
        if reaction not in {r.id for r in source.genes.get_by_id(gene_id).reactions}:
            raise RuntimeError(f'Gene/reaction relationship changed: {gene_id}/{reaction}')
    default_tolerance = float(source.solver.configuration.tolerances.feasibility)
    log(f'  Five media, BioB={biob_id}, GuaD={guad_id}, GLPK default tol={default_tolerance:.2g}')

    log('2/4 BioB knockout and biosynthesis flux sensitivity to solver tolerances')
    biob_rows = []
    flux_rows = []
    for index, row in enumerate(media, 1):
        cid = row['condition_id']
        log(f'  [{index}/5] {cid}')
        with source:
            apply_medium(source, row)
            wt_status, wt_growth = solve(source)
            if wt_status != 'optimal' or wt_growth is None or wt_growth <= 0:
                raise RuntimeError(f'Invalid wild-type growth: {cid}/{wt_status}/{wt_growth}')
            for fraction in (1.0, 0.99):
                lower, upper, check = fva(source, 'BTS5', fraction)
                flux_rows.append({
                    'condition_id': cid, 'fraction_of_optimum': fraction,
                    'baseline_growth': wt_growth, 'reaction_id': 'BTS5',
                    'minimum_flux': lower, 'maximum_flux': upper,
                    'fva_status': check,
                })
            for tolerance in TOLERANCES:
                try:
                    source.solver.configuration.tolerances.feasibility = tolerance
                except Exception as exc:
                    biob_rows.append({
                        'condition_id': cid, 'solver_feasibility_tolerance': tolerance,
                        'perturbation': 'tolerance_setting', 'baseline_status': 'not_run',
                        'baseline_growth': None, 'KO_status': 'unsupported',
                        'KO_growth': None, 'KO_growth_fraction': None,
                        'solver_note': f'{type(exc).__name__}: {exc}',
                    })
                    continue
                try:
                    base_status, base_growth = solve(source)
                    for perturbation in ('whole_gene_KO', 'BTS5_reaction_KO'):
                        with source:
                            if perturbation == 'whole_gene_KO':
                                source.genes.get_by_id(biob_id).knock_out()
                            else:
                                source.reactions.get_by_id('BTS5').knock_out()
                            ko_status, ko_growth = solve(source)
                        biob_rows.append({
                            'condition_id': cid,
                            'solver_feasibility_tolerance': tolerance,
                            'perturbation': perturbation, 'baseline_status': base_status,
                            'baseline_growth': base_growth, 'KO_status': ko_status,
                            'KO_growth': ko_growth,
                            'KO_growth_fraction': (
                                ko_growth / base_growth if ko_growth is not None and
                                base_growth is not None and base_growth > 0 else None
                            ),
                            'solver_note': '',
                        })
                    summarized = biob_rows[-2:]
                    log(f'       tol={tolerance:.0e} ' + ', '.join(
                        f'{r["perturbation"]}:{r["KO_status"]}/{r["KO_growth"]}'
                        for r in summarized))
                finally:
                    source.solver.configuration.tolerances.feasibility = default_tolerance
    save('biob_tolerance_sensitivity.tsv', biob_rows,
         ['condition_id', 'solver_feasibility_tolerance', 'perturbation',
          'baseline_status', 'baseline_growth', 'KO_status', 'KO_growth',
          'KO_growth_fraction', 'solver_note'])
    save('biob_bts5_near_optimal_fva.tsv', flux_rows,
         ['condition_id', 'fraction_of_optimum', 'baseline_growth',
          'reaction_id', 'minimum_flux', 'maximum_flux', 'fva_status'])

    log('3/4 GuaD under controlled guanine-exchange availability (not forced uptake)')
    guad_rows = []
    gua_exchange = 'EX_gua_e' if 'EX_gua_e' in source.reactions else None
    if gua_exchange is None:
        log('  EX_gua_e absent from this model; record skipped, no assumed alias')
    else:
        for index, row in enumerate(media, 1):
            cid = row['condition_id']
            for maximum_uptake in GUANINE_UPTAKE_CAPS:
                with source:
                    apply_medium(source, row)
                    ex = source.reactions.get_by_id(gua_exchange)
                    original_lb = ex.lower_bound
                    # Supplying guanine makes uptake possible; does NOT force uptake.
                    ex.lower_bound = -maximum_uptake
                    base_status, base_growth = solve(source)
                    if base_status != 'optimal':
                        raise RuntimeError(f'Guanine challenge WT failure: {cid}/{maximum_uptake}')
                    fmin, fmax, fstatus = fva(source, 'GUAD', 0.99)
                    try:
                        representative = pfba(source)
                        uptake = float(representative.fluxes[gua_exchange]) if representative.status == 'optimal' else None
                        flux = float(representative.fluxes['GUAD']) if representative.status == 'optimal' else None
                        pstatus = representative.status
                    except Exception as exc:
                        uptake, flux, pstatus = None, None, f'failed:{exc}'
                    with source:
                        source.genes.get_by_id(guad_id).knock_out()
                        ko_status, ko_growth = solve(source)
                    guad_rows.append({
                        'condition_id': cid, 'guanine_uptake_limit': maximum_uptake,
                        'prior_guanine_exchange_lower_bound': original_lb,
                        'new_guanine_exchange_lower_bound': ex.lower_bound,
                        'baseline_status': base_status, 'baseline_growth': base_growth,
                        'GUAD_FVA99_min': fmin, 'GUAD_FVA99_max': fmax,
                        'FVA_status': fstatus, 'pFBA_status': pstatus,
                        'pFBA_guanine_exchange_flux': uptake, 'pFBA_GUAD_flux': flux,
                        'GUAD_geneKO_status': ko_status,
                        'GUAD_geneKO_growth': ko_growth,
                        'GUAD_geneKO_growth_loss_fraction': (
                            1 - ko_growth / base_growth if ko_growth is not None and
                            base_growth is not None and base_growth > 0 else None
                        ),
                    })
                log(f'  [{index}/5] {cid} guanine uptake cap={maximum_uptake:g}: '
                    f'WT={base_growth:.7g}, KO={ko_growth}, '
                    f'GUAD FVA99=[{fmin},{fmax}]')
    save('guad_guanine_context.tsv', guad_rows,
         ['condition_id', 'guanine_uptake_limit',
          'prior_guanine_exchange_lower_bound', 'new_guanine_exchange_lower_bound',
          'baseline_status', 'baseline_growth', 'GUAD_FVA99_min',
          'GUAD_FVA99_max', 'FVA_status', 'pFBA_status',
          'pFBA_guanine_exchange_flux', 'pFBA_GUAD_flux',
          'GUAD_geneKO_status', 'GUAD_geneKO_growth',
          'GUAD_geneKO_growth_loss_fraction'])

    log('4/4 Writing immutable provenance and interpretation guardrails')
    reviewed = [r for r in biob_rows
                if r['perturbation'] == 'whole_gene_KO' and
                r['KO_status'] == 'optimal' and r['KO_growth'] is not None]
    by_condition = {}
    for r in reviewed:
        by_condition.setdefault(r['condition_id'], []).append(r)
    tol_sensitive = []
    for cid, group in by_condition.items():
        if len(group) < 2:
            continue
        growths = [float(r['KO_growth']) for r in group]
        baselines = [float(r['baseline_growth']) for r in group]
        if max(growths) - min(growths) > max(1e-8, 1e-4 * max(baselines)):
            tol_sensitive.append(cid)
    qc = {
        'status': 'PASS_NUMERICAL_CONTEXT_AUDIT',
        'conditions': len(media), 'biob_sensitivity_rows': len(biob_rows),
        'biob_fva_rows': len(flux_rows), 'guanine_context_rows': len(guad_rows),
        'guanine_exchange_exists': gua_exchange is not None,
        'biob_KO_tolerance_sensitive_conditions': tol_sensitive,
        'fva_errors': [r for r in flux_rows if r['fva_status'] != 'ok'],
        'guad_fva_errors': [r for r in guad_rows if r['FVA_status'] != 'ok'],
        'runtime_seconds': round(time.monotonic() - start, 1),
        'source_sha256': {
            'model': hash_file(MODEL), 'media': hash_file(MEDIA),
            'stage8g_qc': hash_file(prior_qc_path),
            'stage8g_structural_GEM_mapping': hash_file(prior_mapping_path),
            'script': hash_file(Path(__file__)),
        },
        'original_sources_modified': False,
        'mutation_specific_kinetics_modelled': False,
        'physical_metal_pools_modelled': False,
        'oxygen_radical_stress_modelled': False,
        'comments': [
            'BioB knockout outcome may depend on GLPK numerical tolerances, particularly at low growth.',
            'Guanine uptake availability is an exploratory substrate-capacity change, not a physiological medium measurement.',
            'No guanine uptake was forced; no genetic effect assigned to GuaD H82Q.',
            'No genotype-specific, metal-occupancy, or oxidative stress biology was calibrated.',
        ],
    }
    (OUT / 'qc.json').write_text(json.dumps(qc, indent=2) + '\n')
    log(f'STAGE 8H COMPLETE; tol-sensitive BioB conditions={tol_sensitive}; output={OUT}')


if __name__ == '__main__':
    main()
