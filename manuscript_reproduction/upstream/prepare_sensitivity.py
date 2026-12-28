"""Rebuild deidentified sensitivity inputs on a machine holding the private files.

No row identifiers, coordinates, sample information or workbook rows are exported.
Requires the archived assembly tables, per-site summary and the public or historical
workbook. See upstream/README.md.
"""
import argparse
from collections import Counter, defaultdict
from importlib.machinery import SourceFileLoader
from importlib.util import module_from_spec, spec_from_loader
from pathlib import Path
import sys
import pandas as pd
from audit_controls import LOCKED, SCRIPTS, OUTCOMES, choose, require, sha, residue_key
from check_atlas_coverage import category
from verify_s5 import SHA_PUBLIC, SHA_ARCHIVED

ROOT = Path(__file__).resolve().parents[1]
EFFECTS = '358bb8fa46c65d40e1dd843564512217c0874241eebff55fa9b4dad0f0b7f5ee'
WORKBOOK = SHA_ARCHIVED
ORIGINAL = 'original_preferred_annotated'
REPAIR = 'annotated_target_coverage'
AA = set('ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL MSE'.split())
NUC = set('DA DC DG DT A C G U'.split())


def load_preparation():
    path = ROOT / 'upstream/archived_source' / (Path(SCRIPTS).name + '.txt')
    require(sha(path) == LOCKED[SCRIPTS], 'Archived preparation changed')
    loader = SourceFileLoader('frozen_gps2m_preparation', str(path))
    module = module_from_spec(spec_from_loader(loader.name, loader))
    sys.modules[loader.name] = module
    loader.exec_module(module)
    return module


def workbook_mask(path, cases):
    # This independent check uses substitution keys, not individual sample assignments.
    fingerprint = sha(path)
    require(fingerprint in (SHA_ARCHIVED, SHA_PUBLIC), 'Workbook fingerprint mismatch')
    print('[SOURCE]', 'published Dataset S5' if fingerprint == SHA_PUBLIC else 'archived workbook', fingerprint, flush=True)
    df = pd.read_excel(path, sheet_name='DataS5A_ALE_mutations', header=1, dtype=str,
                       keep_default_na=False, engine='openpyxl')
    df.columns = df.columns.str.strip()
    require(len(df) == 45413 and df.DataPublished.eq('pub').sum() == 7392, 'Workbook totals')
    events = defaultdict(list)
    for locus, pos, ref, alt, flag in df[['Blattner Number', 'AA_residue', 'AA_orig',
                                         'AA_final', 'DataPublished']].itertuples(index=False):
        events[locus, pos, ref, alt].append(flag == 'pub')
    allowed = set()
    for r in cases.itertuples(index=False):
        if 'LTEE' in r.source_datasets.split(';'):
            allowed.add(r.mutation_id)
            continue
        require(r.source_datasets == 'ALE', 'Unknown source')
        flags = [v for aa in r.alternate_amino_acids.split(';')
                 for v in events[str(r.locus_tags), str(int(r.residue_position)),
                                 r.reference_amino_acid, aa]]
        require(len(flags) == r.mutation_event_count and flags, 'Ambiguous event count')
        if any(flags):
            allowed.add(r.mutation_id)
    return allowed


def partner(r):
    if not r.interface_near_8a:
        return 'outside'
    name = str(r.nearest_partner_residue_name)
    return 'amino_acid' if name in AA else 'nucleotide' if name in NUC else 'unclassified'


def prepare(args):
    require(not args.out.exists(), 'Choose a new output directory')
    require(sha(args.effects) == EFFECTS, 'Per-site file fingerprint mismatch')
    mod = load_preparation()
    tables = {}
    for key in ('mutation_interface_features.tsv.gz', 'residue_interface_universe.tsv.gz', 'pdb_qc.tsv'):
        name = 'stage8f1_' + key
        path = args.atlas / name
        require(sha(path) == next(h for k, h in LOCKED.items() if k.endswith('/' + name)), name)
        tables[key] = pd.read_csv(path, sep='\t', low_memory=False)
    features, universe, qc = tables.values()
    require(qc.pdb_id.is_unique and qc.status.value_counts().to_dict()==
            {'pass':662, 'pass_with_warning':3, 'fail':1}, 'Unexpected structure QC')
    require(set(features.loc[features.assembly_residue_mapped==1,'pdb_id'])==
            set(qc.loc[qc.status!='fail','pdb_id']), 'Figure S1C inventory')
    residues, _ = mod.prepare_residue_universe(universe)
    cases, _ = mod.prepare_mutations(features, residues, qc)
    require(len(cases) == 6296 and cases.mutation_id.is_unique, 'Prepared case set')
    allowed = workbook_mask(args.workbook, cases)
    require(len(allowed) == 2501, 'Public mask size')
    print('[PASS] Atlas, effects and public mask dimensions', flush=True)
    mask = mod.mark_mutated_residues(residues, cases[cases.mutation_id.isin(allowed)])
    pools = dict(tuple(mask[mask.is_adaptive_mutation.eq(0)].groupby('chain_id', sort=False)))
    sites = cases.set_index('mutation_id')
    effects = pd.read_csv(args.effects, sep='\t', usecols=['cohort', 'stratum_id', 'uniprot_accession',
                                                         'outcome', 'observed', 'expected'])
    require(len(effects) == 11472 and not effects.duplicated(['cohort','stratum_id','outcome']).any(),
            'Expected one row per cohort/site/outcome')
    counts, tiers, partners = Counter(), Counter(), Counter()
    bench = Counter()
    reuse = defaultdict(Counter)
    proteins = defaultdict(Counter)
    for (co, sid), frame in effects.groupby(['cohort','stratum_id'], sort=True):
        require(sid in allowed and set(frame.outcome) == set(OUTCOMES), 'Cohort join')
        r = sites.loc[sid]
        require(frame.uniprot_accession.eq(r.uniprot_accession).all(), 'Protein join')
        origin = category(r.assembly_source)
        require(origin in (ORIGINAL, REPAIR), 'Unexpected assembly label')
        source = 'original' if origin == ORIGINAL else 'repair'
        rpob = int(r.uniprot_accession == 'P0A8V2')
        tier, controls, eligible = choose(pools[r.chain_id], str(r.case_aa1), str(r.case_aa_class),
                                int(r.chain_position_decile), sid, with_pool=True)
        keys = [residue_key(c) for c in controls]
        require(len(set(keys)) == len(keys) == 20 and residue_key(r) not in keys, 'Controls')
        require(all(c.assembly_source == r.assembly_source for c in controls), 'Source mismatch')
        if tier <= 3:
            require(all(c.aa1 == r.case_aa1 for c in controls), 'Residue matching')
        tiers[co, tier] += 1
        reuse[co].update(keys)
        partners[co, rpob, 'observed', partner(r)] += 1
        partners.update((co, rpob, 'controls', partner(c)) for c in controls)
        require(len(eligible) >= 20 and eligible.assembly_source.eq(r.assembly_source).all(), 'Pool source')
        totals = eligible[OUTCOMES].sum()
        for e in frame.itertuples(index=False):
            k = sum(int(getattr(c, e.outcome)) for c in controls)
            y = int(r[e.outcome])
            require(y == e.observed and abs(k / 20 - e.expected) < 1e-12, 'Site effect mismatch')
            bench[co, rpob, e.outcome, len(eligible), int(totals[e.outcome]), k, y] += 1
            counts[co, source, tier, rpob, e.outcome, k, y] += 1
            for selection, keep in [('original', source == 'original'), ('identity', tier <= 3)]:
                if keep:
                    proteins[co, selection, e.outcome, rpob, r.uniprot_accession].update(
                        sites=1, observed=y, controls=k)
    reference = pd.read_csv(next((ROOT/'tables').glob('Table_S2_*')), sep='\t')
    expected = Counter({(v.cohort, int(v.category[0])): v.sites for v in reference.itertuples()
                        if v.classification == 'public_mask' and v.sites})
    require(tiers == expected, 'Tier totals disagree')
    freq = Counter((co,n) for co,used in reuse.items() for n in used.values())
    # Multiplicity of identical protein totals, with no protein identifiers.
    groups = Counter((c,s,o,b,v['sites'],v['observed'],v['controls'])
                     for (c,s,o,b,_),v in proteins.items())
    args.out.mkdir(parents=True)
    for name, header, data in [
        ('focus_pools','cohort rpob outcome eligible positive_in_pool positive_controls observed sites',bench),
        ('focus_counts','cohort source tier rpob outcome positive_controls observed sites',counts),
        ('focus_proteins','cohort subset outcome rpob sites observed positive_controls proteins',groups),
        ('focus_reuse','cohort uses distinct_positions',freq),
        ('focus_partners','cohort rpob sample nearest_partner count',partners)]:
        pd.DataFrame([(*k,n) for k,n in sorted(data.items())],columns=header.split()).to_csv(
            args.out/(name+'.tsv'), index=False, sep='\t', lineterminator='\n')
    print('[PASS] 11,472 site/outcome pairs, seven tier totals per cohort and 38,240 controls')
    print('[OUTPUT] Aggregate inputs only', args.out)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('atlas','effects','out'):
        parser.add_argument('--'+name, type=Path, required=True)
    parser.add_argument('--workbook', type=Path, required=True)
    prepare(parser.parse_args())
