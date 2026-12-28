"""Generate a private review candidate of the control pools. Use only after input review."""
import csv, argparse
from pathlib import Path
import pandas as pd
from audit_controls import require, LOCKED, SCRIPTS, sha, OUTCOMES
from prepare_sensitivity import load_preparation, workbook_mask, EFFECTS, category, ORIGINAL, REPAIR, partner

def run(atlas,effects,workbook,out):
    require(not out.exists(),'Choose a new directory')
    require(sha(effects)==EFFECTS,'Effects differ')
    files=[atlas/p.name for p in map(Path,LOCKED) if p.name.startswith('stage8f1_')]
    for path in files:
        require(sha(path)==next(v for k,v in LOCKED.items() if k.endswith('/'+path.name)),'Atlas mismatch')
    frame,universe,qc=[pd.read_csv(f,sep='\t',low_memory=False) for f in files]
    mod=load_preparation()
    residues,_=mod.prepare_residue_universe(universe)
    cases,_=mod.prepare_mutations(frame,residues,qc)
    require(len(cases)==6296 and cases.mutation_id.is_unique,'Case set')
    allowed=workbook_mask(workbook,cases)
    require(len(allowed)==2501,'Unexpected mask')
    marked=mod.mark_mutated_residues(residues,cases[cases.mutation_id.isin(allowed)])
    # No effect estimates, sampling labels or study identifiers are copied.
    cohort=pd.read_csv(effects,sep='\t',usecols=['cohort','stratum_id']).drop_duplicates()
    require(cohort.cohort.value_counts().to_dict()=={'Public ALE':553,'LTEE':1359},'Sites')
    require(set(cohort.stratum_id)<=allowed,'Exclusions inconsistent')
    selected=cohort.merge(cases,left_on='stratum_id',right_on='mutation_id',validate='many_to_one')
    background=marked[marked.chain_id.isin(selected.chain_id)&marked.is_adaptive_mutation.eq(0)]
    def trailing(r,aa,group):
        flags=[int(getattr(r,o)) for o in OUTCOMES]
        require(set(flags)<={0,1},'Flags')
        how=category(r.assembly_source)
        require(how in (ORIGINAL,REPAIR),'Unrecognized assembly')
        return [r.pdb_id,r.selected_chain_id,int(r.pdb_residue_number),r.insertion_code,
                'original' if how==ORIGINAL else 'repair',aa,group,int(r.chain_position_decile),partner(r)]+flags
    head=['pdb','chain','residue_number','insertion','assembly','aa','aa_group','decile','partner']+OUTCOMES
    out.mkdir(mode=0o700,parents=True)
    for name in ('sites','pool'):
        with (out/(name+'.tsv')).open('x',encoding='utf-8',newline='') as f:
            w=csv.writer(f,delimiter='\t',lineterminator='\n')
            if name=='sites':
                w.writerow(['cohort','site_key','protein']+head)
                for r in selected.sort_values(['cohort','stratum_id']).itertuples(index=False):
                    w.writerow([r.cohort,r.stratum_id,r.uniprot_accession]+trailing(r,r.case_aa1,r.case_aa_class))
            else:
                w.writerow(head)
                for r in background.itertuples(index=False):w.writerow(trailing(r,r.aa1,r.aa_class))
    print('[CREATED]',len(selected),'cohort sites and',len(background),'post-exclusion chain positions')
    print('[LIMIT] Structural coordinates and protein identities remain. Check release terms before distribution.')

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ('atlas','effects','workbook','out'):parser.add_argument('--'+name,required=True,type=Path)
    run(**vars(parser.parse_args()))
