"""Check the external records for Table S11 from pinned, locally supplied inputs."""
import argparse, json, csv, gzip, hashlib
from pathlib import Path
from collections import Counter
from xml.etree import ElementTree
import re

BASE=Path(__file__).resolve().parents[1]
def require(ok,msg):
    if not ok:
        raise ValueError(msg)

def run(directory):
    import openpyxl
    meta=json.loads((BASE/'reproducibility/inputs/rpob_evidence.json').read_text(encoding='utf-8'))
    for name,spec in meta['sources'].items():
        f=directory/name
        require(f.is_file() and hashlib.sha256(f.read_bytes()).hexdigest()==spec['sha256'],
                'Input missing or bytes differ: '+name+' (inspect source versions before proceeding)')
    seq=json.loads((directory/'P0A8V2.json').read_text())['sequence']['value']
    require(hashlib.sha256(seq.encode()).hexdigest()==meta['sequence_sha256'],'Reference mismatch')
    names={a for z in meta['studies'] for a in z['alleles']}
    require(len(names)==5,'Unexpected coverage')
    matches=Counter()
    w=openpyxl.load_workbook(directory/'DatasetS5.xlsx',read_only=True,data_only=True)
    try:
        it=w['DataS5A_ALE_mutations'].iter_rows(min_row=2,values_only=True)
        cols=next(it)
        for row in it:
            x=dict(zip(cols,row))
            if x['DataPublished']!='pub' or x['Blattner Number']!='b3987':
                continue
            aa=str(x['AA_orig'])+str(x['AA_residue'])+str(x['AA_final'])
            if aa in names:
                require(seq==x['Reference Genome AA Seq'] and seq[int(aa[1:-1])-1]==aa[0],
                        'RpoB reference mismatch')
                matches[aa]+=1
    finally:
        w.close()
    require(matches==Counter(names),'Missing or ambiguous S5 public substitution')
    print('[PASS] Five S5 public records with full P0A8V2 sequence identity.',flush=True)
    with gzip.open(directory/'GSE59377.gz','rt') as f:
        require(sum('genotype/variation: rpoBE546V mutant' in s for s in f)==4,'GSE59377 metadata')
    with (directory/'prevstudy').open() as f:
        mutants={s for row in csv.DictReader(f,delimiter='\t')
                 for s in re.findall(r'Mutant ([A-Z][0-9]+[A-Z]):',row['sample_title'])}
    require(names-{'E546V'}<=mutants,'PRJNA291128 missing label')
    with gzip.open(directory/'geocounts.gz','rt') as f:
        it=csv.reader(f)
        cols=next(it)
        require(len(cols)==39 and sum('I966S_rpoB' in x for x in cols)==4,'GSE227624 sample columns')
        require(Counter(len(row) for row in it)=={39:4305},'GSE227624 count dimensions')
    for name,doi in [('Rod','10.1093/molbev/msv228'),('rnaxml','10.1128/msystems.00305-24')]:
        root=ElementTree.parse(directory/name)
        require(doi in {a.text for a in root.findall('.//article-id')},'Study DOI')
        require('I966S' in ''.join(root.getroot().itertext()),'Missing allele in text')
    print('[PASS] Study records, RNA metadata and count dimensions. Treatment endpoints were curated manually.')
    print('[LIMIT] Site membership checked separately. No verification of lineage independence.')
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('directory',type=Path)
    run(p.parse_args().directory)
