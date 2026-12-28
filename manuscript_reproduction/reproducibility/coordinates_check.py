"""Independent distance check for the four illustrated sites in the three provided files.
A restricted reader for the fingerprinted atom loops only. No parsing of arbitrary CIF files.
"""
from pathlib import Path
import math, gzip, hashlib, csv
here=Path(__file__).resolve().parent
def check():
    src=here.parent/'figures/source_data/main/Figure_3/Figure_3_Panels_A_C_coordinates_verified.csv'
    with src.open(encoding='utf-8') as fp:
        rows=list(csv.DictReader(fp))
    if len(rows)!=4:raise ValueError("Four coordinate checks required")
    result=[]
    for r in rows:
        k=r['pdb_id']
        path=here/'coordinates'/('{}_{}.cif.gz'.format(k,k.lower()))
        if hashlib.sha256(path.read_bytes()).hexdigest()!=r['coordinate_sha256']:raise ValueError(k)
        atoms=[];metals=[]
        xyz=lambda fields:tuple(map(float,fields[10:13]))
        with gzip.open(path,'rt') as fp:
            headers=[]
            for ln in fp:
                if ln.startswith('_atom_site.'):headers.append(ln.strip().split('.',1)[1])
                if not ln.startswith(('ATOM ','HETATM ')):continue
                a=ln.split()
                if len(a)!=len(headers) or headers[16:21]!=['auth_seq_id','auth_comp_id','auth_asym_id','auth_atom_id','pdbx_PDB_model_num']:raise ValueError(k+' atom dictionary')
                if a[20]!='1':continue
                if a[0]=='ATOM' and a[18]==r['chain'] and a[16]==r['pdb_residue'] and a[17]==r['pdb_resname'] and a[9] in ('?','.'):atoms.append(a)
                if a[2].upper() in {'ZN','FE','MO','MG','MN','CU','CO','NI','CD'}:metals.append(a)
        d,a,b=min((math.sqrt(sum((f-g)**2 for f,g in zip(xyz(a),xyz(b)))),a,b) for a in atoms for b in metals)
        if abs(d-float(r['audited_A']))>0.00006 or (a[19],b[19],b[17],b[18],b[16],b[2].upper())!=(r['nearest_atom'],r['metal_atom'],r['ligand'],r['metal_chain'],r['ligand_residue'],r['metal_element']):raise ValueError((k,d,a[19],b[19]))
        result.append((k,a[18],a[16],a[19],b[17],b[16],b[19],d))
    return result
if __name__=='__main__':
    for x in check():print(*x)

