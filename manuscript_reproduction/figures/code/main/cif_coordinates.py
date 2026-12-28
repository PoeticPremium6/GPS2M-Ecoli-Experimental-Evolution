"""Read the bundled mmCIF atom and secondary-structure loops."""
import gzip

def read_cif(path):
    atoms=[]; helix=set(); sheet=set(); category=None; headers=[]
    with gzip.open(path,'rt') as f:
        for line in f:
            if line.startswith('_'):
                key=line.split()[0]; cat=key.split('.')[0]
                if cat!=category: category=cat; headers=[]
                headers.append(key.split('.',1)[1] if '.' in key else '')
                continue
            if line.startswith(('#','loop_')):
                category=None; headers=[]; continue
            fields=line.split()
            if category in ('_struct_conf','_struct_sheet_range') and len(fields)==len(headers):
                v=dict(zip(headers,fields))
                try:
                    chain=v['beg_auth_asym_id']
                    if chain==v['end_auth_asym_id']:
                        span=range(int(v['beg_auth_seq_id']),int(v['end_auth_seq_id'])+1)
                        if category=='_struct_sheet_range': sheet.update((chain,i) for i in span)
                        elif v.get('pdbx_PDB_helix_class')=='1': helix.update((chain,i) for i in span)
                except (ValueError,KeyError): pass
            elif category=='_atom_site' and line.startswith(('ATOM ','HETATM ')):
                if len(fields)!=len(headers) or headers[16:21]!=['auth_seq_id','auth_comp_id','auth_asym_id','auth_atom_id','pdbx_PDB_model_num']:
                    raise ValueError('Unexpected atom loop format')
                if fields[20]!='1' or fields[4] not in ('.','?','A'): continue
                try: res=int(fields[16]); xyz=list(map(float,fields[10:13]))
                except ValueError: continue
                if fields[9] not in ('.','?'): continue
                atoms.append(dict(group=fields[0],element=fields[2].upper(),name=fields[19],
                    resname=fields[17],chain=fields[18],res=res,xyz=xyz))
    return atoms,helix,sheet

