"""Render deposited chain overviews from the frozen mmCIF inputs.
Requires NumPy, SciPy and Blender on PATH. No network access is used.
"""
from pathlib import Path
import argparse, csv, gzip, hashlib, json, os, shutil, subprocess, tempfile
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.ndimage import gaussian_filter1d

ROOT=Path(__file__).resolve().parents[3]
SRC=ROOT/'figures/source_data/main/Figure_3'
OUT=ROOT/'figures/derived_structures'
CASES=[('6OHB','A',501,'ZN',[82]),('1R30','B',402,'FES',[258]),('5G5G','B',320,'SF4',[123,142])]

from cif_coordinates import read_cif

def unit(v):
    return v/max(float(np.linalg.norm(v)),1e-12)

def ribbon(residues,helix,sheet,chain):
    """Smooth ribbon along observed C-alpha atoms. Break at missing residues."""
    segs=[]; seg=[]
    for n,aa in sorted(residues.items()):
        if 'CA' not in aa: continue
        if seg and (n!=seg[-1][0]+1 or np.linalg.norm(np.array(aa['CA'])-seg[-1][1])>4.8):
            if len(seg)>=4: segs.append(seg)
            seg=[]
        typ=1 if (chain,n) in helix else 2 if (chain,n) in sheet else 0
        seg.append((n,np.array(aa['CA']),np.array(aa.get('C',aa['CA']))-np.array(aa.get('N',aa['CA'])),typ))
    if len(seg)>=4: segs.append(seg)
    meshes=[]
    for seg in segs:
        t=np.arange(len(seg)); tt=np.linspace(0,len(seg)-1,6*(len(seg)-1)+1)
        xyz=np.array([v[1] for v in seg]); orient=np.array([v[2] for v in seg])
        for i in range(1,len(orient)):
            if np.dot(orient[i],orient[i-1])<0: orient[i]*=-1
        curve=CubicSpline(t,xyz,axis=0)(tt)
        tangent=CubicSpline(t,xyz,axis=0)(tt,1)
        normals=CubicSpline(t,orient,axis=0)(tt)
        types=np.array([v[3] for v in seg])[np.rint(tt).astype(int)]
        widths=gaussian_filter1d(np.choose(types,[.26,.95,1.10]),2)
        verts=[]; faces=[]; mats=[]
        for i,(p,v,n,w) in enumerate(zip(curve,tangent,normals,widths)):
            v=unit(v); n=unit(n-np.dot(n,v)*v)
            if np.linalg.norm(n)<.5: n=unit(np.cross(v,[0,0,1]))
            b=unit(np.cross(v,n))
            for ang in np.arange(8)*np.pi/4:
                verts.append((p+w*np.cos(ang)*n+(.22 if types[i] else .26)*np.sin(ang)*b).tolist())
            if i:
                for j in range(8):
                    faces.append([(i-1)*8+j,(i-1)*8+(j+1)%8,i*8+(j+1)%8,i*8+j]); mats.append(int(types[i]))
        meshes.append(dict(verts=verts,faces=faces,mats=mats))
    return meshes

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--blender',default='blender'); p.add_argument('--output',type=Path,default=OUT)
    a=p.parse_args(); a.output.mkdir(parents=True,exist_ok=True)
    with (SRC/'Figure_3_Panels_A_C_coordinates_verified.csv').open() as f: rows=list(csv.DictReader(f))
    jobs=[]
    for pdb,chain,ligid,lig,res in CASES:
        selected=[r for r in rows if r['pdb_id']==pdb]
        path=ROOT/'reproducibility/coordinates'/f'{pdb}_{pdb.lower()}.cif.gz'
        assert all(hashlib.sha256(path.read_bytes()).hexdigest()==r['coordinate_sha256'] for r in selected)
        atoms,h,s=read_cif(path)
        ca={}; protein={}
        for atom in atoms:
            if atom['group']=='ATOM' and atom['chain']==chain:
                protein.setdefault(atom['res'],{})[atom['name']]=atom['xyz']
        chain_atoms=[x for x in atoms if x['group']=='ATOM' and x['chain']==chain]
        ligand=[x for x in atoms if x['chain']==chain and x['res']==ligid and x['resname']==lig]
        assert ligand, (pdb,'ligand')
        targets=[x for x in chain_atoms if x['res'] in res]
        links=[]
        for r in selected:
            x=next(x for x in targets if x['res']==int(r['pdb_residue']) and x['name']==r['nearest_atom'])
            y=next(x for x in ligand if x['name']==r['metal_atom'])
            assert abs(np.linalg.norm(np.array(x['xyz'])-y['xyz'])-float(r['recomputed_A']))<6e-5
            links.append(dict(res=x['res'],atom=x['name'],start=x['xyz'],end=y['xyz'],metal=y['name'],distance=float(r['recomputed_A'])))
        jobs.append(dict(pdb=pdb,chain=chain,ligand_name=lig,ligand=ligand,targets=targets,
                         links=links,ribbons=ribbon(protein,h,s,chain),
                         ca=[v['CA'] for v in protein.values() if 'CA' in v]))
    with tempfile.TemporaryDirectory() as tmp:
        spec=Path(tmp)/'jobs.json'; spec.write_text(json.dumps(jobs))
        script=Path(__file__).with_name('blender_structures.py')
        subprocess.run([a.blender,'-b','--python-exit-code','1','-t',str(min(8,os.cpu_count() or 2)),'-P',str(script),'--',str(spec),str(a.output.resolve())],check=True)
    print('[DONE] Structure views:',a.output,flush=True)
if __name__=='__main__': main()
