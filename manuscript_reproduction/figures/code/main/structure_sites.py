"""Crisp, orthographic vector views of measured reference atoms.

The horizontal direction is the measured atom-to-metal vector. A rotation
about that vector is selected to reduce overlap in the projected view.
All coordinates and distances come from the frozen mmCIF files.
"""
from pathlib import Path
import csv, hashlib
import numpy as np
from matplotlib.patches import Circle
from cif_coordinates import read_cif

COLORS={'C':'#70409A','N':'#33316F','O':'#B13C78','S':'#E5BD40',
        'FE':'#A56816','ZN':'#F1C638','P':'#9A601F'}
RADII={'C':.76,'N':.71,'O':.66,'S':1.05,'P':1.07}
INK='#292035'
CASES=[
 ('6OHB','A',501,'ZN',82,'NE2','ZN','His82 Nε2','Zn ion','H82Q'),
 ('1R30','B',402,'FES',258,'O','FE1','Tyr258 O','Fe1 (2Fe–2S)','Y258C'),
 ('5G5G','B',320,'SF4',123,'N','FE3','Tyr123 N','Fe3 (4Fe–4S)','Y123D'),
 ('5G5G','B',320,'SF4',142,'N','FE1','Glu142 N','Fe1 (4Fe–4S)','E142A'),
]

def unit(v):
    return v/np.linalg.norm(v)

def get_sites(root):
    rows=list(csv.DictReader((root/'figures/source_data/main/Figure_3/Figure_3_Panels_A_C_coordinates_verified.csv').open()))
    cached={};result=[]
    for pdb,chain,ligid,lig,res,atom,metal,atom_label,metal_label,variant in CASES:
        row=next(r for r in rows if r['pdb_id']==pdb and int(r['pdb_residue'])==res)
        path=root/'reproducibility/coordinates'/f'{pdb}_{pdb.lower()}.cif.gz'
        assert hashlib.sha256(path.read_bytes()).hexdigest()==row['coordinate_sha256']
        if pdb not in cached:cached[pdb]=read_cif(path)[0]
        atoms=cached[pdb]
        target=[a for a in atoms if a['group']=='ATOM' and a['chain']==chain and a['res']==res and a['element']!='H']
        cluster=[a for a in atoms if a['chain']==chain and a['res']==ligid and a['resname']==lig and a['element']!='H']
        assert target and all(a['resname']==row['pdb_resname'] for a in target)
        i=next(i for i,a in enumerate(target) if a['name']==atom)
        j=len(target)+next(i for i,a in enumerate(cluster) if a['name']==metal)
        all_atoms=target+cluster
        xyz=np.array([a['xyz'] for a in all_atoms],float)
        distance=float(np.linalg.norm(xyz[i]-xyz[j]))
        assert abs(distance-float(row['recomputed_A']))<6e-5
        bonds=[]
        for u in range(len(all_atoms)):
            for v in range(u):
                a,b=all_atoms[u],all_atoms[v];d=np.linalg.norm(xyz[u]-xyz[v])
                if u<len(target) and v<len(target):
                    bonded=.6<d<RADII.get(a['element'],.7)+RADII.get(b['element'],.7)+.40
                else:
                    bonded=(u>=len(target) and v>=len(target) and
                            {a['element'],b['element']}=={'FE','S'} and d<2.8)
                if bonded:bonds.append((u,v))
        result.append(dict(pdb=pdb,chain=chain,res=res,atom_label=atom_label,metal_label=metal_label,
                           variant=variant,atoms=all_atoms,xyz=xyz,start=i,end=j,bonds=bonds,distance=distance))
    return result

def project(site):
    xyz=site['xyz'];i=site['start'];j=site['end']
    e1=unit(xyz[j]-xyz[i])
    ref=np.eye(3)[np.argmin(abs(e1))]
    e2=unit(np.cross(e1,ref));e3=unit(np.cross(e1,e2))
    centered=xyz-xyz[i]
    bonded={tuple(sorted(b)) for b in site['bonds']}
    pairs=[(u,v) for u in range(len(xyz)) for v in range(u) if (v,u) not in bonded]
    u,v=np.array(pairs).T
    xx=centered@e1
    best=None
    for theta in np.linspace(0,2*np.pi,361)[:-1]:
        yaxis=np.cos(theta)*e2+np.sin(theta)*e3
        yy=centered@yaxis
        d=np.hypot(xx[u]-xx[v],yy[u]-yy[v])
        # Penalise overlapping nonbonded atoms and compressed projections.
        score=np.sum(np.maximum(0,.70-d)**2)*20 + np.sum(np.exp(-(d/.85)**2))
        if best is None or score<best[0]:best=(score,yy,yaxis)
    _,yy,yaxis=best
    # Put most of the reference residue below its labelled atom, keeping
    # the leader clear of the residue. This is a 180-degree camera rotation.
    target_ids=[k for k,a in enumerate(site['atoms']) if a['group']=='ATOM']
    if np.mean(yy[target_ids])>0:
        yy=-yy; yaxis=-yaxis
    depth=centered@unit(np.cross(e1,yaxis))
    return np.column_stack((xx,yy)),depth

def draw_site(ax,site):
    xy,z=project(site);atoms=site['atoms'];i=site['start'];j=site['end']
    # Draw bonds and atoms in depth order, splitting bonds by element colour.
    objects=[]
    for u,v in site['bonds']:
        p,q=xy[u],xy[v];mid=(p+q)/2
        objects.append(((z[u]+z[v])/2,'bond',(p,mid,q,atoms[u]['element'],atoms[v]['element'])))
    for k,a in enumerate(atoms):
        objects.append((z[k]+.08,'atom',k))
    for depth,kind,value in sorted(objects,key=lambda t:t[0]):
        if kind=='bond':
            p,m,q,el1,el2=value
            for a,b,el in [(p,m,el1),(m,q,el2)]:
                ax.plot([a[0],b[0]],[a[1],b[1]],color=COLORS.get(el,'#70409A'),
                        lw=2.8,solid_capstyle='round',zorder=2+depth*.001)
        else:
            a=atoms[value];el=a['element'];is_metal=el in ('FE','ZN')
            rad=.43 if is_metal else (.24 if el in ('O','N','S') else .22)
            ax.add_patch(Circle(xy[value],rad,facecolor=COLORS.get(el,'#70409A'),
                                edgecolor='white',linewidth=.7,zorder=3+depth*.001))
    # The line is a measured distance, not a bond.
    p,q=xy[i],xy[j]
    ax.plot([p[0],q[0]],[p[1],q[1]],color='#79510C',lw=1.5,ls=(0,(2.2,2.2)),zorder=1)
    for k,col in [(i,'#60258B'),(j,'#9C6C0B')]:
        ax.add_patch(Circle(xy[k],.53 if k==j else .35,facecolor='none',
                            edgecolor=col,linewidth=1.5,zorder=5))
    lo=xy.min(axis=0);hi=xy.max(axis=0)
    # Reserve headroom for direct labels, with equal physical scale on both axes.
    span=max(hi[0]-lo[0]+1.2,(hi[1]-lo[1]+1.2)*1.55)
    mid=(lo+hi)/2
    ax.set_xlim(mid[0]-span/2,mid[0]+span/2)
    ax.set_ylim(mid[1]-span/3.1,mid[1]+span/3.1)
    ax.set_aspect('equal',adjustable='box');ax.axis('off')
    for k,label,pos,ha in [(i,site['atom_label'],(.015,.99),'left'),
                            (j,site['metal_label'],(.985,.99),'right')]:
        ax.annotate(label,xy=xy[k],xycoords='data',xytext=pos,textcoords='axes fraction',
                    ha=ha,va='bottom',fontsize=10.5,fontweight='bold',color=INK,
                    annotation_clip=False,
                    arrowprops=dict(arrowstyle='-',color='#6B5975',lw=.85,
                                    shrinkA=2,shrinkB=5,connectionstyle='angle,angleA=0,angleB=90,rad=2'))
