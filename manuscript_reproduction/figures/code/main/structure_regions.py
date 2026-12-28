"""Reference-site views with selected metal atoms and explicit zoom links.

Only measured metal atoms are shown. The rest of each Fe–S cluster is omitted
from the close-up, so the schematic cannot be mistaken for a cluster topology.
"""
import numpy as np
from matplotlib.patches import Circle
from structure_sites import COLORS, INK, project, unit

def region_data(sites):
    atoms=[]; xyz=[]; bonds=[]; links=[]
    for site in sites:
        # His side chain is relevant to the Zn contact. The other measured
        # atoms are backbone atoms, so show only their backbone fragments.
        keep=[i for i,a in enumerate(site['atoms']) if a['group']=='ATOM' and
              (site['res']==82 or a['name'] in ('N','CA','C','O'))]
        remap={}
        for old in keep+[site['end']]:
            remap[old]=len(atoms)
            atoms.append(site['atoms'][old]);xyz.append(site['xyz'][old])
        for a,b in site['bonds']:
            if a in keep and b in keep:bonds.append((remap[a],remap[b]))
        links.append((remap[site['start']],remap[site['end']],site))
    return atoms,np.array(xyz),bonds,links

def view_region(sites):
    atoms,xyz,bonds,links=region_data(sites)
    if len(sites)==1:
        a,b,site=links[0]
        # Use the existing overlap-minimising view, keeping the measured
        # atom-to-metal vector in the projection plane.
        fullxy,_=project(site)
        keep=[i for i,t in enumerate(site['atoms']) if t['group']=='ATOM' and
              (site['res']==82 or t['name'] in ('N','CA','C','O'))]+[site['end']]
        xy=fullxy[keep]
    else:
        # Both measured vectors lie in this plane. Rotate the plane for a
        # landscape view without changing either measured distance.
        a,b,_=links[0];c,d,_=links[1]
        normal=unit(np.cross(xyz[b]-xyz[a],xyz[d]-xyz[c]))
        ex=unit((xyz[c]-xyz[a])-normal*np.dot(xyz[c]-xyz[a],normal))
        ey=unit(np.cross(normal,ex));centered=xyz-xyz[a]
        xy=np.column_stack((centered@ex,centered@ey))
        # Put the metal pair below the two backbone N atoms.
        if np.mean(xy[[b,d],1])>np.mean(xy[[a,c],1]):xy[:,1]*=-1
    for a,b,s in links:
        assert abs(np.linalg.norm(xy[b]-xy[a])-s['distance'])<1e-5
    return atoms,xy,bonds,links

def draw_region(ax,sites):
    atoms,xy,bonds,links=view_region(sites)
    metal_ids={b for a,b,s in links}
    for u,v in bonds:
        p,q=xy[u],xy[v];m=(p+q)/2
        for start,end,el in [(p,m,atoms[u]['element']),(m,q,atoms[v]['element'])]:
            ax.plot([start[0],end[0]],[start[1],end[1]],color=COLORS.get(el,'#70409A'),
                    lw=2.6,solid_capstyle='round',zorder=2)
    for k,atom in enumerate(atoms):
        el=atom['element'];metal=k in metal_ids
        ax.add_patch(Circle(xy[k],.48 if metal else .22,
                     facecolor=COLORS.get(el,'#70409A'),edgecolor='white',lw=.7,zorder=3))
    for a,b,s in links:
        ax.plot([xy[a,0],xy[b,0]],[xy[a,1],xy[b,1]],color='#79510C',
                lw=1.4,ls=(0,(2.2,2.2)),zorder=1)
        for k,col,rad in [(a,'#60258B',.34),(b,'#9C6C0B',.58)]:
            ax.add_patch(Circle(xy[k],rad,facecolor='none',edgecolor=col,lw=1.35,zorder=4))
    lo=xy.min(axis=0);hi=xy.max(axis=0);mid=(lo+hi)/2
    span=max(hi[0]-lo[0]+2.0,(hi[1]-lo[1]+1.8)*1.55)
    ax.set_xlim(mid[0]-span/2,mid[0]+span/2)
    ax.set_ylim(mid[1]-span/3.1,mid[1]+span/3.1)
    ax.set_aspect('equal',adjustable='box');ax.axis('off')
    def label(k,text,pos,ha='left',va='bottom'):
        ax.annotate(text,xy=xy[k],xytext=pos,xycoords='data',textcoords='axes fraction',
            ha=ha,va=va,fontsize=10.5,fontweight='bold',color=INK,annotation_clip=False,
            arrowprops=dict(arrowstyle='-',color='#6B5975',lw=.8,shrinkA=2,shrinkB=5,
                            connectionstyle='angle,angleA=0,angleB=90,rad=2'))
    if len(links)==1:
        a,b,s=links[0]
        label(a,s['atom_label'],(.015,.99))
        label(b,'Zn' if s['res']==82 else 'Fe1',(.985,.99),'right')
    else:
        # Two separate N–Fe distances, one common Fe–S cluster.
        ordered=sorted(links,key=lambda t:xy[t[0],0])
        for pos,(a,b,s) in zip([(.015,.99),(.985,.99)],ordered):
            label(a,s['atom_label'],pos,'left' if pos[0]<.5 else 'right')
        metals=sorted(links,key=lambda t:xy[t[1],0])
        for pos,(a,b,s) in zip([(.32,.015),(.68,.015)],metals):
            name='Fe3' if s['res']==123 else 'Fe1'
            label(b,name,pos,'center','top')
    # Label each measured distance next to its own dashed segment. Offset in
    # display points so the text stays clear of both atoms at any export DPI.
    for a,b,site in links:
        p,q=xy[a],xy[b]
        mid=(p+q)/2
        # C has two descending segments. Separate their labels outward.
        if len(links)>1:
            offset=(-8,-6) if mid[0]<np.mean(xy[[a for a,b,s in links],0]) else (8,-6)
            ha='center'
        else:
            offset=(0,-15);ha='center'
        ax.annotate(f"{site['distance']:.2f} Å",xy=mid,xytext=offset,
                    xycoords='data',textcoords='offset points',ha=ha,va='center',
                    fontsize=10.5,fontweight='bold',color='#79510C',
                    bbox=dict(boxstyle='round,pad=0.12',facecolor='white',
                              edgecolor='none',alpha=.95),zorder=7)
    return xy
