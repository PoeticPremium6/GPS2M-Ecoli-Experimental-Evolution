"""Figure 3. Reference chains with linked, enlarged atom views."""
from pathlib import Path
import sys,json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch,Rectangle,ConnectionPatch
from matplotlib.colors import ListedColormap
from PIL import Image
sys.path.insert(0,str(Path(__file__).resolve().parent))
from structure_sites import get_sites, COLORS
from structure_regions import draw_region

F=Path(__file__).resolve().parents[2];ROOT=F.parent;V=F/'derived_structures'
df=pd.read_csv(next((ROOT/'tables').glob('Table_S7_*')),sep='\t')
ev=pd.read_csv(F/'source_data/main/Figure_3/Figure_3_Panel_E_evidence_matrix.csv')
df=df.merge(ev[['mutation','gem_gene','mutant_effect_measured']],on='mutation',validate='1:1').sort_values('nearest_metal_distance_A').reset_index(drop=True)
assert len(df)==10 and df.coordinate_verified.all() and not df.mutant_effect_measured.any()
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':12,'axes.labelsize':12,
 'xtick.labelsize':11,'ytick.labelsize':11,'axes.spines.top':False,'axes.spines.right':False,
 'pdf.fonttype':42,'svg.fonttype':'none','text.color':'#292035','axes.labelcolor':'#292035'})
purple='#60258b';ink='#292035';pale='#e6ddeb';gold='#A67508'
fig=plt.figure(figsize=(13.2,8.5),facecolor='white')
sites=get_sites(ROOT)
groups=[sites[:1],sites[1:2],sites[2:]]
meta=[
 ('6OHB','GuaD','A','His82 (H82Q)',''),
 ('1R30','BioB','B','Tyr258 (Y258C)','[2Fe–2S] cluster'),
 ('5G5G','PaoB','B','Tyr123 (Y123D), Glu142 (E142A)',
  '[4Fe–4S] cluster')]
for n,(pdb,protein,chain,title,measure) in enumerate(meta):
    x=.035+n*.322;w=.29
    fig.text(x,.979,chr(65+n),weight='bold',size=19,color=purple,va='top')
    fig.text(x+.038,.978,protein,weight='bold',size=15,va='top')
    fig.text(x+.038,.950,f'X-ray PDB {pdb}, chain {chain}',size=11,va='top')
    ax=fig.add_axes([x,.714,w,.220])
    with Image.open(V/(pdb+'_context.png')) as im:a=np.array(im.convert('RGBA'))
    ax.imshow(a);ax.axis('off')
    links=json.loads((V/(pdb+'_context.json')).read_text())
    points=np.array([[l['start'][0]*a.shape[1],l['start'][1]*a.shape[0]] for l in links])
    lo=points.min(axis=0)-45;hi=points.max(axis=0)+45
    ax.add_patch(Rectangle(lo,*(hi-lo),facecolor='none',edgecolor=gold,lw=1.8,zorder=5))
    # Paired fine leaders trace the highlighted region to the inset frame.
    # A white underlay keeps the leaders legible over the ribbon.
    import matplotlib.patheffects as pe
    for sx,tx in [(lo[0],x+.012),(hi[0],x+w-.012)]:
        leader=ConnectionPatch(xyA=(sx,hi[1]),coordsA='data',axesA=ax,
                              xyB=(tx,.683),coordsB=fig.transFigure,
                              arrowstyle='-',color=gold,lw=1.05,alpha=.85,
                              shrinkA=0,shrinkB=0,zorder=10)
        leader.set_path_effects([pe.Stroke(linewidth=2.6,foreground='white',alpha=.85),pe.Normal()])
        fig.add_artist(leader)
    fig.add_artist(Rectangle((x,.393),w,.290,transform=fig.transFigure,
                    facecolor='none',edgecolor='#d3c2dc',lw=1.0,zorder=0))
    fig.text(x+.010,.672,title,weight='bold',size=11.4,va='top',color=purple)
    detail=fig.add_axes([x+.009,.432,w-.018,.200])
    draw_region(detail,groups[n])
    fig.text(x+w/2,.413,measure,ha='center',va='top',size=10.6,weight='bold',color='#79510C')
handles=[Line2D([],[],marker='o',ls='',markerfacecolor='none',color=purple,markeredgewidth=1.7,label='Reference atom'),
         Line2D([],[],marker='o',ls='',markerfacecolor='none',color='#9C6C0B',markeredgewidth=1.7,label='Measured metal'),
         Line2D([],[],ls=(0,(2,2)),color='#79510C',label='Distance')]
handles += [Line2D([],[],marker='o',ls='',color=COLORS[k],label=l) for k,l in
            [('C','C'),('N','N'),('O','O'),('FE','Fe'),('ZN','Zn')]]
fig.legend(handles=handles,loc='center',bbox_to_anchor=(.5,.365),ncol=8,frameon=False,
           fontsize=10.3,handletextpad=.35,columnspacing=.8)
fig.text(.035,.320,'D',weight='bold',size=19,color=purple,va='top')
fig.text(.075,.318,'Nearest metal across chains',weight='bold',size=14,va='top')
fig.text(.526,.320,'E',weight='bold',size=19,color=purple,va='top')
fig.text(.565,.318,'Evidence by substitution',weight='bold',size=14,va='top')
ax=fig.add_axes([.165,.110,.305,.168])
b=fig.add_axes([.688,.110,.271,.168])
labels=[s.split('(')[0] for s in df.mutation]
for i,r in df.iterrows():
    d=r.nearest_metal_distance_A
    ax.hlines(i,0,d,color='#d1c5db',lw=2.1)
    ax.scatter(d,i,s=47,c=purple,edgecolors='white',lw=.5,zorder=3)
    ax.text(10.47,i,f'{d:.2f}',va='center',ha='right',size=10.2,bbox=dict(facecolor='white',edgecolor='none',pad=.3))
ax.axvline(8,ls='--',color='#b17f08',lw=1.3)
ax.set(xlim=(0,10.5),ylim=(9.6,-.6),xlabel='Nearest metal distance (Å)',ylabel='Selected substitution')
ax.set_yticks(range(10),labels,fontsize=10.5); ax.grid(axis='x',alpha=.18);ax.set_axisbelow(True)
hits=[df.SIFTS_exact_available,df.transition_metal_near_8a,df.within_8A,df.within_3A,
      df.nearest_metal_chain==df.auth_chain,df.gem_gene,df.mutant_effect_measured]
b.imshow(np.array(hits,dtype=int).T,aspect='auto',cmap=ListedColormap([pale,purple]),vmin=0,vmax=1,interpolation='none')
b.set_yticks(range(10),labels,fontsize=8.5)
b.set_ylim(9.5,-.5)
b.set_xticks(range(7),['Exact site','Atlas ≤8 Å','Any ion ≤8 Å','Any ion ≤3 Å','Same chain','Model gene','Effect measured'],rotation=42,ha='right',fontsize=9.7)
b.set_xlabel('Evidence criterion',labelpad=4)
b.tick_params(length=0)
for sp in b.spines.values():sp.set_visible(False)
for y in np.arange(.5,9.5):b.axhline(y,color='white',lw=.7)
for x in np.arange(.5,6.5):b.axvline(x,color='white',lw=.7)
fig.legend(handles=[Patch(color=purple,label='Criterion met'),Patch(color=pale,label='Not met'),
 Line2D([],[],ls='--',color='#b17f08',label='8 Å threshold')],
 loc='lower center',bbox_to_anchor=(.5,.009),ncol=3,frameon=False,fontsize=10.5)
for ext in ('png','svg','pdf'):
    fig.savefig(F/'main'/('Figure_3.'+ext),dpi=350,bbox_inches='tight',pad_inches=.08)
plt.close(fig)
