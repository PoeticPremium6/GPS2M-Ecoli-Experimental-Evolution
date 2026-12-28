"""Primary contrasts and the influence of RpoB. Data come from S4 and S5."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import pandas as pd

root=Path(__file__).resolve().parents[3]
def read(path):
    return pd.read_csv(root/'tables'/path, sep='\t')

main=read('Table_S4_Matched_structural_outcomes.tsv').set_index(['selection','outcome'])
base=read('support/S5_interface_summary.tsv').set_index('selection')
extra=read('support/S5_assembly_and_matching.tsv')
extra=extra[(extra.cohort=='Public ALE') & (extra.outcome=='interface_near_8a')].set_index('subset')
infl=read('support/S5_RpoB_by_subset.tsv').set_index('subset')
ink, purple, teal = '#292035', '#61298A', '#117679'
plt.rcParams.update({'font.size':10.4,'font.family':'DejaVu Sans','axes.spines.top':False,
                     'axes.spines.right':False,'axes.spines.left':False,'pdf.fonttype':42,
                     'svg.fonttype':'none','text.color':ink,'axes.labelcolor':ink,
                     'xtick.color':ink,'ytick.color':ink})
fig=plt.figure(figsize=(10.9,10.7))
ax=fig.add_axes([.277,.555,.312,.365])
bx=fig.add_axes([.277,.075,.312,.332])
xcols=(.639,.729,.817,.925)
def setup(a,letter,top,labels,yt,lim,xt,qtitle,legend):
    a.set_xlim(*lim)
    a.set_xticks(xt)
    a.set_yticks(yt,labels)
    a.tick_params(axis='y',length=0,pad=12)
    a.set_ylim(-.5,max(yt)+.5)
    a.grid(axis='x',color='#ebe6ef',lw=.8)
    a.axvline(1,lw=1.1,color='#83738d',ls=(0,(3,3)))
    a.set_axisbelow(True)
    a.set_xlabel('Observed / expected sites',labelpad=5)
    a.spines['bottom'].set_color('#9c90a4')
    fig.text(.007,top,letter,weight='bold',size=18,color=purple,va='bottom')
    for x,label in zip(xcols,('Observed','Expected','Ratio',qtitle)):
        fig.text(x,top,label,ha='center',va='bottom',fontsize=10.4,fontweight='bold')
    handles=[Line2D([],[],marker=m,markerfacecolor=c if f else 'white',markeredgewidth=1.5,
                    color=c,lw=1.6,label=s,markersize=7) for m,c,f,s in legend]
    fig.legend(handles=handles,frameon=False,ncol=2,bbox_to_anchor=(.068,top-.004),
               loc='lower left',columnspacing=1.3,handletextpad=.45,borderaxespad=0,fontsize=10)
def point(a,y,obs,exp,ratio,lo,hi,q,color,mark,filled=True):
    a.hlines(y,lo,hi,color=color,lw=2)
    a.plot(ratio,y,marker=mark,mec=color,mew=1.5,mfc=color if filled else 'white',ms=6.9)
    for x,t in zip(xcols,(str(int(obs)),f'{exp:.2f}',f'{ratio:.3f}',f'{q:.4f}' if pd.notna(q) else '—')):
        fig.text(x,a.get_position().y0+(y+.5)/(a.get_ylim()[1]+.5)*a.get_position().height,
                 t,ha='center',va='center',color=color,fontsize=10.3)

outcomes=['transition_metal_near_8a','direct_transition_contact_3a','interface_near_8a',
          'interface_contact_5a','metal_adjacent_interface_8a','metal_adjacent_interface_10a']
setup(ax,'A',.935,['Metal ≤8 Å','Metal ≤3 Å','Interface ≤8 Å','Interface ≤5 Å',
                  'Contact + metal ≤8 Å','Contact + metal ≤10 Å'],list(range(5,-1,-1)),
      (-.06,3.2),[0,.5,1,1.5,2,2.5,3],r'$q$ (6)',
      [('o',purple,True,'Public ALE (553 sites)'),('s',teal,True,'LTEE (1,359 sites)')])
ax.set_ylabel('Structural feature',labelpad=9,weight='bold')
ax.yaxis.set_label_coords(-.70,.5)
for i,outcome in enumerate(outcomes):
    for j,c in enumerate(('Public ALE','LTEE')):
        r=main.loc[(c,outcome)]
        point(ax,5-i+.19-.38*j,r.observed,r.expected,r.enrichment_ratio,
              r.protein_low,r.protein_high,r.bh_q_six,[purple,teal][j],['o','s'][j])

setup(bx,'B',.422,['All sites','Exact SIFTS','First annotated only','Same amino acid'],
      [3,2,1,0],(.8,1.65),[.8,1,1.2,1.4,1.6],r'$q$ (66)',
      [('o',purple,True,'Including RpoB'),('o',purple,False,'Excluding RpoB')])
bx.set_ylabel('ALE subset, interface ≤8 Å',weight='bold',labelpad=9)
bx.yaxis.set_label_coords(-.70,.5)
for i,(keep,drop) in enumerate([('Public ALE','Excluding RpoB'),
                                 ('Exact SIFTS','Exact SIFTS without RpoB'),
                                 ('original',None),('identity',None)]):
    r=base.loc[keep] if drop else extra.loc[keep]
    s=base.loc[drop] if drop else infl.loc[keep]
    point(bx,3-i+.17,r.observed,r.expected,r.ratio,r.protein_low,r.protein_high,r.q_66,purple,'o')
    prefix='' if drop else 'remaining_'
    point(bx,3-i-.17,*[s[prefix+k] for k in ('observed','expected','ratio','protein_low','protein_high')],
          s.q_66 if drop else None,purple,'o',False)
for a in [ax,bx]:
    for cut in range(1,int(a.get_ylim()[1]+.5)):
        y=a.get_position().y0+cut/(a.get_ylim()[1]+.5)*a.get_position().height
        fig.add_artist(Line2D([.058,.967],[y,y],transform=fig.transFigure,lw=.6,color='#e6dfec',zorder=-1))
for ext in ('png','svg','pdf'):
    fig.savefig(root/'figures/main'/('Figure_2.'+ext),bbox_inches='tight',pad_inches=.12,dpi=350)
