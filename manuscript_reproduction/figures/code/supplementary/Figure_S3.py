"""Portable rendering from the checked source tables using the GPS-2M plotting functions."""
from release_ids import release_tag
from pathlib import Path
from collections import Counter
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.colors import ListedColormap
F=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(F/'code/supplementary'))
import gps2m_palette as P
from gps2m_palette import CATEGORY_PURPLE,CATEGORY_VIOLET,CATEGORY_TEAL,CATEGORY_TEAL_LIGHT,INK as PALETTE_INK
P.apply_style(plt)
def load(pattern):return pd.read_csv(next((F/'source_data').rglob(pattern)))
def render(plot,tag):
    for ext in ['png','pdf','svg']:
        plot.savefig(F/('supplementary' if tag.startswith('S') else 'main')/('Figure_'+release_tag(tag)+'.'+ext),dpi=270,bbox_inches='tight',pad_inches=.16)
    plt.close(plot)
    print('Rendered '+tag,flush=True)

A,B,C,D=[load('S3'+i+'*.csv') for i in 'ABCD']
fig,axs=plt.subplots(2,2,figsize=(14.4,10),layout='constrained')
for aa,letter in zip(axs.flat,'ABCD'):
 aa.spines[['top','right']].set_visible(False)
 aa.text(
  -.10,1.06,letter,transform=aa.transAxes,
  fontsize=14,fontweight='bold',color=P.INK
 )

ax=axs[0,0]
ax.barh(
 range(3),A.percent,
 color=[P.CATEGORY_PURPLE,P.CATEGORY_TEAL,P.CATEGORY_GREY],
 height=.55
)
ax.set_yticks(range(3),[
 'ALE: multiple\nsource records',
 'ALE: multiple\nexperiment labels',
 'LTEE: multiple\npopulation labels'
])
ax.invert_yaxis()
ax.set_xlabel('Percentage of mapped structural sites (%)')
ax.set_ylabel('Recorded-label multiplicity')
ax.set_xlim(0,3.5)
for i,r in A.iterrows():
 ax.text(
  r.percent+.08,i,
  f'{r.numerator}/{r.denominator}',
  va='center'
 )

ax=axs[0,1]
ax.barh(
 range(3),B.strict_linked,
 color=P.CATEGORY_PURPLE,height=.53,
 label='Strict ALEdb ID recorded'
)
ax.barh(
 range(3),B.not_strict_linked,left=B.strict_linked,
 color=P.CATEGORY_GREY,height=.53,
 label='Strict ID not recorded'
)
ax.set_yticks(range(3),[
 'Primary public ALE',
 'Extended sensitivity',
 'Historical / unresolved'
])
ax.invert_yaxis()
ax.set_xlim(0,3650)
ax.set_xlabel('Public-ALE source records (n)')
ax.set_ylabel('Source-classification tier')
for i,r in B.iterrows():
 ax.text(r.total+40,i,f'{r.total:,}',va='center')
ax.legend(
 frameon=False,bbox_to_anchor=(0,1.02),
 loc='lower left',ncol=2,fontsize=8
)

ax=axs[1,0]
left=0
for n,v,col in [
 ('Private only',int(C.pdb_entries.iloc[0]),P.CATEGORY_GREY),
 ('Both annotations',int(C.pdb_entries.iloc[1]),P.CATEGORY_PURPLE),
 ('Public/LTEE only',int(C.pdb_entries.iloc[2]),P.CATEGORY_TEAL)
]:
 ax.barh([0],[v],left=[left],height=.48,color=col,label=n)
 ax.text(
  left+v/2,0,str(v),color='white',
  ha='center',va='center',fontweight='bold'
 )
 left+=v
ax.set_yticks([0],['Mapped PDB structures'])
ax.set_ylim(-.6,.7)
ax.set_xlim(0,710)
ax.set_xlabel('Number of PDB entries (665 total)')
ax.set_ylabel('Annotation overlap')
ax.legend(
 frameon=False,bbox_to_anchor=(0,1.02),
 loc='lower left',ncol=3,fontsize=8
)

ax=axs[1,1]
outcomes=[
 ('interface_contact_5a','Interface ≤5 Å'),
 ('interface_near_8a','Interface ≤8 Å'),
 ('transition_metal_near_8a','Metal ≤8 Å'),
 ('metal_adjacent_interface_8a','Contact + metal ≤8 Å'),
 ('metal_adjacent_interface_10a','Contact + metal ≤10 Å'),
 ('direct_transition_contact_3a','Metal ≤3 Å')
]
for name,label,color,mark,offset in [
 ('primary_candidate','Public ALE',P.CATEGORY_PURPLE,'o',-.20),
 ('LTEE','LTEE',P.CATEGORY_TEAL,'s',0),
 ('extended_sensitivity_candidate','Extended ALE',P.CATEGORY_GREY,'^',.20)
]:
 v=D[D.cohort==name].set_index('outcome').loc[
  [i[0] for i in outcomes]
 ]
 ax.scatter(
  v.negative_log10_exact_q,
  np.arange(6)[::-1]+offset,
  color=color,marker=mark,s=49,
  edgecolors='white',linewidth=.4,
  label=label,zorder=4
 )
ax.axvline(
 -np.log10(.05),color=P.NEGATIVE,
 ls='--',label='FDR q = 0.05'
)
ax.set_yticks(np.arange(6)[::-1],[i[1] for i in outcomes])
ax.set_xlim(-.04,1.55)
ax.set_xlabel('−log₁₀(exact Benjamini–Hochberg q)')
ax.set_ylabel('Structural outcome')
ax.legend(
 frameon=False,bbox_to_anchor=(.5,1.02),
 loc='lower center',ncol=4,fontsize=8
)

for ax in axs.flat:
 ax.grid(axis='x',alpha=.16)
 ax.set_axisbelow(True)

render(fig,'S3')
