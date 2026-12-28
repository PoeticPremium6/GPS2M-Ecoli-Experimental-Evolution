"""Portable rendering from the checked source tables using the GPS-2M plotting functions."""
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
        plot.savefig(F/('supplementary' if tag.startswith('S') else 'main')/('Figure_'+tag+'.'+ext),dpi=270,bbox_inches='tight',pad_inches=.16)
    plt.close(plot)
    print('Rendered '+tag,flush=True)

PURPLE=CATEGORY_PURPLE; DEEP='#3D1C62'; VIOLET=CATEGORY_VIOLET; LAVENDER='#DAC6E8'
ORANGE=CATEGORY_TEAL; GOLD=CATEGORY_TEAL_LIGHT; LIGHT='#F4EFF8'; INK=PALETTE_INK; MUTED='#696479'
PALE='#E5E1EA'; WHITE='#FFFFFF'
plt.rcParams.update({
  'font.family':'DejaVu Sans', 'font.size':10.5, 'axes.labelsize':11.5,
  'axes.edgecolor':'#BEB8C6', 'axes.labelcolor':INK,
  'xtick.color':INK, 'ytick.color':INK, 'savefig.facecolor':'white',
  'figure.facecolor':'white','axes.spines.top':False,'axes.spines.right':False,
  'svg.fonttype':'none','pdf.fonttype':42,'axes.axisbelow':True
})

def grid(ax,orient='x'):
 ax.grid(axis=orient,color='#CFC9D5',lw=.7,alpha=.55)
 ax.tick_params(axis='both',length=0,pad=7)

def panel_tag(ax,label):
 ax.text(0 if label=='D' else -.13,1.065,label,transform=ax.transAxes,fontsize=17,weight='bold',
         ha='left',va='bottom',color=DEEP)

def draw_a(ax, tiers):
 labels=['Primary candidate','Extended sensitivity','Held / unresolved']
 keys=['primary_candidate','extended_sensitivity_candidate','held_historical_or_unresolved']
 vals=np.array([int(tiers[k]) for k in keys]);total=int(sum(vals)); perc=100*vals/total
 y=np.arange(3)
 ax.barh(y,perc,color=[PURPLE,VIOLET,ORANGE],height=.56)
 ax.invert_yaxis();ax.set_yticks(y,labels)
 ax.set_xlim(0,60);ax.set_xticks(np.arange(0,61,10))
 ax.set_xticklabels([f'{x}%' for x in range(0,61,10)])
 ax.set_xlabel('Share of public-ALE candidate records (%)')
 ax.set_ylabel('Reconciliation tier')
 for yi,(n,p) in enumerate(zip(vals,perc)):
  ax.text(p+.8,yi,f'{n:,} ({p:.1f}%)',va='center',ha='left',fontsize=10.1,
          color=INK,fontweight='medium')
 grid(ax,'x')


def draw_b(ax,qc):
 d=qc['observed_coordinate_validation']
 data=[]
 for name,prefix,total in [('Public ALE','public_ALE_primary',553),('LTEE','LTEE',1359)]:
  a=int(d[f'{prefix}|validated_exact']);b=int(d[f'{prefix}|discordant_SIFTS']);c=int(d[f'{prefix}|unmapped_SIFTS'])
  assert a+b+c==total
  data.append((name,total,a,b,c))
 y=np.arange(2)
 for i,(name,total,a,b,c) in enumerate(data):
  left=0
  for n,color in [(a,PURPLE),(b,ORANGE),(c,VIOLET)]:
   ax.barh(i,100*n/total,left=left,color=color,height=.49)
   left+=100*n/total
  ax.text(47,i,f'{a:,}/{total:,} exact  ({100*a/total:.1f}%)',ha='center',va='center',
          color='white',fontweight='bold',fontsize=10.2)
  ax.text(100.7,i,f'{b} discordant · {c} unmapped',ha='left',va='center',fontsize=9.4,color=INK)
 ax.set_xlim(0,140);ax.set_xticks([0,20,40,60,80,100]);ax.set_xticklabels([f'{x}%' for x in [0,20,40,60,80,100]])
 ax.set_yticks(y,[a[0] for a in data]);ax.invert_yaxis()
 ax.set_xlabel('Structural site strata by mapping status (%)')
 ax.set_ylabel('Analysis cohort')
 grid(ax,'x')
 ax.legend(handles=[Line2D([0],[0],marker='s',linestyle='',color=c,markersize=8,label=l)
            for l,c in [('Exact SIFTS',PURPLE),('Discordant',ORANGE),('Unmapped',VIOLET)]],
           loc='upper left',bbox_to_anchor=(0,-.25),frameon=False,ncol=3,fontsize=9.5,
           handletextpad=.3,columnspacing=.9)
 return data


def draw_c(ax,cohort):
 scenarios=[
  ('primary_exact_SIFTS','Exact SIFTS'),
  ('sensitivity_all_public_structure','All public-structure'),
  ('sensitivity_exact_excluding_LTEE_named','Exact, exclude LTEE-named')]
 data=[]
 for key,label in scenarios:
  d=cohort.set_index('cohort').loc[key]
  pairs=[('Structural sites',int(d['metal_near8_sites']),int(d['sites']),PURPLE,'o',-.13),
         ('Mapped proteins',int(d['metal_near8_proteins']),int(d['proteins']),ORANGE,'s',.13)]
  for typ,hits,total,color,marker,offset in pairs:
   pct=100*hits/total
   data.append((key,label,typ,hits,total,pct))
   y=scenarios.index((key,label))+offset
   ax.hlines(y,0,pct,color=color,lw=4.2,alpha=.26,zorder=2)
   ax.scatter(pct,y,c=color,marker=marker,s=86,zorder=4,
              edgecolors='white',linewidths=.9)
   ax.text(pct+.19,y,f'{hits}/{total:,}',ha='left',va='center',fontsize=9.5,color=INK)
 ax.set_yticks(range(3),[s[1] for s in scenarios]);ax.invert_yaxis()
 ax.set_xlim(0,8.5);ax.set_xticks(np.arange(0,9,2))
 ax.set_xticklabels([f'{n}%' for n in np.arange(0,9,2)])
 ax.set_xlabel('Observed metal-near representation ≤8 Å (%)')
 ax.set_ylabel('Public-ALE selection scenario')
 grid(ax,'x')
 ax.legend(handles=[
    Line2D([0],[0],marker='o',color=PURPLE,linestyle='',markersize=7,label='Structural sites'),
    Line2D([0],[0],marker='s',color=ORANGE,linestyle='',markersize=7,label='Mapped proteins')],
    loc='upper right',bbox_to_anchor=(1,1.16),ncol=2,frameon=False,fontsize=9)
 return data


def draw_d(ax,label_audit):
 allvals={}
 for name,color,marker in [('Public ALE',PURPLE,'o'),('LTEE',ORANGE,'s')]:
  freq=label_audit[name]['sites_per_label_frequency']
  vals=sorted([int(n) for n,c in freq.items() for _ in range(int(c))],reverse=True)
  total=sum(vals)
  nsites=int(label_audit[name]['parsed_sites'])
  top5=sum(vals[:5])/total
  assert len(vals)==int(label_audit[name]['recorded_labels'])
  allvals[name]=dict(vals=vals,total=total,top5=top5,nsites=nsites)
  ax.plot(np.arange(1,len(vals)+1),vals,linestyle='-',linewidth=2,
          marker=marker,markersize=4.7,color=color,
          label=f'{name}: {len(vals)} labels, {total:,} associations')
 ax.set_yscale('log')
 ax.set_xlim(.6,32.2);ax.set_ylim(.75,900)
 ax.set_xticks([1,5,10,15,20,25,30])
 ax.set_xlabel('Recorded experiment/population label rank (descending)')
 ax.set_ylabel('Structural site–label associations (count, log scale)')
 grid(ax,'y')
 ax.legend(loc='upper right',fontsize=9.5,frameon=False)
 # Label concentration is retained in the source CSV, not annotated inside the panel.
 return allvals



tier=load('F1_A*').set_index('reconciliation_tier').candidate_records.to_dict()
qc={'observed_coordinate_validation':{}}
for v in load('F1_B*').itertuples():
    a='public_ALE_primary' if v.cohort=='Public ALE' else 'LTEE'
    b={'Exact':'validated_exact','Discordant':'discordant_SIFTS','Unmapped':'unmapped_SIFTS'}[v.mapping_status]
    qc['observed_coordinate_validation'][a+'|'+b]=v.site_strata
records=[]
for k,g in load('F1_C*').groupby('source_selection'):
    a=g.set_index('counting_unit')
    records.append([k,*[a.loc[v,j] for v in ['structural_sites','mapped_proteins'] for j in ['metal_near_8A','eligible_denominator']]])
cohort=pd.DataFrame(records,columns=['cohort','metal_near8_sites','sites','metal_near8_proteins','proteins'])
audit={'recorded_label_audit':{k:dict(sites_per_label_frequency=Counter(g.site_label_associations),parsed_sites=553 if k=='Public ALE' else 1359,recorded_labels=len(g)) for k,g in load('F1_D*').groupby('cohort')}}
fig=plt.figure(figsize=(17.3,11.2))
gs=fig.add_gridspec(2,2,left=.165,right=.97,top=.925,bottom=.09,wspace=.41,hspace=.55,
                    height_ratios=[.95,1.08])
axs=[fig.add_subplot(gs[i,j]) for i in range(2) for j in range(2)]
for label,ax in zip('ABCD',axs):panel_tag(ax,label)
draw_a(axs[0],tier);draw_b(axs[1],qc);draw_c(axs[2],cohort);label_data=draw_d(axs[3],audit['recorded_label_audit'])
render(fig,'1')
