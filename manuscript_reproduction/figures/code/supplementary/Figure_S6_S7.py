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

METHODS=['deposited_11g_log2_effect','raw_11g_log2_effect','loess040_mapped_log2_effect','loess040_all_log2_effect','floor10_loess040_mapped_log2_effect','floor10_loess040_all_log2_effect','floor10_loess040_all_filter40_log2_effect','floor10_loess040_all_filter70_log2_effect']
SHORT=['Deposited','Raw','LOWESS mapped','LOWESS all','Floor+mapped','Floor+all','Floor + ≥40','Floor + ≥70']
contrast_order=[('GPL1246','wild_type_anaerobic_nitrate_vs_wild_type_anaerobic_no_acceptor','1246 · Nitrate'),('GPL1246','wild_type_anaerobic_nitrite_vs_wild_type_anaerobic_no_acceptor','1246 · Nitrite'),('GPL3051','wild_type_anaerobic_nitrate_vs_wild_type_anaerobic_no_acceptor','3051 · Nitrate'),('GPL3051','wild_type_anaerobic_nitrite_vs_wild_type_anaerobic_no_acceptor','3051 · Nitrite'),('GPL3051','delta_narXL_nitrite_vs_wild_type_nitrite','3051 · ΔnarXL'),('GPL3051','delta_narXLP_nitrite_vs_wild_type_nitrite','3051 · ΔnarXLP')]
s06a,s06b,s06c,s06d,s07a,s07b,s07c,s07d=[load('S0'+str(n)+'_'+tag+'*.csv') for n in (6,7) for tag in 'ABCD']
g=s06d
c=s07a
def check(ok,msg):
 if not ok:raise ValueError(msg)
col={'GPL1246':P.CATEGORY_PURPLE,'GPL3051':P.CATEGORY_TEAL,'mrna':P.CATEGORY_PURPLE,'protein':P.CATEGORY_TEAL}
contrast_labels={'gluconate':'Gluconate','glycerol':'Glycerol','lactate':'Lactate','highMg':'High Mg','lowMg':'Low Mg','highNa':'High Na'}
co=['gluconate','glycerol','lactate','highMg','lowMg','highNa']

def clean(ax,letter):
 ax.spines[['top','right']].set_visible(False)
 ax.text(-.12,1.06,letter,fontsize=14,fontweight='bold',color=P.INK,transform=ax.transAxes)
 ax.grid(axis='y',alpha=.14);ax.set_axisbelow(True)

f,axs=plt.subplots(2,2,figsize=(14.5,10.5),layout='constrained')
for i,ax in enumerate(axs.flat):clean(ax,'ABCD'[i])
# A method magnitude differences
ax=axs[0,0]
for p in ['GPL1246','GPL3051']:
 d=s06a[s06a.platform==p].set_index('processing_method').loc[METHODS[1:]]
 ax.plot(range(7),d.median_abs_effect_shift,marker='o' if p=='GPL1246' else 's',color=col[p],lw=2,label=p)
ax.set_xticks(range(7),SHORT[1:],rotation=35,ha='right');ax.set_xlabel('Processing method');ax.set_ylabel('Median absolute shift (log₂)');ax.legend(frameon=False,loc='lower right')
# B nitrate paired effect comparison
ax=axs[0,1]; bounds=[]
for p in ['GPL1246','GPL3051']:
 d=s06b[s06b.platform==p]; mk='o' if p=='GPL1246' else 's'
 for _,r in d.iterrows():
  x=float(r[METHODS[0]]);y=float(r[METHODS[3]])
  shade=P.POSITIVE if y>0 else P.NEGATIVE if y<0 else P.GREY
  ax.scatter(x,y,facecolors=shade,edgecolors='white',linewidth=.5,s=48,marker=mk)
  bounds.extend([x,y])
lim=max(1.3,float(np.nanmax(np.abs(bounds)))*1.13)
ax.plot([-lim,lim],[-lim,lim],ls='--',lw=1,color=P.GREY)
ax.axhline(0,color='#B7B0BC',lw=.6);ax.axvline(0,color='#B7B0BC',lw=.6)
ax.set(xlim=(-lim,lim),ylim=(-lim,lim),xlabel='Deposited nitrate-response effect (log₂)',ylabel='LOWESS-all nitrate-response effect (log₂)')
ax.legend(handles=[Line2D([],[],ls='',marker='o',color=P.INK,label='GPL1246'),Line2D([],[],ls='',marker='s',color=P.INK,label='GPL3051')],frameon=False,loc='upper left')
platform_key=ax.get_legend()
ax.add_artist(platform_key)
ax.legend(handles=[Line2D([],[],ls='',marker='o',color=c,label=l) for c,l in [(P.POSITIVE,'Positive (>0)'),(P.NEGATIVE,'Negative (<0)'),(P.GREY,'Zero')]],frameon=False,loc='lower right',fontsize=8,title='LOWESS sign',title_fontsize=8.5)
# C method direction disagreement
ax=axs[1,0]
for p in ['GPL1246','GPL3051']:
 d=s06c[s06c.platform==p].set_index('processing_method').loc[METHODS[1:]]
 ax.plot(range(7),100*d.discordant_fraction,marker='o' if p=='GPL1246' else 's',color=col[p],lw=2,label=p)
ax.set_xticks(range(7),SHORT[1:],rotation=35,ha='right');ax.set_xlabel('Processing method');ax.set_ylabel('Direction differs from deposited (%)');ax.set_ylim(bottom=0);ax.legend(frameon=False,loc='lower right')
# D all genes x 6 contrast/platform contexts
ax=axs[1,1];genes=sorted(g.gene_symbols.unique());mat=np.full((17,6),np.nan);miss=np.zeros((17,6),dtype=int)
for j,(p,ct,lab) in enumerate(contrast_order):
 for i,gene in enumerate(genes):
  r=s06d[(s06d.platform==p)&(s06d.contrast==ct)&(s06d.gene_symbols==gene)]
  check(len(r)==1,f'GEO cell {p} {ct} {gene}')
  mat[i,j]=r.iloc[0].concordant_fraction
  miss[i,j]=8-int(r.iloc[0].n_methods)
im=ax.imshow(mat,cmap=P.SEQUENTIAL_PURPLE,vmin=0,vmax=1,aspect='auto')
ax.set_xticks(range(6),[x[2] for x in contrast_order],rotation=32,ha='right',fontsize=8);ax.set_yticks(range(17),genes,fontsize=8);ax.set_xlabel('Platform and source-defined contrast');ax.set_ylabel('Target gene')
for i,j in zip(*np.where(miss>0)):ax.scatter(j,i,s=43,marker='o',facecolors='white',edgecolors=P.INK,linewidths=1.2,zorder=5)
cb=f.colorbar(im,ax=ax,fraction=.043,pad=.025);cb.set_label('Fraction of available methods matching deposited sign')
render(f,'S6')

f,axs=plt.subplots(2,2,figsize=(14.5,10.3),layout='constrained')
for i,ax in enumerate(axs.flat):clean(ax,'ABCD'[i])
# A per-gene magnitude shifts
ax=axs[0,0];genes=sorted(c.gene_name.unique());yy=np.arange(len(genes))
for mode,off,mark in [('mrna',-.14,'o'),('protein',.14,'s')]:
 d=s07a[s07a.dataType==mode].set_index('gene_name').loc[genes]
 x=d.median_absolute_log2_shift.to_numpy(); low=d.q10.to_numpy();hi=d.q90.to_numpy()
 ax.hlines(yy+off,low,hi,color=col[mode],linewidth=2.3)
 ax.scatter(x,yy+off,color=col[mode],marker=mark,s=42,label='RNA' if mode=='mrna' else 'Protein',zorder=4)
ax.set_yticks(yy,genes);ax.invert_yaxis();ax.set_xlabel('Median absolute shift (log₂)');ax.set_ylabel('Gene (12 contrasts per assay)');ax.legend(frameon=False,loc='upper right')
# B reversal counts
ax=axs[0,1];x=np.arange(6);w=.36
for mode,off in [('mrna',-w/2),('protein',w/2)]:
 d=s07b[s07b.dataType==mode].set_index('contrast').loc[co]
 ax.bar(x+off,d.n_sign_flip,width=w,color=col[mode],label='RNA' if mode=='mrna' else 'Protein')
ax.set_xticks(x,[contrast_labels[k] for k in co],rotation=30,ha='right');ax.set_xlabel('Source-defined contrast');ax.set_ylabel('Sign changes (of 18)');ax.legend(frameon=False,loc='upper left')
# C significance switch gain/loss
ax=axs[1,0];labs=[];y=[];gain=[];loss=[];available=[]
for ct in co:
 for mode in ['mrna','protein']:
  r=s07c[(s07c.contrast==ct)&(s07c.dataType==mode)].iloc[0]
  labs.append(f"{contrast_labels[ct]} · {'RNA' if mode=='mrna' else 'Protein'}");gain.append(r.significance_gained_n);loss.append(r.significance_lost_n);available.append(r.available_n)
yp=np.arange(12)
ax.barh(yp,gain,color=P.CATEGORY_PURPLE,height=.62,label='Gained P < 0.05')
ax.barh(yp,[-v for v in loss],color=P.CATEGORY_TEAL,height=.62,label='Lost P < 0.05')
ax.axvline(0,lw=.8,color=P.GREY);ax.set_yticks(yp,labs,fontsize=7.7);ax.invert_yaxis()
ax.set_xlabel('Change in significant calls (n)');ax.set_ylabel('Contrast and modality');ax.legend(frameon=False,loc='lower right',ncol=2,fontsize=7.7)
# D shift vs starting magnitude
ax=axs[1,1]
for mode in ['mrna','protein']:
 d=s07d[s07d.dataType==mode]
 sub=d[~d.sign_flip_calculated]
 ax.scatter(sub.abs_primary_effect,sub.abs_effect_delta,marker='o' if mode=='mrna' else 's',s=23,color=col[mode],alpha=.45,label='RNA' if mode=='mrna' else 'Protein')
 sub=d[d.sign_flip_calculated]
 ax.scatter(sub.abs_primary_effect,sub.abs_effect_delta,marker='o' if mode=='mrna' else 's',s=55,facecolors='white',edgecolors=col[mode],linewidths=1.5,zorder=6)
ax.set_xlabel('|Primary-model effect| (log₂)');ax.set_ylabel('|Growth-adjusted − primary| (log₂)');ax.legend(frameon=False,loc='upper right')
render(f,'S7')
