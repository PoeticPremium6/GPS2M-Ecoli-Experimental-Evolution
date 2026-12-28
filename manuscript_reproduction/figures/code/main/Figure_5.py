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

g=pd.read_csv(next((F.parent/'tables').glob('Table_S9_*')),sep='\t')
f=pd.read_csv(F.parent/'tables/support/S9_BTS5_ranges.tsv',sep='\t')
ids=['aerobic_glucose_reference','anaerobic_glucose','anaerobic_glucose_nitrate',
     'anaerobic_glucose_formate_nitrate','anaerobic_formate_nitrate']
labels=['Aerobic glucose','Anaerobic glucose','Glucose + nitrate',
        'Glucose + formate + nitrate','Formate + nitrate']
colors=[CATEGORY_PURPLE,'#6F3F9C',CATEGORY_VIOLET,CATEGORY_TEAL,'#7F7987']
col=dict(zip(ids,colors)); short=dict(zip(ids,['Aerobic glucose','Anaerobic glucose',
    'Anaerobic glucose + nitrate','Anaerobic glucose + formate + nitrate','Anaerobic formate + nitrate']))
ink=PALETTE_INK; purple=CATEGORY_PURPLE; purple_lt=CATEGORY_VIOLET; gold=CATEGORY_TEAL; gray='#746D78'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9.0,'axes.labelsize':10.4,
                     'xtick.labelsize':8.7,'ytick.labelsize':8.5,'legend.fontsize':8.0,
                     'axes.linewidth':.85,'axes.edgecolor':'#7D7085',
                     'axes.labelcolor':ink,'xtick.color':ink,'ytick.color':ink,
                     'pdf.fonttype':42,'ps.fonttype':42})
def clean(ax,grid=None):
    ax.spines['top'].set_visible(False);ax.spines['right'].set_visible(False)
    ax.tick_params(length=3.5,width=.8)
    if grid: ax.grid(axis=grid,color='#ECE8F1',lw=.8,zorder=0);ax.set_axisbelow(True)

def label_panel(ax,t):
    ax.text(-.10,1.06,t,transform=ax.transAxes,fontsize=14,weight='bold',color=ink,va='bottom')

def a(ax):
    clean(ax,'y'); rows=[]
    for med in ids:
        sub=g[g.condition_id.eq(med)].sort_values('guanine_uptake_limit')
        zero=sub.loc[sub.guanine_uptake_limit.eq(0),'baseline_growth'].iloc[0]
        assert zero>0
        x=np.arange(3)
        gains=100*(sub.baseline_growth.to_numpy()/zero-1)
        assert np.max(np.abs(gains))<100
        ax.plot(x,gains,color=col[med],lw=2.4,marker='o',ms=6,zorder=4)
        for j,r in enumerate(sub.itertuples(index=False)):
            rows.append(dict(medium=med,guanine_cap=float(r.guanine_uptake_limit),
               WT_growth=float(r.baseline_growth),growth_no_guanine=float(zero),
               WT_guanine_growth_benefit_percent=float(gains[j])))
    ax.set_xticks([0,1,2],['0','1','10'])
    ax.set_xlim(-.15,2.15);ax.set_ylim(-.5,24)
    ax.set_yticks([0,5,10,15,20])
    ax.set_xlabel('Permitted guanine uptake cap (model flux units)')
    ax.set_ylabel('WT growth increase vs cap 0 (%)')
    label_panel(ax,'A')
    return pd.DataFrame(rows)

def bb(ax):
    clean(ax,'x');rows=[]
    marker={0.:'o',1.:'s',10.:'^'}
    offset={0.:-.23,1.:0,10.:.23}
    for i,med in enumerate(ids):
        sub=g[g.condition_id.eq(med)]
        for r in sub.itertuples(index=False):
            cap=float(r.guanine_uptake_limit);y=i+offset[cap]
            ax.plot([r.GUAD_FVA99_min,r.GUAD_FVA99_max],[y,y],color=col[med],
                    alpha=.65,lw=2.7,solid_capstyle='round',zorder=2)
            ax.scatter([r.pFBA_GUAD_flux],[y],marker=marker[cap],c=[col[med]],
                       s=55,edgecolors='white',linewidths=.8,zorder=4)
            rows.append(dict(medium=med,cap=cap,FVA_99_min=r.GUAD_FVA99_min,
                         FVA_99_max=r.GUAD_FVA99_max,pFBA_GUAD_flux=r.pFBA_GUAD_flux))
    ax.set_xlim(-.4,10.7);ax.set_xticks([0,2,4,6,8,10]);ax.set_ylim(4.6,-.62)
    ax.set_yticks(range(5),labels)
    ax.set_xlabel('GUAD flux (model flux units)')
    ax.set_ylabel('Model medium')
    handles=[Line2D([0],[0],lw=0,marker=marker[c],color=purple,ms=6.5,label='Cap '+str(int(c))) for c in [0.,1.,10.]]
    handles.append(Line2D([0],[0],color=gray,lw=2.6,label='99%-optimal FVA'))
    ax.legend(handles=handles,loc='lower left',bbox_to_anchor=(0,1.015),ncol=4,
              frameon=False,handletextpad=.3,columnspacing=.8,borderaxespad=0,fontsize=7.8)
    label_panel(ax,'B')
    return pd.DataFrame(rows)

def c(ax):
    clean(ax,'y'); rows=[]
    # Biotin-synthase flux is coupled to biomass by the model.
    # Solver tolerance lines are scale references, not formal feasibility cutoffs.
    xline=np.linspace(.012,.87,100)
    ax.plot(xline,2e-6*xline,color='#A09AA6',ls='--',lw=1.55,zorder=1)
    ax.axhline(1e-7,ls=':',lw=1.55,color=CATEGORY_TEAL,zorder=1)
    ax.axhline(1e-8,ls=':',lw=1.35,color='#9874B6',zorder=1)
    for med in ids:
        opt=f[(f.condition_id==med)&np.isclose(f.fraction_of_optimum,1)].iloc[0]
        near=f[(f.condition_id==med)&np.isclose(f.fraction_of_optimum,.99)].iloc[0]
        x=float(opt.baseline_growth); y=float(opt.maximum_flux)
        ax.scatter([x],[y],s=76,c=[col[med]],edgecolors='white',lw=.8,zorder=4)
        rows.append(dict(medium=med,baseline_growth=x,optimal_BTS5_flux=y,
                         BTS5_FVA99_min=near.minimum_flux,
                         BTS5_FVA99_max=near.maximum_flux,
                         BTS5_per_growth_ratio=y/x))
    ax.set_yscale('log');ax.set_ylim(6e-9,4e-6)
    ax.set_xlim(-.02,.88)
    ax.set_xticks([0,.2,.4,.6,.8]);
    ax.set_yticks([1e-8,1e-7,1e-6],['10⁻⁸','10⁻⁷','10⁻⁶'])
    ax.set_xlabel('Baseline predicted growth (model biomass units)')
    ax.set_ylabel('Optimal BTS5 flux (model flux units)')
    handles=[Line2D([0],[0],color=gray,ls='--',lw=1.55,label='Biomass-coupled model demand'),
             Line2D([0],[0],color=CATEGORY_TEAL,ls=':',lw=1.8,label='Tolerance 10⁻⁷'),
             Line2D([0],[0],color='#9874B6',ls=':',lw=1.8,label='Tolerance 10⁻⁸')]
    ax.legend(handles=handles,loc='lower left',bbox_to_anchor=(0,1.015),ncol=3,
              frameon=False,columnspacing=.8,borderaxespad=0,fontsize=7.4)
    label_panel(ax,'C')
    return pd.DataFrame(rows)

def d(ax):
    clean(ax,'x');rows=[]
    cap_col={1.0:gold,10.0:purple};offset={1.0:-.12,10.0:.12}; marker={1.0:'o',10.0:'s'}
    for i,med in enumerate(ids):
        sub=g[g.condition_id.eq(med)]
        g0=float(sub.loc[sub.guanine_uptake_limit.eq(0),'baseline_growth'].iloc[0])
        for cap in [1.0,10.0]:
            r=sub[sub.guanine_uptake_limit.eq(cap)].iloc[0]
            gain=float(r.baseline_growth)-g0
            dep=float(r.baseline_growth-r.GUAD_geneKO_growth)
            if gain<=1e-10: raise ValueError('Nonpositive guanine gain')
            frac=100*dep/gain
            if frac < -1e-6 or frac >100+1e-6: raise ValueError('Invalid benefit share')
            y=i+offset[cap]
            total=100*dep/float(r.baseline_growth)
            if not np.allclose([total,frac],100*np.array([r.GUAD_geneKO_growth_loss_fraction,r.fraction_of_benefit_lost]),atol=1e-8,rtol=0):
                raise ValueError('Growth denominators do not reconcile')
            ax.plot([total,frac],[y,y],color=cap_col[cap],lw=1.6,alpha=.8,zorder=2)
            ax.scatter([total],[y],marker=marker[cap],s=56,facecolors='white',edgecolors=cap_col[cap],lw=1.5,zorder=5)
            for x,v in [(1.15,total),(1.39,frac)]:
                ax.text(x,y,f'{v:.2f}',transform=ax.get_yaxis_transform(),ha='right',va='center',size=8.5,color=cap_col[cap])
            ax.scatter([frac],[y],marker=marker[cap],s=72,c=[cap_col[cap]],
                       edgecolors='white',lw=.7,zorder=4)
            rows.append(dict(medium=med,guanine_cap=cap,WT_growth=float(r.baseline_growth),
                             KO_growth=float(r.GUAD_geneKO_growth),growth_cap0=g0,
                             guanine_growth_gain=gain,GUAD_dependent_growth_gain=dep,
                             GUAD_dependent_share_of_guanine_benefit_percent=frac,
                             GUAD_independent_share_of_guanine_benefit_percent=100-frac))
    box=ax.get_position()
    ax.set_position([box.x0,box.y0,box.width*.73,box.height])
    for x,label in [(1.15,'Total'),(1.39,'Gain')]:
        ax.text(x,1.05,label,transform=ax.transAxes,ha='right',weight='bold',fontsize=8.3)
    ax.set_xlim(-4,101);ax.set_xticks([0,20,40,60,80,100]);ax.set_ylim(4.52,-.52)
    ax.set_yticks(range(5),labels)
    ax.set_xlabel('Predicted growth loss (%)')
    ax.set_ylabel('Model medium')
    handles=[Line2D([0],[0],marker=marker[cap],color=cap_col[cap],lw=0,ms=6.9,label='Cap '+str(int(cap))) for cap in [1.,10.]]
    ax.legend(handles=handles,loc='lower left',bbox_to_anchor=(0,1.015),ncol=2,
              frameon=False,borderaxespad=0,columnspacing=1.0,fontsize=7.8)
    ax.text(.5,-.295,'Open symbols   % of total growth      Filled symbols   % of guanine gain',
            fontsize=8.0,ha='center',transform=ax.transAxes)
    label_panel(ax,'D')
    return pd.DataFrame(rows)

plotters=[('A',a),('B',bb),('C',c),('D',d)]
fig,axes=plt.subplots(2,2,figsize=(17.5,10.5))
fig.patch.set_facecolor('white')
fig.subplots_adjust(left=.115,right=.975,top=.87,bottom=.10,hspace=.52,wspace=.85)
plotdata={}
for (name,fn),ax in zip(plotters,axes.flat):
    plotdata[name]=fn(ax)

medhandles=[Line2D([0],[0],color=col[i],marker='o',lw=2,ms=5.5,label=short[i]) for i in ids]
fig.legend(handles=medhandles,loc='upper center',bbox_to_anchor=(.55,.984),ncol=3,
           frameon=False,columnspacing=1.7,handletextpad=.4,fontsize=8.65)
render(fig,'5')
