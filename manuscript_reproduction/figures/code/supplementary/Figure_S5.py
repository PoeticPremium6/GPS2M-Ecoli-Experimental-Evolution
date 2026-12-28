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

boot,rpob,shared=[load('S05_'+k+'.csv') for k in ['bootstrap','RpoB','shared_proteins']]
def label(ax,letter):
    ax.text(-.13,1.05,letter,transform=ax.transAxes,
            fontsize=14,fontweight="bold",color=P.INK)
    ax.spines[["top","right"]].set_visible(False)

order=[
    "interface_contact_5a",
    "interface_near_8a",
    "transition_metal_near_8a",
    "metal_adjacent_interface_8a",
    "metal_adjacent_interface_10a",
    "direct_transition_contact_3a"
]
names=[
    "Interface ≤5 Å",
    "Interface ≤8 Å",
    "Metal ≤8 Å",
    "Contact + metal ≤8 Å",
    "Contact + metal ≤10 Å",
    "Metal ≤3 Å"
]

assert np.allclose(boot.observed/boot.expected,
                   boot.enrichment_ratio,rtol=1e-6)
assert (boot.bootstrap_draws==5000).all()
assert not shared.confirmatory_difference_tested.any()

fig,axs=plt.subplots(2,2,figsize=(13.6,10.4),layout="constrained")
for ax,letter in zip(axs.flat,"ABCD"):label(ax,letter)

for ax,cohort in zip(axs[0],["Public ALE","LTEE"]):
    d=boot.set_index(["cohort","outcome"]).loc[
        [(cohort,o) for o in order]].reset_index()
    for i,r in d.iterrows():
        ax.plot([r.cluster_CI_low,r.cluster_CI_high],
                [i-.12,i-.12],color=P.CATEGORY_PURPLE,lw=2.5)
        ax.plot([r.protein_CI_low,r.protein_CI_high],
                [i+.12,i+.12],color=P.CATEGORY_TEAL,lw=2.5)
        ax.scatter(r.enrichment_ratio,i,color=P.INK,marker="D",s=26,zorder=5)
    ax.axvline(1,color=P.GREY,linestyle="--")
    ax.set_yticks(range(6),names)
    ax.invert_yaxis()
    ax.set_xlim(0,4)
    ax.set_xlabel("Observed / matched-expected ratio")
    ax.set_ylabel(f"{cohort} structural outcome")
    ax.legend(handles=[
        Line2D([],[],color=P.CATEGORY_PURPLE,lw=2,label="Label resampling"),
        Line2D([],[],color=P.CATEGORY_TEAL,lw=2,label="Protein resampling"),
        Line2D([],[],color=P.INK,marker="D",linestyle="",label="Estimate")
    ],frameon=False,ncol=2,loc="lower center",bbox_to_anchor=(.5,1.02))

ax=axs[1,0]
r=rpob.set_index("cohort").loc[["Public ALE","LTEE"]]
for i,(_,v) in enumerate(r.iterrows()):
    ax.plot([v.overall_enrichment,v.enrichment_excluding_RpoB],
            [i,i],color=[P.CATEGORY_PURPLE,P.CATEGORY_TEAL][i],lw=3)
    ax.scatter(v.overall_enrichment,i,color=P.INK,s=56)
    ax.scatter(v.enrichment_excluding_RpoB,i,
               marker="s",color=P.CATEGORY_GREY,s=56)
ax.axvline(1,color=P.GREY,linestyle="--")
ax.set_yticks([0,1],["Public ALE","LTEE"])
ax.invert_yaxis()
ax.set_xlim(.93,1.24)
ax.set_xlabel("Observed / expected at 8 Å")
ax.set_ylabel("Cohort")
ax.legend(handles=[
    Line2D([],[],marker="o",linestyle="",color=P.INK,label="All proteins"),
    Line2D([],[],marker="s",linestyle="",color=P.CATEGORY_GREY,
           label="Without RpoB")
],frameon=False,ncol=2,loc="lower center",bbox_to_anchor=(.5,1.02))

ax=axs[1,1]
d=shared[shared.scope=="shared_proteins"].copy()
assert len(d)==12
for scenario,offset,color,marker,legend in [
    ("all_primary_ALE",-.14,P.CATEGORY_PURPLE,"o","Primary ALE"),
    ("exclude_explicit_LTEE_named_ALE",.14,P.CATEGORY_TEAL,
     "s","Exclude LTEE-named ALE")
]:
    part=d.set_index(["scenario","outcome"]).loc[
        [(scenario,o) for o in order]].reset_index()
    for i,v in part.iterrows():
        y=i+offset
        ax.plot([v.paired_protein_CI_low,v.paired_protein_CI_high],
                [y,y],color=color,lw=1.8)
        ax.scatter(v.ALE_minus_LTEE_enrichment,y,color=color,
                   marker=marker,s=33,zorder=5)
ax.axvline(0,color=P.GREY,linestyle="--")
ax.set_yticks(range(6),names)
ax.invert_yaxis()
ax.set_xlim(-3.1,4.1)
ax.set_xlabel("ALE − LTEE ratio difference")
ax.set_ylabel("Structural outcome")
ax.legend(handles=[
    Line2D([],[],marker="o",color=P.CATEGORY_PURPLE,label="Primary ALE"),
    Line2D([],[],marker="s",color=P.CATEGORY_TEAL,
           label="Exclude LTEE-named ALE")
],frameon=False,loc="lower center",bbox_to_anchor=(.5,1.02))

render(fig,'S5')
