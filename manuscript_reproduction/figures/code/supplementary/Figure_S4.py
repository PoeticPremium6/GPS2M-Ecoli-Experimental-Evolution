from release_ids import release_tag
from pathlib import Path
import hashlib, json, sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

import gps2m_palette as P
P.apply_style(plt)
f=Path(__file__).resolve().parents[2]
status=pd.read_csv(next((f/'source_data').rglob('S04_mapping_status.csv')))
atomic=pd.read_csv(next((f/'source_data').rglob('S04_atomic_candidates.csv')))
def label(ax,letter):
    ax.text(-.13,1.05,letter,transform=ax.transAxes,
            fontsize=14,fontweight="bold",color=P.INK)
    ax.spines[["top","right"]].set_visible(False)

# Categorical metal identity, using the structure figure's purple/gold palette.
colors={"ZN":"#D5A214","FE":"#956009","CO":"#69418B",
        "MG":"#A28DB6","MN":"#422662"}

fig,axs=plt.subplots(2,2,figsize=(13.4,10),layout="constrained")
for ax,letter in zip(axs.flat,"ABCD"):label(ax,letter)

ax=axs[0,0]
left=np.zeros(2)
for col,color in [("exact",P.CATEGORY_PURPLE),
                  ("discordant",P.CATEGORY_VIOLET),
                  ("unmapped",P.CATEGORY_GREY)]:
    vals=status[col].to_numpy()
    ax.barh(range(2),vals,left=left,color=color,label=col.capitalize())
    left+=vals
ax.set_yticks(range(2),status.cohort)
ax.invert_yaxis()
ax.set_xlabel("Observed structural sites (n)")
ax.set_ylabel("Evolutionary cohort")
ax.legend(frameon=False,ncol=3,loc="lower center",
          bbox_to_anchor=(.5,1.02))

ax=axs[0,1]
for i,r in atomic.iterrows():
    color=colors[r.nearest_metal_element]
    ax.plot([0,r.nearest_metal_distance_A],[i,i],
            color="#DCD5E2",linewidth=1)
    ax.scatter(r.nearest_metal_distance_A,i,color=color,s=45,zorder=3)
ax.axvline(3,color=P.NEGATIVE,linestyle=":")
ax.axvline(8,color=P.CATEGORY_GREY,linestyle="--")
ax.set_yticks(range(10),atomic.label)
ax.invert_yaxis()
ax.set_xlim(0,11)
ax.set_xlabel("Nearest observed PDB metal atom (Å)")
ax.set_ylabel("Coordinate-verified mutation")
ax.legend(handles=[
    Line2D([],[],marker="o",linestyle="",color=c,label=k.title())
    for k,c in colors.items()
],frameon=False,ncol=5,loc="lower center",bbox_to_anchor=(.5,1.02))

ax=axs[1,0]
for _,r in atomic.iterrows():
    ax.scatter(r.nearest_same_chain_distance_A,
               r.nearest_other_chain_distance_A,
               color=colors[r.nearest_metal_element],
               marker="s" if r.nearest_other_chain else "o",s=45)
ax.plot([0,50],[0,50],linestyle="--",color=P.GREY)
ax.legend(handles=[Line2D([],[],marker=m,linestyle="",color=P.INK,label=lab) for m,lab in [("o","Same chain closer"),("s","Other chain closer")]],frameon=False,loc="lower right")
ax.set_xlim(0,49)
ax.set_ylim(0,49)
ax.set_xlabel("Nearest metal in mutation chain (Å)")
ax.set_ylabel("Nearest metal in other chains (Å)")

ax=axs[1,1]
for i,r in atomic.iterrows():
    ax.scatter(r.position_offset,i,
               color=colors[r.nearest_metal_element],marker="D",s=48)
ax.axvline(0,color=P.GREY,linestyle="--")
ax.set_yticks(range(10),atomic.label)
ax.invert_yaxis()
ax.set_xticks([0,1])
ax.set_xlim(-.5,1.5)
ax.set_xlabel("UniProt position − PDB residue number")
ax.set_ylabel("Exact SIFTS-mapped site")

for ext in ("png","svg","pdf"):fig.savefig(f/"supplementary"/("Figure_"+release_tag("S4")+"."+ext),dpi=300,bbox_inches="tight")
