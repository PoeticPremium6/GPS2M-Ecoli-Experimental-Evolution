from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
ROOT=Path(__file__).resolve().parents[3]
D=ROOT/"figures/source_data/main/Figure_4"
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":9,"axes.spines.top":False,"axes.spines.right":False,"figure.dpi":160,"savefig.dpi":400})
PURPLE="#6F4A8E"; GOLD="#D7A928"; TEAL="#2B7A78"; GREY="#77727C"; INK="#29252E"
fig,axs=plt.subplots(1,3,figsize=(12.7,4.6),layout="constrained")
for ax,letter in zip(axs,"ABC"):ax.text(-.15,1.05,letter,transform=ax.transAxes,fontsize=13,fontweight="bold",color=INK)
# A: source-reported/reconstructed GSE3591 effects; no inferential statistics.
a=axs[0];df=pd.read_csv(D/"Figure_4A_GSE3591_Stage11H.csv")
methods=[("deposited_11g_log2_effect","Deposited",GREY,"o"),("raw_11g_log2_effect","Raw reconstruction",GOLD,"s"),("loess040_all_log2_effect","LOWESS 40%",PURPLE,"D")]
rows=[(platform,gene) for platform in ["GPL1246","GPL3051"] for gene in ["narG","narH"]]
offsets=[-.22,0,.22]
for i,(platform,gene) in enumerate(rows):
 r=df[(df.platform==platform)&(df.gene_symbols==gene)].iloc[0]
 for j,(col,label,color,marker) in enumerate(methods):
  a.scatter(r[col],i+offsets[j],s=42,marker=marker,color=color,edgecolor="white",linewidth=.5,zorder=3)
a.axvline(0,color=GREY,lw=.8);a.set_yticks(range(4),[f"{g} · {p}" for p,g in rows]);a.invert_yaxis();a.set_xlim(0,5.75);a.set_xlabel("Nitrate response (log₂ ratio)");a.set_ylabel("Gene and platform")
a.legend(handles=[Line2D([],[],marker=m,ls="",color=c,label=l) for _,l,c,m in methods],frameon=False,fontsize=8.2,loc="upper left",handletextpad=.1,borderaxespad=.35)
# B: deterministic pathway-capacity proxy scenarios.
b=axs[1];cap=pd.read_csv(D/"Figure_4B_GEM_capacity.csv").sort_values("capacity_pct")
b.plot(cap.capacity_pct,cap.growth_ratio,color=PURPLE,marker="o",lw=2.2,ms=5)
b.set_xlabel("Nar pathway capacity (%)");b.set_ylabel("Predicted growth ratio");b.set_ylim(.89,1.02);b.set_xlim(-3,103)
# C: model deletion counterfactuals, preserving source/GPR caveat.
c=axs[2];ko=pd.read_csv(D/"Figure_4C_GEM_deletion.csv");labs=["NarG","NarH","NarG and NarH","NarGHI complex","NarGHI + NarZYWV"];lookup={"narG_single":"NarG","narH_single":"NarH","narGH_double":"NarG and NarH","narGHI_complex":"NarGHI complex","narGHI_plus_narZYV":"NarGHI + NarZYWV"};ko["label"]=ko.deletion_id.map(lookup);ko=ko.set_index("label").loc[labs].reset_index();yy=range(len(ko))
c.axvline(1,color=GREY,lw=1,ls='--',zorder=1)
c.scatter(ko.growth_ratio,list(yy),color=TEAL,s=50,zorder=3)
for y,v in zip(yy,ko.growth_ratio):
    c.annotate(f'{v:.3f}',(v,y),xytext=(-9 if v>.97 else 9,0),textcoords='offset points',
               ha='right' if v>.97 else 'left',va='center',color=INK,size=9.2)
c.set_yticks(list(yy),ko.label)
c.set_ylim(4.42,-.42)
c.set_xlim(.89,1.02)
c.set_xticks([.90,.95,1.0],['0.90','0.95','1.00'])
c.set_xlabel("Predicted growth ratio")
c.set_ylabel("In silico deletion")
b.set_yticks([.90,.95,1.0],['0.90','0.95','1.00'])
b.axhline(1,color=GREY,lw=1,ls='--',zorder=1)
for ax in axs:ax.tick_params(labelsize=9.7);ax.xaxis.label.set_size(10.4);ax.yaxis.label.set_size(10.4)
fig.suptitle("")
out=ROOT/"figures/main";out.mkdir(parents=True,exist_ok=True)
for ext in ["png","pdf","svg"]:fig.savefig(out/f"Figure_4.{ext}",bbox_inches="tight")
plt.close(fig)
