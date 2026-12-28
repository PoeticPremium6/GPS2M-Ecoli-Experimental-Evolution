#!/usr/bin/env python3
"""Plot the source-checked RpoB glucose validation. No external plotting inputs."""
import argparse
import json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import MultipleLocator, FormatStrFormatter
import numpy as np
import pandas as pd

PURPLE="#602787"
PURPLE_LIGHT="#A995BA"
GRAY="#6F6577"
PALE="#E9E2EE"
INK="#292333"
ALLELES=("E546V","I572F","I572L","I572N")
STEM="Figure_S8"
DPI=400

def style():
    plt.rcParams.update({
        "font.family":"DejaVu Sans","font.size":10.5,"axes.titlesize":10.5,
        "axes.labelsize":11,"xtick.labelsize":10.2,"ytick.labelsize":10.3,
        "axes.labelcolor":INK,"text.color":INK,"xtick.color":INK,"ytick.color":INK,
        "axes.edgecolor":"#7E7685","axes.linewidth":0.7,
        "axes.spines.top":False,"axes.spines.right":False,
        "xtick.major.size":3.0,"ytick.major.size":3.0,
        "pdf.fonttype":42,"ps.fonttype":42,"svg.fonttype":"none",
        "svg.hashsalt":"GPS2M_RpoB_S08",
        "figure.facecolor":"white","axes.facecolor":"white",
    })

def draw_bounds(ax, bound, sensitivity):
    ax.axvspan(bound.lower,bound.upper,color=PALE,zorder=0)
    ax.axvline(0,color="#B0A8B5",lw=0.9,zorder=1)
    for b in (bound.lower,bound.upper):
        ax.axvline(b,color=PURPLE,lw=1.35,ls="--",zorder=4)
    for b in (sensitivity.lower,sensitivity.upper):
        ax.axvline(b,color=GRAY,lw=1.2,ls=":",zorder=4)

def histogram(ax, rep, syn, thr):
    d=syn[syn.stock==rep]
    b=thr.loc[(thr.stock==rep)&(thr.method=="notebook_IQR")].iloc[0]
    u=thr.loc[(thr.stock==rep)&(thr.method=="untrimmed")].iloc[0]
    bins=np.arange(-0.10,0.05601,0.004)
    draw_bounds(ax,b,u)
    ax.hist([d.loc[d.retained_IQR,"slope"],d.loc[~d.retained_IQR,"slope"]],
        bins=bins,stacked=True,color=[PURPLE,PURPLE_LIGHT],edgecolor="white",lw=0.45,zorder=2)
    ax.set_xlim(-0.102,0.052)
    ax.set_ylim(0,65)
    ax.xaxis.set_major_locator(MultipleLocator(.025))
    ax.xaxis.set_major_formatter(FormatStrFormatter("%.3f"))
    ax.yaxis.set_major_locator(MultipleLocator(20))
    ax.set_xlabel(f"Glucose fitness slope (stock {rep})")
    ax.set_ylabel("Synonymous sequences")
    ax.text(0.025,0.94,f"{int(b.n_after)}/{int(b.n_before)} retained",
            transform=ax.transAxes,ha="left",va="top",size=10,color=GRAY)
    ax.set_axisbelow(True)
    ax.grid(axis="y",lw=.5,color="#EDE9EF")

def alleles(ax,rep,targets,thr):
    d=targets[targets.stock==rep]
    b=thr.loc[(thr.stock==rep)&(thr.method=="notebook_IQR")].iloc[0]
    u=thr.loc[(thr.stock==rep)&(thr.method=="untrimmed")].iloc[0]
    draw_bounds(ax,b,u)
    labels=[]
    for idx,a in enumerate(ALLELES):
        sub=d[d.allele==a].sort_values("cluster")
        y=len(ALLELES)-1-idx
        labels.append(f"{a} ({len(sub)})")
        other=sub[~sub.focal_PAM_only]
        # Reproducible vertical offsets to reveal overlapping sequence backgrounds.
        offset=np.linspace(-.29,.29,len(other)) if len(other)>1 else np.zeros(len(other))
        mask=other.MSE_both_le_0p1.to_numpy()
        ax.scatter(other.slope.to_numpy()[mask],y+offset[mask],s=25,
            facecolors="white",edgecolors=PURPLE_LIGHT,lw=1.0,zorder=5)
        ax.scatter(other.slope.to_numpy()[~mask],y+offset[~mask],s=38,
            color=GRAY,marker="x",lw=1.5,zorder=6)
        anchor=sub[sub.focal_PAM_only]
        ax.scatter(anchor.slope,[y],s=64,marker="D",facecolors=PURPLE,
            edgecolors="white",lw=0.8,zorder=7)
    ax.set_yticks(range(len(ALLELES)),labels[::-1])
    ax.set_ylim(-.48,3.48)
    ax.set_xlim(-.195,.176)
    ax.xaxis.set_major_locator(MultipleLocator(.05))
    ax.xaxis.set_major_formatter(FormatStrFormatter("%.2f"))
    ax.set_xlabel(f"Glucose fitness slope (stock {rep})")
    ax.set_ylabel("RpoB substitution")
    ax.grid(axis="y",lw=.55,color="#EDE9EF",zorder=0)
    ax.set_axisbelow(True)
    ax.tick_params(axis="y",length=0)

REFERENCE_HANDLES=[
    Patch(facecolor=PURPLE,label="Retained synonymous"),
    Patch(facecolor=PURPLE_LIGHT,label="Excluded by IQR"),
    Line2D([0],[0],color=PURPLE,ls="--",lw=1.35,label="Notebook bounds"),
    Line2D([0],[0],color=GRAY,ls=":",lw=1.2,label="Untrimmed bounds"),
]
TARGET_HANDLES=[
    Line2D([0],[0],marker="D",ms=7,color="none",mfc=PURPLE,mec=PURPLE,label="Focal PAM-matched allele"),
    Line2D([0],[0],marker="o",ms=5,color="none",mfc="white",mec=PURPLE_LIGHT,label="Other nucleotide background"),
    Line2D([0],[0],marker="x",ms=6,color=GRAY,ls="none",label="MSE >0.1 in ≥1 stock"),
]
def export(fig, stem):
    for ext in ("png","pdf","svg"):
        kw={"dpi":DPI} if ext=="png" else {}
        if ext=="pdf":kw["metadata"]={"CreationDate":None,"ModDate":None}
        if ext=="svg":kw["metadata"]={"Date":None}
        fig.savefig(stem.with_suffix("."+ext),**kw)
    plt.close(fig)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--results",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    a=p.parse_args()
    r=a.results; o=a.output
    report=json.loads((r/"validation_summary.json").read_text())
    if report["status"]!="PASS":raise ValueError("Numerical gate not passed")
    syn=pd.read_csv(r/"synonymous_reference.csv")
    targets=pd.read_csv(r/"target_sequence_backgrounds.csv")
    thr=pd.read_csv(r/"thresholds.csv")
    if len(syn)!=372 or len(targets)!=72 or len(thr)!=8:
        raise ValueError("Unexpected source table dimensions")
    style();o.mkdir(parents=True,exist_ok=False)
    data=o/"source_data";data.mkdir()
    fig,axs=plt.subplots(2,2,figsize=(9.5,7.0))
    fig.subplots_adjust(left=.135,right=.975,bottom=.15,top=.94,wspace=.36,hspace=.62)
    for panel,rep,draw,ax in zip("ABCD","ABAB",
            (histogram,histogram,alleles,alleles),axs.ravel()):
        source=syn if panel in "AB" else targets
        draw(ax,rep,source,thr)
        ax.text(-.21,1.07,panel,transform=ax.transAxes,va="top",ha="left",
                fontsize=15,fontweight="bold",color=PURPLE)
        source.loc[source.stock==rep].to_csv(data/f"S8{panel}_source_data.csv",index=False,
            float_format="%.12g",lineterminator="\n")
        thr.loc[thr.stock==rep].to_csv(data/f"S8{panel}_thresholds.csv",index=False,
            float_format="%.12g",lineterminator="\n")
    fig.legend(handles=REFERENCE_HANDLES,loc="upper center",bbox_to_anchor=(.55,.558),
        ncol=4,frameon=False,fontsize=9.6,columnspacing=1.1,handlelength=1.6)
    fig.legend(handles=TARGET_HANDLES,loc="lower center",bbox_to_anchor=(.55,.035),
        ncol=3,frameon=False,fontsize=9.6,columnspacing=1.1,handlelength=1.3)
    export(fig,o/STEM)
    for panel,rep,draw in zip("ABCD","ABAB",(histogram,histogram,alleles,alleles)):
        fig,ax=plt.subplots(figsize=(5.2,3.85))
        fig.subplots_adjust(left=.24 if panel in "CD" else .15,right=.97,bottom=.35 if panel in "CD" else .29,top=.90)
        draw(ax,rep,syn if panel in "AB" else targets,thr)
        fig.text(.035,.97,panel,va="top",ha="left",
                 fontsize=14,fontweight="bold",color=PURPLE)
        handles=REFERENCE_HANDLES if panel in "AB" else TARGET_HANDLES+REFERENCE_HANDLES[2:]
        fig.legend(handles=handles,loc="lower center",bbox_to_anchor=(.54,.012),
                   ncol=2,frameon=False,fontsize=8,handlelength=1.3,columnspacing=.9)
        export(fig,o/f"{STEM}_panel_{panel}")
    print("[PASS] Four figure panels and composite exported in PNG/PDF/SVG.",flush=True)

if __name__=="__main__":
    main()
