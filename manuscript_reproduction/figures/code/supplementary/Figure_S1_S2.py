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

MEDIA = {
    "aerobic_glucose_reference": "Aerobic glucose",
    "anaerobic_glucose": "Anaerobic glucose",
    "anaerobic_glucose_nitrate": "Glucose + nitrate",
    "anaerobic_glucose_formate_nitrate": "Glucose + formate + nitrate",
    "anaerobic_formate_nitrate": "Formate + nitrate",
}

GEM = list(MEDIA)
NAR = GEM[2:]
TURNS = [
    "equal_turnover",
    "NarGHI_slow_2x_cost",
    "NarZYWV_slow_2x_cost",
    "FDH_slow_2x_cost",
]
TURN_LABELS = ["Equal", "NarGHI 2x cost", "NarZYWV 2x cost", "FDH 2x cost"]
MARKERS = ["o", "s", "D", "^"]
BUDGETS = [
    "Mo120_FeS120", "Mo060_FeS120", "Mo120_FeS060",
    "Mo060_FeS060", "Mo030_FeS120", "Mo120_FeS030",
    "Mo030_FeS030",
]

def mark(ax, letter):
    ax.text(
        -.038, 1.085, letter, transform=ax.transAxes,
        fontsize=14, fontweight="bold", color=P.INK,
        ha="left", va="bottom", clip_on=False,
    )

def clean(ax):
    ax.spines[["top", "right"]].set_visible(False)

def figure_s1(t):
    fig, axes = plt.subplots(
        2, 2, figsize=(12.7, 9.1), layout="constrained"
    )
    a, b, c, d = axes.flat

    genes = ["guaD", "bioB", "sodB", "fucI"]
    matrix = t["S1A"].pivot(
        index="gene", columns="condition_id",
        values="loss_display"
    ).loc[genes, GEM].to_numpy()

    im = a.imshow(
        matrix, aspect="auto", vmin=0, vmax=1,
        cmap=P.SEQUENTIAL_PURPLE
    )
    a.set_yticks(range(4), genes, fontstyle="italic")
    a.set_xticks(
        range(5), [MEDIA[v] for v in GEM],
        rotation=40, ha="right"
    )
    a.set_xlabel("Model medium")
    a.set_ylabel("Whole-gene deletion")
    cb = fig.colorbar(im, ax=a, fraction=.042, pad=.025)
    cb.set_label("Predicted growth loss (fraction)")
    a._gps_colorbar = cb
    for i in range(4):
        for j in range(5):
            v = matrix[i, j]
            a.text(
                j, i, f"{v:.2f}" if v > .01 else "",
                ha="center", va="center",
                color="white" if v > .65 else P.INK,
                fontsize=8.7,
            )
    mark(a, "A")

    colors = [
        P.POSITIVE, P.TEAL, P.CATEGORY_VIOLET,
        P.CATEGORY_GREY, "#482E62"
    ]
    styles = ["-", "--", "-.", ":", "-"]
    markers = ["o", "s", "D", "^", "v"]

    for i, medium in enumerate(GEM):
        h = t["S1B"][
            t["S1B"].condition_id == medium
        ].sort_values("guanine_uptake_limit")
        b.plot(
            h.guanine_uptake_limit, h.fva_width,
            marker=markers[i], linestyle=styles[i],
            color=colors[i], linewidth=1.9,
            markersize=4.6, label=MEDIA[medium],
        )
    b.set_xlabel("Allowed guanine uptake (model units)")
    b.set_ylabel(
        "GUAD range at ≥99% growth"
    )
    b.set_xticks(
        sorted(t["S1B"].guanine_uptake_limit.unique())
    )
    b.legend(frameon=False, loc="upper left", fontsize=7.8)
    clean(b)
    mark(b, "B")

    matrix = t["S1C"].pivot(
        index="condition_id",
        columns="solver_feasibility_tolerance",
        values="fraction_display",
    ).loc[GEM, [1e-7, 1e-8, 1e-9]].to_numpy()

    im = c.imshow(
        matrix, aspect="auto", vmin=0, vmax=1,
        cmap=P.SEQUENTIAL_PURPLE
    )
    c.set_xticks(range(3), ["1e-7", "1e-8", "1e-9"])
    c.set_yticks(range(5), [MEDIA[v] for v in GEM])
    c.set_xlabel("GLPK feasibility tolerance")
    c.set_ylabel("Model medium")
    cb = fig.colorbar(im, ax=c, fraction=.042, pad=.025)
    cb.set_label("BioB KO / baseline growth (solver-dependent)")
    c._gps_colorbar = cb
    for i in range(5):
        for j in range(3):
            c.text(
                j, i, "1.00*" if matrix[i, j] > .99 else "",
                ha="center", va="center",
                color="white" if matrix[i, j] > .65 else P.INK,
            )
    mark(c, "C")

    x = np.arange(5)
    for j, optimum in enumerate([1.0, .99]):
        h = t["S1D"][
            t["S1D"].fraction_of_optimum == optimum
        ].set_index("condition_id").loc[GEM]
        lo = h.minimum_flux.to_numpy() * 1e6
        hi = h.maximum_flux.to_numpy() * 1e6
        xx = x + [-.12, .12][j]
        color = [P.POSITIVE, P.TEAL][j]
        d.vlines(xx, lo, hi, color=color, linewidth=2.7)
        d.scatter(xx, lo, marker="_", s=65, color=color)
        d.scatter(xx, hi, marker="o", s=24, color=color)

    d.set_xticks(
        x, [MEDIA[v] for v in GEM],
        rotation=35, ha="right"
    )
    d.set_xlabel("Model medium")
    d.set_ylabel("BTS5 FVA flux (× 10⁻⁶ model units)")
    d.legend(
        handles=[
            Line2D([], [], color=P.POSITIVE, marker="o",
                   label="100% optimal growth"),
            Line2D([], [], color=P.TEAL, marker="o",
                   label="99% optimal growth"),
        ],
        frameon=False, loc="lower center",
        bbox_to_anchor=(0.5, 1.01), ncol=2, fontsize=8,
    )
    clean(d)
    mark(d, "D")
    return fig, axes

def figure_s2(t):
    fig, axes = plt.subplots(
        2, 2, figsize=(12.8, 9.0), layout="constrained"
    )
    a, b, c, d = axes.flat

    matrix = t["S2A"].pivot(
        index="turnover_scenario",
        columns="budget_scenario",
        values="infeasible_fraction",
    ).loc[TURNS, BUDGETS].to_numpy()

    cm = ListedColormap(["#F7F5FA", "#544D5F"])
    a.imshow(matrix, aspect="auto", cmap=cm, vmin=0, vmax=1)
    a.set_xticks(
        range(7),
        [f"Mo{x[2:5]}\nFeS{x[-3:]}" for x in BUDGETS],
        fontsize=7.5,
    )
    a.set_yticks(range(4), TURN_LABELS)
    a.set_xlabel("Mo and Fe–S limits (%)")
    a.set_ylabel("Turnover assumption")
    for i in range(4):
        for j in range(7):
            a.text(
                j, i, "81/81" if matrix[i, j] else "0/81",
                ha="center", va="center",
                color="white" if matrix[i, j] else P.INK,
                fontsize=7.5,
            )
    mark(a, "A")

    colors = [
        P.POSITIVE, P.TEAL,
        P.CATEGORY_VIOLET, P.CATEGORY_GREY,
    ]
    for i, medium in enumerate(NAR):
        sub = t["S2B"][
            t["S2B"].condition_id == medium
        ]
        for j, turn in enumerate(TURNS):
            points = sub[sub.turnover_scenario == turn]
            xx = i + (j - 1.5) * .14
            jitter = np.linspace(-.04, .04, len(points))
            b.scatter(
                np.full(len(points), xx) + jitter,
                points.double_route_loss_percent,
                marker=MARKERS[j], color=colors[j],
                alpha=.8, s=38, edgecolors="white",
                linewidths=.35,
            )
    b.set_xticks(
        range(3), [MEDIA[v] for v in NAR],
        rotation=25, ha="right",
    )
    b.set_xlabel("Model medium")
    b.set_ylabel("Loss with both routes off (%)")
    b.set_ylim(bottom=-3)
    b.legend(
        handles=[
            Line2D([], [], color=color, marker=marker,
                   linestyle="None", label=label)
            for color, marker, label
            in zip(colors, MARKERS, TURN_LABELS)
        ],
        frameon=False, ncol=2,
        loc="lower center", bbox_to_anchor=(0.5, 1.01), fontsize=8,
    )
    clean(b)
    mark(b, "B")

    counts = t["S2C"].pivot_table(
        index="condition_id", columns="status",
        values="states", aggfunc="sum", fill_value=0,
    ).reindex(NAR).fillna(0)

    optimal = counts["optimal"].to_numpy()
    infeasible = counts.get(
        "infeasible", pd.Series(0, index=counts.index)
    ).to_numpy()

    c.bar(
        range(3), optimal, color=P.POSITIVE,
        label="Optimal, original ATPM", width=.58,
    )
    c.bar(
        range(3), infeasible, bottom=optimal,
        color=P.CATEGORY_GREY,
        label="Infeasible; feasible at ATPM = 0",
        width=.58,
    )
    for i in range(3):
        if infeasible[i]:
            c.text(
                i, optimal[i] + infeasible[i]/2,
                str(int(infeasible[i])),
                ha="center", va="center",
                color="white", fontweight="bold",
            )
        c.text(
            i, 2280,
            f"{int(optimal[i])}/{int(optimal[i]+infeasible[i])}",
            ha="center", fontsize=8,
        )
    c.set_ylim(0, 2510)
    c.set_xticks(
        range(3), [MEDIA[v] for v in NAR],
        rotation=24, ha="right",
    )
    c.set_xlabel("Model medium")
    c.set_ylabel("Number of FBA states")
    c.legend(
        frameon=False, ncol=2, fontsize=7.6,
        loc="lower left", bbox_to_anchor=(0, 1.01),
    )
    clean(c)
    mark(c, "C")

    for i, medium in enumerate(NAR):
        h = t["S2D"][
            t["S2D"].condition_id == medium
        ].sort_values("capacity_bin_center")
        color = [
            P.POSITIVE, P.TEAL, P.CATEGORY_VIOLET,
        ][i]
        d.plot(
            h.capacity_bin_center, h["median"],
            color=color, linewidth=1.7,
            marker=["o", "s", "^"][i], markersize=3,
            label=MEDIA[medium],
        )
        d.fill_between(
            h.capacity_bin_center, h.p10, h.p90,
            color=color, alpha=.045,
        )
    d.plot(
        [0, 1], [0, 1], color=P.CATEGORY_GREY,
        linestyle=":", linewidth=1,
        label="1:1 capacity/flux share",
    )
    d.set_xlim(-.03, 1.03)
    d.set_ylim(-.04, 1.04)
    d.set_xlabel(
        "NarGHI share of available route capacity (binned)"
    )
    d.set_ylabel("NarGHI share of nitrate flux")
    d.legend(frameon=False, loc="lower center",
             bbox_to_anchor=(0.5,1.01), ncol=2, fontsize=7.6)
    clean(d)
    mark(d, "D")
    return fig, axes


t={k:load(k+'_source_data.csv') for k in ['S1A','S1B','S1C','S1D','S2A','S2B','S2C','S2D']}
render(figure_s1(t)[0],'S1')
render(figure_s2(t)[0],'S2')
