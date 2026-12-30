#!/usr/bin/env python3
"""Figure 1, final version, built from the mapping audit.

Uses coverage BREADTH rather than read count: it is independent of library
size, and the adult positive controls give it an internal reference ladder
that proves the assay detects a real symbiont population when one exists.
"""
import os
import pandas as pd, numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

OUT = "/home/claude/paper_out/figures"
d = pd.read_csv("/home/claude/audit/merged_audit.csv")
a = pd.read_csv("/home/claude/audit/v2.tsv", sep="\t").dropna(subset=["sample"])

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 8,
    "axes.linewidth": .6, "axes.edgecolor": "#444444",
    "xtick.color": "#444444", "ytick.color": "#444444",
    "axes.labelcolor": "#222222", "text.color": "#222222",
    "figure.facecolor": "white", "savefig.facecolor": "white",
    "legend.frameon": False})

ARMS = ["Untreated", "CrudeSed", "EnrichCod", "Sedimenticola"]
LAB  = {"Untreated": "Untreated", "CrudeSed": "Crude sediment",
        "EnrichCod": "Codakia enrichment", "Sedimenticola": "Sedimenticola"}
COL  = {"Untreated": "#8C8C8C", "CrudeSed": "#0072B2",
        "EnrichCod": "#E69F00", "Sedimenticola": "#6A3D9A"}
MARK = {"Untreated": "o", "CrudeSed": "s", "EnrichCod": "^", "Sedimenticola": "D"}
TPS  = ["T1", "T2", "T3"]; DAYS = {"T1": 2, "T2": 4, "T3": 8}

fig, axes = plt.subplots(1, 2, figsize=(8.6, 3.9),
                         gridspec_kw=dict(width_ratios=[1.25, 1], wspace=.38))

# ---------------------------------------------------------------- panel A
ax = axes[0]
pc  = a[a.condition.str.startswith("PosCtrl")].breadth_pct.mean()
inf = a[a.condition == "Infection"].breadth_pct.mean()
for y, t, c in [(pc, "adult positive controls", "#444444"),
                (inf, "adult infection arm", "#777777")]:
    ax.axhline(y, color=c, lw=.8, ls=(0, (4, 2)), zorder=2)
    ax.annotate(f"{t}  ({y:.0f} %)", (2.46, y), xytext=(0, 3),
                textcoords="offset points", fontsize=6.4, color=c, ha="right")

jit = {"Untreated": -.105, "CrudeSed": -.035, "EnrichCod": .035,
       "Sedimenticola": .105}
for arm in ARMS:
    s = d[d.condition == arm]
    m = [s[s.timepoint == t].breadth_pct.mean() for t in TPS]
    ax.plot(range(3), m, "-", color=COL[arm], lw=1.9, zorder=3)
    for i, t in enumerate(TPS):
        y = s[s.timepoint == t].breadth_pct.values
        ax.scatter(np.full(len(y), i + jit[arm]), y, s=20, color=COL[arm],
                   marker=MARK[arm], edgecolor="white", lw=.5, zorder=4)
ax.set_yscale("log"); ax.set_ylim(.004, 200)
ax.set_xticks(range(3)); ax.set_xlim(-.32, 2.5)
ax.set_xticklabels([f"{t}\n(day {DAYS[t]})" for t in TPS])
ax.set_ylabel("Ca. Thiodiazotropha endolucinida\ngenome covered (%, log scale)")
ax.set_title("A   The native symbiont is present only in the two\n"
             "     sediment-derived treatments",
             loc="left", fontsize=8.5, fontweight="bold", pad=10)
ax.legend(handles=[Line2D([], [], color=COL[x], marker=MARK[x], lw=1.9, ms=5,
                          label=LAB[x]) for x in
                   ["CrudeSed", "EnrichCod", "Sedimenticola", "Untreated"]],
          fontsize=6.8, loc="lower left", ncol=2, columnspacing=.8)
ax.spines[["top", "right"]].set_visible(False)
ax.grid(axis="y", color="#F0F0F0", lw=.5, zorder=0); ax.set_axisbelow(True)

# ---------------------------------------------------------------- panel B
ax = axes[1]
SED = pd.DataFrame({"tp": TPS, "sed": [1.62, .07, .03], "unt": [0, 0, 0],
                    "reads": [1707, 91, 42]})
x = np.arange(3); w = .36
ax.bar(x - w/2, SED.sed, w, color=COL["Sedimenticola"],
       label="Sedimenticola arm", zorder=3)
ax.bar(x + w/2, SED.unt, w, color=COL["Untreated"], label="Untreated arm",
       zorder=3)
for i, (b, n) in enumerate(zip(SED.sed, SED.reads)):
    ax.annotate(f"{n:,}\nreads", (i - w/2, b), xytext=(0, 3),
                textcoords="offset points", ha="center", fontsize=6.6,
                color=COL["Sedimenticola"], fontweight="bold")
ax.set_xticks(x); ax.set_xticklabels([f"{t}\n(day {DAYS[t]})" for t in TPS])
ax.set_ylabel("Sedimenticola genome covered (%)")
ax.set_ylim(0, 2.15)
ax.set_title("B   The inoculated Sedimenticola is detected at\n"
             "     day 2 and cleared thereafter",
             loc="left", fontsize=8.5, fontweight="bold", pad=10)
ax.spines[["top", "right"]].set_visible(False)
ax.grid(axis="y", color="#F0F0F0", lw=.5, zorder=0); ax.set_axisbelow(True)
ax.legend(fontsize=7.2, loc="upper right")

fig.text(.01, -.10,
         "A: percentage of the 4.49 Mb endolucinida genome covered at >=1x by "
         "deduplicated reads; points are biological replicates, lines group "
         "means.\nDashed lines give the adult positive controls and infection "
         "arm, which show what a fully established population looks like on "
         "the same assay.\nB: focused mapping against the Sedimenticola genome "
         "alone, MAPQ>=20.", fontsize=6.4, color="#666666")

for ext in ("pdf", "png"):
    fig.savefig(os.path.join(OUT, f"Fig1_symbiont_establishment.{ext}"),
                dpi=330, bbox_inches="tight")
print("wrote Fig1_symbiont_establishment")
