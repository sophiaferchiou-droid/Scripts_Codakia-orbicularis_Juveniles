#!/usr/bin/env python3
"""Publication figures for the Codakia juvenile symbiont-establishment paper.

Palette: Okabe-Ito colourblind-safe. The previous green/orange pair was
indistinguishable under protanopia (Delta E 0.8); blue/orange is 13.1.
"""
import os, textwrap
import pandas as pd, numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.lines import Line2D

IN  = "/home/claude/paper_in/CSV_Lukas_Report"
OUT = "/home/claude/paper_out/figures"
os.makedirs(OUT, exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 8,
    "axes.linewidth": .6, "axes.edgecolor": "#444444",
    "xtick.major.width": .6, "ytick.major.width": .6,
    "xtick.color": "#444444", "ytick.color": "#444444",
    "axes.labelcolor": "#222222", "text.color": "#222222",
    "figure.facecolor": "white", "axes.facecolor": "white",
    "savefig.facecolor": "white", "legend.frameon": False,
})

ARMS = ["Untreated", "CrudeSed", "EnrichCod", "Sedimenticola"]
LAB  = {"Untreated": "Untreated", "CrudeSed": "Crude sediment",
        "EnrichCod": "Codakia enrichment", "Sedimenticola": "Sedimenticola"}
COL  = {"Untreated": "#8C8C8C", "CrudeSed": "#0072B2",
        "EnrichCod": "#E69F00", "Sedimenticola": "#6A3D9A"}
MARK = {"Untreated": "o", "CrudeSed": "s", "EnrichCod": "^", "Sedimenticola": "D"}
TPS  = ["T1", "T2", "T3"]
DAYS = {"T1": 2, "T2": 4, "T3": 8}


def save(fig, name):
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(OUT, f"{name}.{ext}"), dpi=330,
                    bbox_inches="tight")
    plt.close(fig)
    print("  wrote", name)


# ==========================================================================
# FIGURE 1 - symbiont acquisition.  THE central result for this paper.
# Numbers are the per-group means reported in the pipeline strategy document;
# only T1 and T3 were tabulated there, so this is drawn as a slope chart.
# Replace SYMB with per-sample counts when available (see 03b script).
# ==========================================================================
SYMB = pd.DataFrame({
    "arm":  ["Untreated", "Sedimenticola", "CrudeSed", "EnrichCod"],
    "T1":   [50, 155, 1100, 1000],
    "T3":   [50, 150, 4000, 3000]})

fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.2),
                         gridspec_kw=dict(width_ratios=[1, 1.15]))

ax = axes[0]
for _, r in SYMB.iterrows():
    a = r["arm"]
    ax.plot([0, 1], [r["T1"], r["T3"]], "-", color=COL[a], lw=2,
            marker=MARK[a], ms=6, mec="white", mew=1.1, zorder=3,
            clip_on=False)
    ax.annotate(f"{int(r['T3']):,}", (1, r["T3"]), xytext=(7, 0),
                textcoords="offset points", va="center", fontsize=7.5,
                color=COL[a], fontweight="bold")
ax.set_yscale("log")
ax.set_xticks([0, 1]); ax.set_xticklabels(["T1\n(day 2)", "T3\n(day 8)"])
ax.set_xlim(-.12, 1.32)
ax.set_ylabel("Ca. Thiodiazotropha endolucinida\nreads per sample (mean, log scale)")
ax.set_title("A   Native symbiont accumulates only in the\n     sediment-derived treatments",
             loc="left", fontsize=8.5, fontweight="bold")
ax.spines[["top", "right"]].set_visible(False)
ax.grid(axis="y", color="#E8E8E8", lw=.5, zorder=0)
ax.set_axisbelow(True)

# right panel: Sedimenticola genome mapping (the rejected inoculum)
SED = pd.DataFrame({
    "tp": TPS,
    "sed_reads":   [1707, 91, 42],
    "unt_reads":   [0, 6, 3],
    "sed_breadth": [1.62, .07, .03],
    "unt_breadth": [0.0, 0.0, 0.0]})
ax = axes[1]
x = np.arange(3); w = .36
ax.bar(x - w/2, SED.sed_breadth, w, color=COL["Sedimenticola"],
       label="Sedimenticola arm", zorder=3)
ax.bar(x + w/2, SED.unt_breadth, w, color=COL["Untreated"],
       label="Untreated arm", zorder=3)
for i, (b, n) in enumerate(zip(SED.sed_breadth, SED.sed_reads)):
    ax.annotate(f"{n:,} reads", (i - w/2, b), xytext=(0, 3),
                textcoords="offset points", ha="center", fontsize=7,
                color=COL["Sedimenticola"], fontweight="bold")
ax.set_xticks(x)
ax.set_xticklabels([f"{t}\n(day {DAYS[t]})" for t in TPS])
ax.set_ylabel("Sedimenticola genome covered (%)")
ax.set_ylim(0, 2.0)
ax.set_title("B   The inoculated Sedimenticola is detected at\n     day 2 and cleared thereafter",
             loc="left", fontsize=8.5, fontweight="bold")
ax.spines[["top", "right"]].set_visible(False)
ax.grid(axis="y", color="#E8E8E8", lw=.5, zorder=0); ax.set_axisbelow(True)
ax.legend(loc="upper right", fontsize=7.5)
fig.text(.01, -.06, "A: group means from the competitive-mapping split "
         "(T1 and T3 tabulated). B: focused mapping against the Sedimenticola "
         "genome alone, MAPQ>=20.", fontsize=6.5, color="#666666")
save(fig, "Fig1_symbiont_establishment")

# ==========================================================================
# FIGURE 2 - how much the host responds, per arm and timepoint
# ==========================================================================
summ = pd.read_csv("/home/claude/paper_out/TableS1_DE_summary_all_contrasts.csv")
vU = summ[summ.contrast.str.contains("_vs_Untreated_")].copy()
vU["arm"] = vU.contrast.str.split("_vs_").str[0]
vU["tp"]  = vU.contrast.str[-2:]

fig, axes = plt.subplots(1, 2, figsize=(7.2, 2.9),
                         gridspec_kw=dict(width_ratios=[1.25, 1]))
ax = axes[0]
arms = ["CrudeSed", "EnrichCod", "Sedimenticola"]
x = np.arange(3); w = .26
for j, a in enumerate(arms):
    s = vU[vU.arm == a].set_index("tp").reindex(TPS)
    ax.bar(x + (j - 1) * w, s.up.fillna(0), w, color=COL[a],
           label=LAB[a], zorder=3)
    for i, v in enumerate(s.up.fillna(0)):
        if v > 0:
            ax.annotate(int(v), (i + (j - 1) * w, v), xytext=(0, 2),
                        textcoords="offset points", ha="center", fontsize=7,
                        color=COL[a], fontweight="bold")
ax.set_xticks(x); ax.set_xticklabels([f"{t} (day {DAYS[t]})" for t in TPS])
ax.set_ylabel("genes up vs Untreated\n(padj < 0.05, |log2FC| > 1)")
ax.set_title("A   The host response is confined to day 2\n     and is largest for Sedimenticola",
             loc="left", fontsize=8.5, fontweight="bold")
ax.spines[["top", "right"]].set_visible(False)
ax.grid(axis="y", color="#E8E8E8", lw=.5, zorder=0); ax.set_axisbelow(True)
ax.legend(fontsize=7.5, loc="upper right")

ax = axes[1]
bars = [("Sedimenticola\nhigher", 59, COL["Sedimenticola"]),
        ("Codakia enrichment\nhigher", 9, COL["EnrichCod"])]
for i, (lab, v, c) in enumerate(bars):
    ax.barh(i, v, .55, color=c, zorder=3)
    ax.annotate(str(v), (v, i), xytext=(4, 0), textcoords="offset points",
                va="center", fontsize=8, fontweight="bold", color=c)
ax.set_yticks(range(2)); ax.set_yticklabels([b[0] for b in bars], fontsize=7.5)
ax.invert_yaxis(); ax.set_xlim(0, 70)
ax.set_xlabel("genes, direct contrast at T1")
ax.set_title("B   Sedimenticola vs enrichment,\n     day 2 only (0 genes at T2/T3)",
             loc="left", fontsize=8.5, fontweight="bold")
ax.spines[["top", "right", "left"]].set_visible(False)
ax.grid(axis="x", color="#E8E8E8", lw=.5, zorder=0); ax.set_axisbelow(True)
save(fig, "Fig2_DE_counts")

# ==========================================================================
# FIGURE 3 - pattern trajectories (corrected, log2FC not z-score)
# ==========================================================================
lfc = pd.read_csv(os.path.join(IN, "Patterns/pattern_lfc_matrix_vs_UntrT1.csv"))
pats = sorted(lfc.pattern.unique())
NAMES = {  # short functional labels, from the verified set table
 "P01": "ubiquitin ligases, DUBs,\nautophagy receptor",
 "P02": "papain peptidases,\ncaveolins (time)",
 "P03": "TIR / NF-kB, E2s,\nbZIP",
 "P04": "Ets & bZIP TFs,\nalt. oxidase",
 "P05": "N transport, alt. oxidase,\nDUOX, hexosamine",
 "P06": "aminoacyl-tRNA ligases,\nHSP chaperones",
 "P07": "BTG, glutamate DH,\noxidoreductases",
 "P08": "glutathione transferases,\nFAD/NAD(P)",
 "P09": "mixed (trough at Sed T1)", "P10": "glutathione transferases"}

fig, axes = plt.subplots(2, 5, figsize=(11.6, 4.6), sharex=True)
for k, p in enumerate(pats):
    ax = axes.flat[k]
    sub = lfc[lfc.pattern == p]
    for a in ARMS:
        y = [sub[f"{a}_{t}"].mean() for t in TPS]
        ax.plot(range(3), y, "-", color=COL[a], lw=1.8, marker=MARK[a],
                ms=4.5, mec="white", mew=.8, zorder=3)
    ax.axhline(0, color="#BBBBBB", lw=.6, zorder=1)
    ax.set_title(f"{p}  (n={len(sub)})\n{NAMES[p]}", fontsize=7.4,
                 fontweight="bold", loc="left")
    ax.set_xticks(range(3)); ax.set_xticklabels(TPS)
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="y", color="#EFEFEF", lw=.5, zorder=0); ax.set_axisbelow(True)
    if k % 5 == 0:
        ax.set_ylabel("mean log2FC\nvs Untreated T1", fontsize=7.5)
fig.legend(handles=[Line2D([], [], color=COL[a], marker=MARK[a], lw=1.8,
                           ms=5, label=LAB[a]) for a in ARMS],
           loc="lower center", ncol=4, fontsize=8, bbox_to_anchor=(.5, -.04))
fig.suptitle("Expression patterns across treatments and time "
             "(log2 fold change relative to Untreated at day 2)",
             fontsize=9.5, fontweight="bold", x=.012, ha="left", y=1.02)
fig.tight_layout()
save(fig, "Fig3_pattern_trajectories_log2FC")

# ==========================================================================
# FIGURE 4 - the two opposing modules
# ==========================================================================
REJECT = r"E3 ubiquitin|RING finger E3|RBR family|Ubiquitin-conjugating|" \
         r"ovarian tumor|Vertnin|[Aa]utophagy|Toll/interleukin-1|NF-kappa"
ACCEPT = r"Alternative oxidase|Ammonium|urea transporter|Nitrate transporter|" \
         r"Glutamine [Ss]ynthetase|Dual oxidase|Glucosamine-fructose|" \
         r"Netrin|UNC5|[Hh]aem peroxidase"

d = lfc.copy(); d["desc"] = d.interpro_desc.fillna("")
mods = {"Rejection module\n(ubiquitin / autophagy / TIR)":
        d[d.desc.str.contains(REJECT, regex=True)],
        "Symbiosis-metabolism module\n(N transport, sulfide, glycan, DUOX)":
        d[d.desc.str.contains(ACCEPT, regex=True)]}

cols = [f"{a}_{t}" for t in TPS for a in ARMS]
fig, axes = plt.subplots(1, 2, figsize=(11.4, 5.0),
                         gridspec_kw=dict(width_ratios=[len(mods[k]) for k in mods]))
vmax = 3.5
for ax, (title, sub) in zip(axes, mods.items()):
    sub = sub.sort_values("Sedimenticola_T1" if "Rejection" in title
                          else "EnrichCod_T1", ascending=False)
    M = sub[cols].values.T
    im = ax.imshow(M, aspect="auto", cmap="RdBu_r", vmin=-vmax, vmax=vmax)
    ax.set_yticks(range(len(cols)))
    ax.set_yticklabels([f"{LAB[c.rsplit('_', 1)[0]]}  {c.rsplit('_', 1)[1]}"
                        for c in cols], fontsize=7)
    for i, c in enumerate(cols):
        ax.get_yticklabels()[i].set_color(COL[c.rsplit("_", 1)[0]])
    ax.set_xticks(range(len(sub)))
    ax.set_xticklabels([textwrap.shorten(str(x), 34, placeholder="…")
                        for x in sub.interpro_desc], rotation=55,
                       ha="right", fontsize=6.2)
    for y in (3.5, 7.5):
        ax.axhline(y, color="white", lw=2)
    ax.set_title(title, fontsize=8.5, fontweight="bold", loc="left")
    ax.tick_params(length=0)
cb = fig.colorbar(im, ax=axes, fraction=.014, pad=.012)
cb.set_label("log2FC vs Untreated T1", fontsize=7.5)
cb.ax.tick_params(labelsize=7)
save(fig, "Fig4_opposing_modules")

# ==========================================================================
# FIGURE 5 - Sedimenticola vs enrichment at T1
# ==========================================================================
cls = pd.read_csv(os.path.join(IN, "sed_vs_enrich_T1_classified.csv"))
dir1 = pd.read_csv(os.path.join(IN, "Sed_vs_EnrichCodakia_T1.csv"))
cls = cls.merge(dir1[["gene_id", "interpro_desc"]], on="gene_id", how="left")

fig, ax = plt.subplots(figsize=(6.0, 5.6))
grp = {"Sedimenticola": cls[cls.Treatment == "Sedimenticola"],
       "EnrichCod":     cls[cls.Treatment == "EnrichCodakia"]}
for k, s in grp.items():
    ax.scatter(s.lfc_enr_vs_unt, s.lfc_sed_vs_unt, s=26, c=COL[k],
               edgecolor="white", lw=.5, zorder=3, label=f"{LAB[k]}-specific")
other = cls[~cls.Treatment.isin(["Sedimenticola", "EnrichCodakia"])]
ax.scatter(other.lfc_enr_vs_unt, other.lfc_sed_vs_unt, s=22, c="#BBBBBB",
           edgecolor="white", lw=.4, zorder=2, label="neither arm alone")
lim = 4.2
ax.plot([-lim, lim], [-lim, lim], "--", color="#CCCCCC", lw=.8, zorder=1)
ax.axhline(0, color="#DDDDDD", lw=.6); ax.axvline(0, color="#DDDDDD", lw=.6)

LABELME = {"g16073": "RBR E3 ligase", "g18062": "RBR E3 ligase",
           "g2946": "RING E3 ligase", "g14459": "E2 enzyme",
           "g10643": "OTU deubiquitinase", "g95": "TIR domain",
           "g7357": "alternative oxidase", "g18742": "ammonium transporter"}
for g, t in LABELME.items():
    r = cls[cls.gene_id == g]
    if len(r):
        r = r.iloc[0]
        ax.annotate(t, (r.lfc_enr_vs_unt, r.lfc_sed_vs_unt),
                    xytext=(8, 4), textcoords="offset points", fontsize=6.8,
                    color="#333333",
                    arrowprops=dict(arrowstyle="-", lw=.5, color="#999999"))
ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim); ax.set_aspect("equal")
ax.set_xlabel("log2FC  Codakia enrichment vs Untreated  (day 2)")
ax.set_ylabel("log2FC  Sedimenticola vs Untreated  (day 2)")
ax.set_title("Genes separating the two bacterial exposures at day 2\n"
             "(68 genes, padj < 0.05 and |log2FC| > 1 in the direct contrast)",
             fontsize=8.5, fontweight="bold", loc="left")
ax.spines[["top", "right"]].set_visible(False)
ax.legend(fontsize=7.5, loc="lower right")
save(fig, "Fig5_Sed_vs_Enrich_T1")
print("\nfigures ->", OUT)
