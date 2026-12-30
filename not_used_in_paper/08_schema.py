#!/usr/bin/env python3
"""Schematic of the bioinformatics pipeline, as a vector PDF.

Boxes auto-size to their content: height is derived from the number of body
lines, so nothing can collide however the text is edited.
"""
import os
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

OUT = "/home/claude/paper_out/figures"
os.makedirs(OUT, exist_ok=True)
plt.rcParams.update({"font.family": "DejaVu Sans",
                     "figure.facecolor": "white",
                     "savefig.facecolor": "white"})

C = {"pre":  ("#EAEAEA", "#8C8C8C"),
     "host": ("#CFE3F2", "#0072B2"),
     "sym":  ("#E2D7EE", "#6A3D9A"),
     "out":  ("#FBE3C0", "#E69F00"),
     "side": ("#F4F4F4", "#B0B0B0")}

TITLE_H, LINE_H, PAD = 3.6, 2.7, 1.3
TS, BS = 8.0, 6.6

fig, ax = plt.subplots(figsize=(9.6, 12.4))
XMAX, YMAX = 100, 160
ax.set_xlim(0, XMAX); ax.set_ylim(0, YMAX); ax.axis("off")


class B:
    """A box anchored by its TOP edge."""
    def __init__(self, x, top, w, title, lines=(), kind="pre",
                 ts=TS, bs=BS):
        lines = list(lines)
        self.h = PAD + TITLE_H + (LINE_H * len(lines) if lines else 0) + PAD
        self.x, self.w, self.top = x, w, top
        self.bot = top - self.h
        fc, ec = C[kind]
        ax.add_patch(FancyBboxPatch((x, self.bot), w, self.h,
                     boxstyle="round,pad=0,rounding_size=1.2",
                     linewidth=.9, facecolor=fc, edgecolor=ec, zorder=2))
        cx = x + w / 2
        ax.text(cx, top - PAD - TITLE_H * .55, title, ha="center",
                va="center", fontsize=ts, fontweight="bold", zorder=3,
                color="#1A1A1A")
        for i, ln in enumerate(lines):
            ax.text(cx, top - PAD - TITLE_H - LINE_H * (i + .55), ln,
                    ha="center", va="center", fontsize=bs, zorder=3,
                    color="#444444")

    @property
    def cx(self): return self.x + self.w / 2


def down(a, b, colour="#777777", lw=1.1):
    ax.add_patch(FancyArrowPatch((a.cx, a.bot), (b.cx, b.top),
                 arrowstyle="-|>", mutation_scale=11, linewidth=lw,
                 color=colour, shrinkA=0, shrinkB=1, zorder=1))


def side(a, b, colour="#B0B0B0", lw=.9):
    """horizontal arrow between vertically overlapping boxes"""
    y = max(a.bot, b.bot) + min(a.h, b.h) / 2
    if a.x < b.x:
        p0, p1 = (a.x + a.w, y), (b.x, y)
    else:
        p0, p1 = (a.x, y), (b.x + b.w, y)
    ax.add_patch(FancyArrowPatch(p0, p1, arrowstyle="-|>",
                 mutation_scale=10, linewidth=lw, color=colour,
                 shrinkA=0, shrinkB=1, zorder=1))


def fork(a, b, colour="#777777", lw=1.1):
    """a bottom -> down -> across -> b top"""
    ymid = b.top + 3.0
    ax.plot([a.cx, a.cx], [a.bot, ymid], color=colour, lw=lw, zorder=1,
            solid_capstyle="round")
    ax.plot([a.cx, b.cx], [ymid, ymid], color=colour, lw=lw, zorder=1,
            solid_capstyle="round")
    ax.add_patch(FancyArrowPatch((b.cx, ymid), (b.cx, b.top),
                 arrowstyle="-|>", mutation_scale=11, linewidth=lw,
                 color=colour, shrinkA=0, shrinkB=1, zorder=1))


# ------------------------------------------------------------------ header
ax.text(0, YMAX - 1, "Bioinformatics pipeline", fontsize=13,
        fontweight="bold", color="#1A1A1A", va="top")
ax.text(0, YMAX - 5.4,
        "Dual RNA-seq of juvenile Codakia orbicularis and its symbionts. "
        "Each box gives the tool and the parameters that affect the result.",
        fontsize=7.3, color="#666666", va="top")

GAP = 4.2
W, XC = 44, 28
y = YMAX - 11

b_raw = B(XC, y, W, "Raw libraries", [
    "46 libraries sequenced, 43 passing QC",
    "150 bp paired-end + separate 12 nt UMI index read",
    "35 juveniles (4 arms x 3 time points) + 8 adults"])
y = b_raw.bot - GAP
b_umi = B(XC, y, W, "UMI injection", [
    "inject_umi.py - 12 nt UMI written into read names",
    "streams R1/R2/UMI in lockstep, aborts on desync"])
y = b_umi.bot - GAP
b_trim = B(XC, y, W, "Adapter and quality trimming", [
    "fastp, default adapter detection"])
y = b_trim.bot - GAP
b_rrna = B(XC, y, W, "rRNA depletion", [
    "bowtie2 against a curated reference: host 5S/18S/28S",
    "+ endolucinida PGAP 16S/23S/5S operon (6 seqs, 9.3 kb)"])
y = b_rrna.bot - GAP
b_star = B(XC, y, W, "Competitive alignment", [
    "STAR --outFilterMatchNminOverLread 0.66",
    "--outFilterScoreMinOverLread 0.06",
    "joint index: host (1,190 contigs, 1.78 Gb) +",
    "Ca. T. endolucinida (4.49 Mb), contigs prefixed"])
y = b_star.bot - GAP
b_split = B(XC, y, W, "Split alignments by organism", ["samtools view"])

for a, b in [(b_raw, b_umi), (b_umi, b_trim), (b_trim, b_rrna),
             (b_rrna, b_star), (b_star, b_split)]:
    down(a, b)

b_ref = B(0, b_star.top, 25, "Reference selection", [
    "355 candidate symbiont",
    "genomes screened (skani,",
    "sourmash gather); only",
    "endolucinida retained"], "side", ts=7.4, bs=6.2)
side(b_ref, b_star)

# ------------------------------------------------------------- two branches
XH, XS, WB = 0, 52, 48
yb = b_split.bot - 7.5

b_hdd = B(XH, yb, WB, "Deduplication - host", ["umi_tools dedup"], "host")
b_sdd = B(XS, yb, WB, "Deduplication - symbiont", ["umi_tools dedup"], "sym")
fork(b_split, b_hdd, C["host"][1])
fork(b_split, b_sdd, C["sym"][1])

yh = b_hdd.bot - GAP
b_hfc = B(XH, yh, WB, "Gene-level counts", [
    "featureCounts, BRAKER GTF, exon / gene_id",
    "reverse-stranded (-s 2)",
    "10,733 genes pass prefiltering"], "host")
b_sfc = B(XS, yh, WB, "Symbiont load", [
    "featureCounts, PGAP GFF, CDS / locus_tag",
    "+ coverage breadth (samtools depth, MAPQ >= 20)",
    "counted at split, dedup and assignment stages"], "sym")
down(b_hdd, b_hfc, C["host"][1]); down(b_sdd, b_sfc, C["sym"][1])

yh = b_hfc.bot - GAP
b_de = B(XH, yh, WB, "Differential expression", [
    "DESeq2, design ~ group (condition x time point)",
    "34 juveniles; Wald test, Benjamini-Hochberg",
    "lfcShrink (ashr); padj < 0.05 and |log2FC| > 1"], "host")
b_sed = B(XS, yh, WB, "Focused Sedimenticola mapping", [
    "bowtie2 --end-to-end --sensitive, MAPQ >= 20",
    "S. thiotaurini genome alone (4.0 Mb)",
    "untreated arm defines the cross-mapping floor"], "sym")
down(b_hfc, b_de, C["host"][1]); down(b_sfc, b_sed, C["sym"][1])

yh = b_de.bot - GAP
b_con = B(XH, yh, WB, "Contrasts", [
    "treatment vs untreated, within time point",
    "T2 / T3 vs T1, within arm",
    "interaction (difference-in-differences)",
    "direct Sedimenticola vs Codakia enrichment"], "out")
b_est = B(XS, yh, WB, "Symbiont establishment", [
    "coverage breadth per sample, adult positive",
    "controls as an internal reference",
    "Mann-Whitney vs untreated, pooled over time;",
    "Spearman for the within-arm time trend"], "out")
down(b_de, b_con, C["out"][1]); down(b_sed, b_est, C["sym"][1])

yh = b_con.bot - GAP
b_pat = B(XH, yh, WB, "Expression patterns  P01-P10", [
    "424 DE genes, z-scored across the 12 group means",
    "hierarchical clustering, cut into ten patterns",
    "trajectories as log2FC vs untreated at T1"], "out")
down(b_con, b_pat, C["out"][1])

yh = b_pat.bot - GAP
b_fun = B(XH, yh, WB, "Functional analysis", [
    "hypergeometric GO enrichment (base R)",
    "domain-based gene sets, anchored word-safe",
    "patterns; gene-level membership in Table S5"], "out")
down(b_pat, b_fun, C["out"][1])

b_ann = B(XS, b_fun.top + 7, WB, "Functional annotation", [
    "InterProScan on BRAKER proteins:",
    "77,400 domain hits over 14,665 genes",
    "interpro2go -> 23,542 GO pairs (10,001 genes)"], "side",
    ts=7.6, bs=6.3)
side(b_ann, b_fun)

b_no = B(XS, b_ann.bot - GAP, WB, "Assessed and set aside", [
    "StringTie reference-guided assembly - raised",
    "assignment from 17.1 % to 22.2 % only; BRAKER",
    "retained, StringTie kept as a sensitivity analysis",
    "WGCNA - too few samples for a stable network",
    "Symbiont gene-level testing - too few reads"], "side",
    ts=7.6, bs=6.3)

# ------------------------------------------------------------------ legend
yl = min(b_fun.bot, b_no.bot) - 7
for i, (k, t) in enumerate([
        ("pre", "preprocessing, both organisms"), ("host", "host branch"),
        ("sym", "symbiont branch"), ("out", "analysis output"),
        ("side", "side input / not used")]):
    x = i * 20.2
    fc, ec = C[k]
    ax.add_patch(FancyBboxPatch((x, yl), 2.8, 2.1,
                 boxstyle="round,pad=0,rounding_size=.5",
                 facecolor=fc, edgecolor=ec, linewidth=.8))
    ax.text(x + 3.6, yl + 1.05, t, fontsize=6.4, va="center", color="#555555")

ax.text(0, yl - 4.2,
        "Software: inject_umi.py (custom), fastp, bowtie2 2.5.5, "
        "STAR 2.7.11b, SAMtools 1.21, umi_tools, Subread/featureCounts 2.1.1, "
        "R 4.5.2 with DESeq2\nand ashr, InterProScan, skani, sourmash, "
        "StringTie. Full parameters are in the scripts accompanying this "
        "report.", fontsize=6.4, color="#777777", va="top")

ax.set_ylim(yl - 11, YMAX)
for ext in ("pdf", "png"):
    fig.savefig(os.path.join(OUT, f"FigS_pipeline_schema.{ext}"),
                dpi=300, bbox_inches="tight")
plt.close(fig)
print("wrote FigS_pipeline_schema")
