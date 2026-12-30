#!/usr/bin/env python3
"""
Build Table S1: stability of housekeeping genes across treatment-versus-untreated
contrasts.

Genes are assigned to housekeeping categories by whole-word matching against the
merged annotation (InterProScan descriptions, Swiss-Prot descriptions and gene
names). Each category is then summarised over the matched treatment-versus-
untreated contrasts: how many of its genes were tested, how many were
differentially expressed, and the largest effect and smallest adjusted P value
observed for any of its genes in any contrast.

Two files are written:
  <out>            per-category summary   -> Table S1
  <out>.genes.tsv  per-gene detail        -> underlying data / deposit

Usage
-----
  python3 13_housekeeping_table.py \
      --annotation analysis/11_blastp_swissprot/gene_annotation_master.tsv \
      --de 'analysis/09_deseq2_main/annotated/*_vs_Untreated_*.annotated.csv' \
      --out analysis/11_blastp_swissprot/TableS1_housekeeping.tsv

Quote --de so the shell does not expand it; the script does the globbing and
prints which contrast files it used, so the contrast set is explicit and can be
checked against the methods.
"""

import argparse
import csv
import glob
import math
import re
import sys
from collections import OrderedDict

# Category definitions. These are the gene sets as reported; if you change them,
# change the methods to match. Patterns are case-insensitive and anchored on word
# boundaries so that e.g. "actin" does not match "actin-binding".
CATEGORIES = OrderedDict([
    ("Tubulin",           r"\btubulin\b"),
    ("Polyubiquitin",     r"\bpolyubiquitin\b|ubiquitin-(?:40S|60S|ribosomal)"),
    ("Cyclophilin",       r"\bcyclophilin\b|peptidyl-prolyl cis-trans isomerase"),
    ("ATP synthase",      r"\bATP synthase\b"),
    ("Actin",             r"\bactin\b(?![- ](?:binding|related|depolymeri))"),
    ("GAPDH",             r"glyceraldehyde-3-phosphate dehydrogenase|\bGAPDH\b"),
    ("Elongation factor", r"\belongation factor\b"),
    ("Ribosomal protein", r"\bribosomal protein\b"),
])

EXCLUDE = re.compile(r"ubiquitin[- ](?:ligase|conjugating|specific|carboxyl|"
                     r"hydrolase|thioesterase)|deubiquitin", re.I)


def na(v):
    v = (v or "").strip().strip('"')
    return "" if v.upper() in ("", "NA", "NAN", "NONE", "-") else v


def fnum(v):
    try:
        f = float(na(v))
        return None if math.isnan(f) else f
    except (TypeError, ValueError):
        return None


def load_annotation(path):
    ann = {}
    with open(path, newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            g = na(r.get("gene_id"))
            if not g:
                continue
            ann[g] = {
                "text": " ".join(na(r.get(k)) for k in
                                 ("interpro_desc", "sprot_desc", "sprot_gene")),
                "label": na(r.get("best_label")) or "unannotated",
                "tested": na(r.get("tested")) == "yes",
            }
    return ann


def assign(ann):
    """gene -> category. A gene is placed in at most one category, first match."""
    out = {}
    for g, a in ann.items():
        if not a["tested"] or EXCLUDE.search(a["text"]):
            continue
        for cat, pat in CATEGORIES.items():
            if re.search(pat, a["text"], re.I):
                out[g] = cat
                break
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--annotation", required=True)
    ap.add_argument("--de", required=True,
                    help="glob for the contrast CSVs (quote it)")
    ap.add_argument("--out", required=True)
    ap.add_argument("--alpha", type=float, default=0.05)
    a = ap.parse_args()

    ann = load_annotation(a.annotation)
    cat_of = assign(ann)
    if not cat_of:
        sys.exit("ERROR: no genes matched any housekeeping category.")

    files = sorted(glob.glob(a.de, recursive=True))
    if not files:
        sys.exit(f"ERROR: --de matched no files: {a.de}")
    print(f"contrasts used ({len(files)}):")
    for f in files:
        print(f"  {f}")

    # gene -> {max|lfc|, min padj, n_sig, baseMean}
    stat = {g: {"lfc": 0.0, "padj": None, "nsig": 0, "base": None, "where": ""}
            for g in cat_of}
    for f in files:
        with open(f, newline="") as fh:
            for r in csv.DictReader(fh):
                g = na(r.get("gene_id"))
                if g not in stat:
                    continue
                lfc, padj, bm = (fnum(r.get("log2FoldChange")),
                                 fnum(r.get("padj")), fnum(r.get("baseMean")))
                s = stat[g]
                if bm is not None:
                    s["base"] = bm
                if lfc is not None and abs(lfc) > abs(s["lfc"]):
                    s["lfc"] = lfc
                if padj is not None:
                    if s["padj"] is None or padj < s["padj"]:
                        s["padj"] = padj
                    if padj < a.alpha:
                        s["nsig"] += 1
                        s["where"] = (s["where"] + ";" if s["where"] else "") + \
                            f.rsplit("/", 1)[-1].replace(".annotated.csv", "")

    # per-gene detail
    detail = a.out + ".genes.tsv"
    with open(detail, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["gene_id", "category", "annotation", "baseMean",
                    "max_abs_log2FC", "min_padj", "n_contrasts_significant",
                    "significant_in"])
        for g in sorted(cat_of, key=lambda x: (cat_of[x], x)):
            s = stat[g]
            w.writerow([g, cat_of[g], ann[g]["label"],
                        "" if s["base"] is None else f"{s['base']:.1f}",
                        f"{s['lfc']:.3f}",
                        "" if s["padj"] is None else f"{s['padj']:.3g}",
                        s["nsig"], s["where"]])

    # per-category summary
    with open(a.out, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["Category", "Genes tested", "Genes DE in any contrast",
                    "Max |log2FC|", "Min adjusted P", "Median baseMean"])
        tot = nsig_tot = 0
        maxl = 0.0
        minp = None
        for cat in CATEGORIES:
            gs = [g for g in cat_of if cat_of[g] == cat]
            if not gs:
                continue
            ml = max(abs(stat[g]["lfc"]) for g in gs)
            ps = [stat[g]["padj"] for g in gs if stat[g]["padj"] is not None]
            bs = sorted(stat[g]["base"] for g in gs if stat[g]["base"] is not None)
            nsig = sum(1 for g in gs if stat[g]["nsig"] > 0)
            tot += len(gs); nsig_tot += nsig
            maxl = max(maxl, ml)
            if ps:
                minp = min(ps) if minp is None else min(minp, min(ps))
            w.writerow([cat, len(gs), nsig, f"{ml:.2f}",
                        f"{min(ps):.2f}" if ps else "",
                        f"{bs[len(bs)//2]:.0f}" if bs else ""])
        w.writerow(["Total", tot, nsig_tot, f"{maxl:.2f}",
                    f"{minp:.2f}" if minp is not None else "", ""])

    print(f"\nhousekeeping genes assigned : {len(cat_of)}")
    print(f"DE in >=1 contrast          : {sum(1 for g in cat_of if stat[g]['nsig'])}")
    print(f"largest |log2FC| observed   : "
          f"{max(abs(stat[g]['lfc']) for g in cat_of):.3f}")
    print(f"\nTable S1 -> {a.out}\nper-gene -> {detail}")
    bad = [g for g in cat_of if stat[g]["nsig"]]
    if bad:
        print("\nDifferentially expressed housekeeping genes:")
        for g in sorted(bad):
            print(f"  {g:<9} {cat_of[g]:<18} log2FC={stat[g]['lfc']:+.2f} "
                  f"padj={stat[g]['padj']:.3g}  [{stat[g]['where']}]")


if __name__ == "__main__":
    main()
