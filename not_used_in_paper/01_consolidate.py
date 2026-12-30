#!/usr/bin/env python3
"""Consolidate every DE contrast into one summary + a supplementary workbook."""
import os, glob, re
import pandas as pd, numpy as np

IN  = "/home/claude/paper_in/CSV_Lukas_Report"
OUT = "/home/claude/paper_out"
os.makedirs(OUT, exist_ok=True)

ALPHA, LFC = 0.05, 1.0

# ---------------------------------------------------------------- load all
files = sorted(glob.glob(os.path.join(IN, "*.csv")))
res = {}
for f in files:
    nm = os.path.basename(f).replace(".annotated.csv", "").replace(".csv", "")
    if nm in ("sed_vs_enrich_summary", "sed_vs_enrich_T1_classified"):
        continue
    d = pd.read_csv(f)
    if "log2FoldChange" not in d.columns:
        continue
    res[nm] = d

print(f"loaded {len(res)} contrasts")

# ---------------------------------------------------------------- summary
rows = []
for nm, d in res.items():
    s = d[(d.padj < ALPHA) & (d.log2FoldChange.abs() > LFC)]
    sp = d[d.padj < ALPHA]
    rows.append(dict(
        contrast=nm, tested=len(d),
        sig=len(s), up=int((s.log2FoldChange > 0).sum()),
        down=int((s.log2FoldChange < 0).sum()),
        sig_padj_only=len(sp),
        median_abs_lfc=round(float(s.log2FoldChange.abs().median()), 2) if len(s) else np.nan,
        max_abs_lfc=round(float(s.log2FoldChange.abs().max()), 2) if len(s) else np.nan))

summ = pd.DataFrame(rows)


def kind(n):
    if n.startswith("Sed_vs_Enrich"):          return "1_direct_Sed_vs_Enrich"
    if "_vs_Untreated_" in n:                  return "2_treatment_vs_Untreated"
    if re.search(r"_T[23]_vs_T1$", n):         return "3_time_within_arm"
    return "4_other"


summ["block"] = summ.contrast.map(kind)
summ = summ.sort_values(["block", "contrast"]).reset_index(drop=True)
summ.to_csv(os.path.join(OUT, "TableS1_DE_summary_all_contrasts.csv"), index=False)
print("\n== DE summary ==")
print(summ[["block", "contrast", "tested", "sig", "up", "down",
            "sig_padj_only"]].to_string(index=False))

# ---------------------------------------------------- union of DE genes
union = {}
for nm, d in res.items():
    s = d[(d.padj < ALPHA) & (d.log2FoldChange.abs() > LFC)]
    for g, l in zip(s.gene_id, s.log2FoldChange):
        union.setdefault(g, {})[nm] = round(float(l), 3)
print(f"\nunion of DE genes across all contrasts: {len(union)}")

ann = None
for nm in ("Sedimenticola_vs_Untreated_T1", "EnrichCod_vs_Untreated_T1"):
    if nm in res:
        a = res[nm][["gene_id", "db", "accession", "description",
                     "interpro", "interpro_desc"]].drop_duplicates("gene_id")
        ann = a if ann is None else ann
U = pd.DataFrame([{"gene_id": g, **v} for g, v in union.items()])
U = U.merge(ann, on="gene_id", how="left")
U["n_contrasts"] = U[[c for c in U.columns if c in res]].notna().sum(axis=1)
front = ["gene_id", "n_contrasts", "interpro_desc", "description", "interpro",
         "db", "accession"]
U = U[front + [c for c in U.columns if c not in front]]
U = U.sort_values("n_contrasts", ascending=False)
U.to_csv(os.path.join(OUT, "TableS2_DE_gene_union_matrix.csv"), index=False)

# ---------------------------------------------------------------- workbook
pats  = pd.read_csv(os.path.join(IN, "Patterns/pattern_membership.csv"))
plfc  = pd.read_csv(os.path.join(IN, "Patterns/pattern_lfc_matrix_vs_UntrT1.csv"))
cls   = pd.read_csv(os.path.join(IN, "sed_vs_enrich_T1_classified.csv"))
go = {os.path.basename(f).replace("_GO.csv", ""): pd.read_csv(f)
      for f in sorted(glob.glob(os.path.join(IN, "GO/*.csv")))}

xl = os.path.join(OUT, "Supplementary_Tables.xlsx")
with pd.ExcelWriter(xl, engine="openpyxl") as w:
    summ.to_excel(w, "S1_DE_summary", index=False)
    U.to_excel(w, "S2_DE_union", index=False)
    for nm, d in sorted(res.items()):
        s = d[(d.padj < ALPHA) & (d.log2FoldChange.abs() > LFC)].copy()
        if not len(s):
            continue
        s = s.sort_values("padj")
        sheet = nm.replace("_vs_Untreated_", "_vU_").replace(
            "Sedimenticola", "Sed").replace("EnrichCod", "Enr")[:31]
        s.to_excel(w, sheet, index=False)
    pats.to_excel(w, "S_pattern_membership", index=False)
    plfc.to_excel(w, "S_pattern_lfc_matrix", index=False)
    cls.to_excel(w, "S_SedvsEnr_T1_classified", index=False)
    for k, d in go.items():
        d.to_excel(w, ("GO_" + k.replace("_vs_Untreated", "_vU")
                       .replace("Sedimenticola", "Sed")
                       .replace("EnrichCod", "Enr"))[:31], index=False)
print(f"\nworkbook -> {xl}")
