#!/usr/bin/env python3
"""Re-characterise the 10 expression patterns with verified gene sets.

The original pattern_summary.csv 'sets' column is unreliable: the
TRAF_MyD88_IRAK set was built with the regex 'Pelle', which matches
'pro-PELLE-r'. Every beta-propeller domain in the genome was counted as an
IRAK/Pelle kinase. All sets below use anchored, word-safe patterns and are
reported with the matching gene ids so each claim can be checked.
"""
import os
import pandas as pd, numpy as np

IN  = "/home/claude/paper_in/CSV_Lukas_Report"
OUT = "/home/claude/paper_out"
os.makedirs(OUT, exist_ok=True)

m    = pd.read_csv(os.path.join(IN, "Patterns/pattern_membership.csv"))
lfc  = pd.read_csv(os.path.join(IN, "Patterns/pattern_lfc_matrix_vs_UntrT1.csv"))
GRP  = [c for c in lfc.columns if "_T" in c and c not in ("gene_id", "pattern")]

# ------------------------------------------------------- verified gene sets
SETS = {
 "E3_ubiquitin_ligase":  r"E3 ubiquitin|RING finger E3|RBR family|U-box|HECT",
 "E2_conjugating":       r"Ubiquitin-conjugating enzyme",
 "Deubiquitinase_OTU":   r"ovarian tumor|Vertnin|[Dd]eubiquit",
 "Autophagy":            r"[Aa]utophagy",
 "TRAF_strict":          r"TNF receptor-associated factor",
 "MyD88_IRAK_strict":    r"MyD88|Interleukin-1 receptor-associated kinase",
 "TIR_Toll":             r"Toll/interleukin-1 receptor|Toll-like receptor",
 "NFkB_module":          r"NF-kappa",
 "bZIP_AP1_CREB":        r"[Bb]asic-leucine zipper|AP-1|CREB|C/EBP|cAMP-responsive",
 "Ets_TF":               r"Ets domain",
 "Nitrogen_metabolism":  r"Ammonium|urea transporter|Nitrate transporter|"
                         r"Glutamine [Ss]ynthetase|Glutamate dehydrogenase|"
                         r"Asparagine [Ss]ynthetase",
 "Sulfide_alt_oxidase":  r"Alternative oxidase",
 "Hexosamine_glycan":    r"Glucosamine-fructose-6-phosphate|chitin-binding|"
                         r"Cellulose/chitin",
 "Epithelial_ROS":       r"Dual oxidase|[Hh]aem peroxidase|peroxidase",
 "Glutathione_ROS_def":  r"Glutathione|FAD/NAD\(P\)-binding",
 "Aminoacyl_tRNA":       r"aminoacyl|tRNA ligase|tRNA synthetase",
 "HSP_chaperone":        r"Heat shock|[Cc]haperone|J-domain",
 "Papain_cathepsin":     r"Papain|Peptidase C1A|Cathepsin",
 "Translation_factors":  r"translation initiation|[Ee]longation factor|eIF|"
                         r"[Rr]ibosomal protein|RLI1",
 "Complement_TEP":       r"[Cc]omplement|thioester",
 "Netrin_UNC5":          r"Netrin|UNC5",
}

desc = m.interpro_desc.fillna("")
hits = {k: m.gene_id[desc.str.contains(v, regex=True, na=False)].tolist()
        for k, v in SETS.items()}

# ------------------------------------------------------- pattern shape
rows = []
for p, sub in m.groupby("pattern"):
    L = lfc[lfc.pattern == p]
    mean = L[GRP].mean()
    peak = mean.idxmax(); trough = mean.idxmin()

    # per-arm T1 response, the quantity the paper argues about
    t1 = {a: round(float(mean.get(f"{a}_T1", np.nan)), 2)
          for a in ("Untreated", "CrudeSed", "EnrichCod", "Sedimenticola")}

    sets_here = []
    for k, gl in hits.items():
        n = len(set(gl) & set(sub.gene_id))
        if n:
            sets_here.append(f"{k}={n}")

    rows.append(dict(
        pattern=p, n=len(sub),
        peak_group=peak, peak_lfc=round(float(mean.max()), 2),
        trough_group=trough, trough_lfc=round(float(mean.min()), 2),
        T1_Untreated=t1["Untreated"], T1_CrudeSed=t1["CrudeSed"],
        T1_EnrichCod=t1["EnrichCod"], T1_Sedimenticola=t1["Sedimenticola"],
        verified_sets="; ".join(sets_here) if sets_here else "-",
        top_domains="; ".join(sub.interpro_desc.dropna()
                              .value_counts().head(4).index)))

P = pd.DataFrame(rows).sort_values("pattern")
P.to_csv(os.path.join(OUT, "TableS3_pattern_characterisation_corrected.csv"),
         index=False)

pd.set_option("display.width", 300)
print("== corrected pattern characterisation ==")
print(P[["pattern", "n", "peak_group", "peak_lfc", "T1_Untreated",
         "T1_CrudeSed", "T1_EnrichCod", "T1_Sedimenticola"]].to_string(index=False))
print("\n== verified set membership ==")
for _, r in P.iterrows():
    print(f"  {r.pattern} (n={r.n:3d})  {r.verified_sets}")

# ------------------------------------------------------- the contamination
print("\n== what the original 'TRAF_MyD88_IRAK' set actually contained ==")
bad = m[desc.str.contains(r"propeller|Death-like", regex=True, na=False)]
good = m[desc.str.contains(SETS["TRAF_strict"] + "|" + SETS["MyD88_IRAK_strict"],
                           regex=True, na=False)]
print(f"  beta-propeller / death-like domain genes wrongly matched: {len(bad)}")
print(f"    {dict(bad.pattern.value_counts())}")
print(f"  genuine TRAF / MyD88 / IRAK genes in any pattern: {len(good)}")
for _, r in good.iterrows():
    print(f"    {r.gene_id}  {r.pattern}  {r.interpro_desc}")

# ------------------------------------------------------- set x pattern grid
grid = pd.DataFrame(
    {k: {p: len(set(gl) & set(sub.gene_id))
         for p, sub in m.groupby("pattern")} for k, gl in hits.items()}).T
grid["total"] = grid.sum(axis=1)
grid = grid[grid.total > 0].sort_values("total", ascending=False)
grid.to_csv(os.path.join(OUT, "TableS4_geneset_by_pattern_grid.csv"))
print("\n== gene set x pattern grid ==")
print(grid.to_string())

# gene-level set membership, so every claim is traceable
recs = [dict(gene_set=k, gene_id=g,
             pattern=m.pattern[m.gene_id == g].iloc[0],
             interpro_desc=m.interpro_desc[m.gene_id == g].iloc[0])
        for k, gl in hits.items() for g in gl]
pd.DataFrame(recs).sort_values(["gene_set", "pattern"]).to_csv(
    os.path.join(OUT, "TableS5_geneset_membership_verified.csv"), index=False)
print("\nwrote TableS3/S4/S5 ->", OUT)
