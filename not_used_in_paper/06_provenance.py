#!/usr/bin/env python3
"""Figure/table provenance: which script and which input file made each one."""
import os, csv
import pandas as pd

OUT = "/home/claude/paper_out"

ROWS = [
 # item, panel, script, input files, upstream origin
 ("Figure 1", "A", "R/02_fig1.R", "data/audit/merged_audit.csv; data/audit/symbiont_mapping_audit_v2.tsv",
  "22b_symbiont_mapping_audit.sh (LISC) + symbiont_trajectory.R",
  "Fig1_symbiont_establishment"),
 ("Figure 1", "B", "R/02_fig1.R", "data/audit/sedimenticola_focused_mapping.tsv",
  "21c_sed_report.sh (LISC), analysis/21_sedimenticola/",
  "Fig1_symbiont_establishment"),
 ("Figure 2", "A", "R/03_figures.R", "TableS1_DE_summary_all_contrasts.csv (built by R/01_tables.R)",
  "the 20 DESeq2 contrast CSVs in data/CSV_Lukas_Report/",
  "Fig2_DE_counts"),
 ("Figure 2", "B", "R/03_figures.R", "data/CSV_Lukas_Report/Sed_vs_EnrichCodakia_T1.csv",
  "deseq2_sed_vs_enrich.R (LISC)", "Fig2_DE_counts"),
 ("Figure 3", "-", "R/03_figures.R", "data/CSV_Lukas_Report/Patterns/pattern_lfc_matrix_vs_UntrT1.csv",
  "de_patterns.R / plot_patterns_lfc.R (LISC)",
  "Fig3_pattern_trajectories_log2FC"),
 ("Figure 4", "A,B", "R/03_figures.R", "data/CSV_Lukas_Report/Patterns/pattern_lfc_matrix_vs_UntrT1.csv",
  "de_patterns.R (LISC); modules selected by InterPro domain regex in the script",
  "Fig4_opposing_modules"),
 ("Figure 5", "-", "R/03_figures.R", "data/CSV_Lukas_Report/sed_vs_enrich_T1_classified.csv",
  "deseq2_sed_vs_enrich.R (LISC)", "Fig5_Sed_vs_Enrich_T1"),
 ("Figure S1", "-", "R/02_fig1.R", "data/audit/merged_audit.csv",
  "22b_symbiont_mapping_audit.sh + symbiont_trajectory.R (LISC)",
  "FigS1_symbiont_readcounts"),
 ("Table 1", "-", "scripts/04_report.py", "(typed in the report; sample sizes)",
  "metadata/samples.tsv", "in the .docx"),
 ("Table 2", "-", "scripts/04_report.py", "data/audit/sedimenticola_focused_mapping.tsv",
  "21c_sed_report.sh (LISC)", "in the .docx"),
 ("Table S1", "-", "R/01_tables.R", "all 20 contrast CSVs in data/CSV_Lukas_Report/",
  "deseq2_main_arms.R, deseq2_contrasts_extra.R, deseq2_sed_vs_enrich.R (LISC)",
  "TableS1_DE_summary_all_contrasts.csv"),
 ("Table S2", "-", "R/01_tables.R", "all 20 contrast CSVs in data/CSV_Lukas_Report/",
  "same as Table S1", "TableS2_DE_gene_union_matrix.csv"),
 ("Table S3", "-", "R/01_tables.R",
  "data/CSV_Lukas_Report/Patterns/pattern_membership.csv; Patterns/pattern_lfc_matrix_vs_UntrT1.csv",
  "de_patterns.R (LISC); gene sets re-derived in the script",
  "TableS3_pattern_characterisation_corrected.csv"),
 ("Table S4", "-", "R/01_tables.R", "data/CSV_Lukas_Report/Patterns/pattern_membership.csv",
  "de_patterns.R (LISC)", "TableS4_geneset_by_pattern_grid.csv"),
 ("Table S5", "-", "R/01_tables.R", "data/CSV_Lukas_Report/Patterns/pattern_membership.csv",
  "de_patterns.R (LISC)", "TableS5_geneset_membership_verified.csv"),
 ("Table S6", "-", "22b_symbiont_mapping_audit.sh (LISC)",
  "analysis/05_bam_split/endoluc/, analysis/06_dedup/endoluc/, analysis/07_counts/",
  "STAR competitive alignment -> BAM split -> umi_tools dedup",
  "TableS6_symbiont_mapping_audit.csv"),
 ("Workbook", "-", "R/01_tables.R",
  "all contrast CSVs, Patterns/*, sed_vs_enrich_T1_classified.csv, GO/*",
  "the full DESeq2 + GO pipeline", "Supplementary_Tables.xlsx"),
]

cols = ["item", "panel", "script", "input_file(s)", "upstream_origin",
        "output_file"]
df = pd.DataFrame(ROWS, columns=cols)
p = os.path.join(OUT, "TableS0_figure_provenance.csv")
df.to_csv(p, index=False)
print("wrote", p)

# markdown version for the README
md = ["| Item | Panel | Script | Input file(s) | Output |",
      "|---|---|---|---|---|"]
for r in ROWS:
    md.append(f"| {r[0]} | {r[1]} | `{r[2]}` | `{r[3]}` | `{r[5]}` |")
open(os.path.join(OUT, "figure_provenance.md"), "w").write(
    "# Figure and table provenance\n\n"
    "Paths are relative to `reproduce/`. The `upstream_origin` column in\n"
    "`TableS0_figure_provenance.csv` additionally names the cluster script\n"
    "that produced each input.\n\n" + "\n".join(md) + "\n")
print("wrote", os.path.join(OUT, "figure_provenance.md"))

pd.set_option("display.width", 250)
print()
print(df[["item", "panel", "script", "output_file"]].to_string(index=False))
