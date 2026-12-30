#!/usr/bin/env bash
# GO enrichment across the contrasts worth testing.
#   bash scripts/run_go_all.sh
set -euo pipefail
ROOT="${ROOT:-/lisc/data/scratch/dome/petersen/ferchiou/Codakia_Transcriptomics}"

cd "$ROOT"
module load R/4.5.2-gfbf-2025b 2>/dev/null || true

for f in \
  analysis/09_deseq2_main/Sedimenticola_vs_Untreated_T1.csv \
  analysis/09_deseq2_main/EnrichCod_vs_Untreated_T1.csv \
  analysis/09_deseq2_main/Sedimenticola_T3_vs_T1.csv \
  analysis/09_deseq2_main/EnrichCod_T3_vs_T1.csv \
  analysis/09_deseq2_main/CrudeSed_T3_vs_T1.csv \
  analysis/09_deseq2_main/Untreated_T3_vs_T1.csv \
  analysis/09_deseq2_extra/INT_Sedimenticola_T3vsT1.csv \
  analysis/09_deseq2_extra/INT_Sedimenticola_T2vsT1.csv \
  analysis/09_deseq2_extra/INT_EnrichCod_T3vsT1.csv ; do
    [ -s "$f" ] || { echo "skip (missing): $f"; continue; }
    echo
    echo "=================================================================="
    Rscript scripts/go_enrichment.R "$f" 2>&1 | grep -v '^Loading\|^Attaching\|masked\|Welcome\|Vignettes\|citation'
done
echo
echo "all GO tables -> $ROOT/analysis/12_go"
