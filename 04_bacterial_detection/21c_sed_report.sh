#!/usr/bin/env bash
# Collate the Sedimenticola mapping. Login node, seconds.
set -euo pipefail
PIPELINE_ROOT="${PIPELINE_ROOT:-/lisc/data/scratch/dome/petersen/ferchiou/Codakia_Transcriptomics}"

source "${PIPELINE_ROOT}/scripts/config.sh"
OUT=$ANALYSIS/21_sedimenticola
REP=$OUT/sedimenticola_summary.tsv

printf "sample\tgroup\tinput_pairs\tmapped_reads\tpct_reads\tbreadth_pct\n" > "$REP"
cat "$OUT"/*.sed_summary.tsv 2>/dev/null | sort -k2,2 -k1,1 >> "$REP"
column -t -s$'\t' "$REP" 2>/dev/null || cat "$REP"

echo
echo "== mean by group =="
awk -F'\t' 'NR>1{n[$2]++; m[$2]+=$4; p[$2]+=$5; b[$2]+=$6}
  END{printf "  %-20s %10s %10s %10s\n","group","reads","pct","breadth%";
      for(g in n) printf "  %-20s %10.0f %10.5f %10.2f\n", g, m[g]/n[g], p[g]/n[g], b[g]/n[g]}' "$REP" | sort

echo
cat <<'NOTES'
== reading this ==
 Compare each Sedimenticola group against Untreated at the SAME timepoint.
 Untreated defines the host cross-mapping floor; only the excess above it is
 evidence of the bacterium.

 BREADTH is the stronger evidence. Host reads cross-mapping onto conserved
 bacterial genes concentrate on few loci, giving low breadth however many
 reads accumulate. A real population spreads across the genome.
   breadth < 1%   : cross-mapping, regardless of read count
   breadth 1-10%  : low-abundance presence, interpret with care
   breadth > 10%  : organism genuinely present
NOTES
