#!/usr/bin/env bash
# Collate the symbiont panel results. Login node, seconds.
#   bash scripts/rnaseq/06c_panel_report.sh
set -euo pipefail

PIPELINE_ROOT="${PIPELINE_ROOT:-/lisc/data/scratch/dome/petersen/ferchiou/Codakia_Transcriptomics}"

source "${PIPELINE_ROOT}/scripts/config.sh"

OUT=$ANALYSIS/06_panel
MAP=$WORK/02_derep/clusters_ANI95p0.tsv
REP=$OUT/panel_summary.tsv

DONE=$(ls "$OUT"/*.panel_counts.tsv 2>/dev/null | wc -l)
echo "samples with panel results: ${DONE}"
[ "$DONE" -eq 0 ] && { echo "Nothing yet - is the array still running?"; exit 0; }

# long format: sample, condition, timepoint, panel_id, reads
printf "sample_id\tcondition\ttimepoint\tpanel_id\treads\n" > "$REP"
while IFS=$'\t' read -r s run tr tm cond tp; do
    f="$OUT/${s}.panel_counts.tsv"
    [ -s "$f" ] || continue
    awk -F'\t' -v s="$s" -v c="$cond" -v t="$tp" 'BEGIN{OFS="\t"}{print s,c,t,$1,$2}' "$f" >> "$REP"
done < <(tail -n +2 "$SAMPLE_SHEET")

echo
echo "== which genome wins, per sample =="
awk -F'\t' 'NR>1 {if ($5+0 > best[$1]) {best[$1]=$5+0; win[$1]=$4; cond[$1]=$2"/"$3}}
    END{for (s in win) printf "  %-10s %-8s %-28s %8d reads\n", s, cond[s], win[s], best[s]}' "$REP" | sort -k2

echo
echo "== total reads per panel member, summed over all samples =="
awk -F'\t' 'NR>1 {t[$4]+=$5} END{for(g in t) printf "  %-28s %10d\n", g, t[g]}' "$REP" | sort -k2 -rn | head -15

echo
echo "== per-condition totals for the top genomes =="
TOP=$(awk -F'\t' 'NR>1{t[$4]+=$5} END{for(g in t) print t[g]"\t"g}' "$REP" | sort -rn | head -5 | cut -f2)
for g in $TOP; do
    echo "  [$g]"
    awk -F'\t' -v g="$g" 'NR>1 && $4==g {t[$2"_"$3]+=$5; n[$2"_"$3]++}
        END{for(k in t) printf "     %-22s %8d  (n=%d)\n", k, t[k], n[k]}' "$REP" | sort
done

echo
cat <<'NOTES'
== how to read this ==

 The panel makes genomes COMPETE. A read counted for genome X matched X
 better than the other 31 candidates, at MAPQ>=10 (uniquely assigned).

 If REF_Endolucinida or an endolucinida representative wins consistently,
 the current reference is right and nothing needs changing.

 If a different lineage wins in the treated arms - especially with a T1->T3
 increase - that is the genome to add to the main competitive reference,
 with a Bakta/Prokka annotation, then rerun from 04a.

 Watch Untreated: whatever it shows is the floor. Host reads cross-mapping
 onto bacterial genomes affect every panel member similarly, so judge a
 genome by how far it rises ABOVE its own Untreated level, not by raw counts.

 The positive controls (PLR, PRR) had 7.4% and 22.6% symbiont against
 Endolucinida, so they are the calibration point: whichever genome wins
 THERE is the symbiont this system actually contains.
NOTES
