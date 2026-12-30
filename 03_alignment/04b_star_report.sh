#!/usr/bin/env bash
# Collate STAR mapping stats across samples. Login node, seconds.
#   bash scripts/rnaseq/04b_star_report.sh
set -euo pipefail

PIPELINE_ROOT="${PIPELINE_ROOT:-/lisc/data/scratch/dome/petersen/ferchiou/Codakia_Transcriptomics}"

source "${PIPELINE_ROOT}/scripts/config.sh"

OUT=$ANALYSIS/04_star_competitive
REP=$OUT/star_summary_all.tsv

printf "sample_id\tcondition\ttimepoint\tstrictness\tunique_pct\ttoo_short_pct\tmismatch_pct\n" > "$REP"

while IFS=$'\t' read -r sample run treat time cond tp; do
    f="$OUT/${sample}.star_summary.tsv"
    if [ -s "$f" ]; then
        IFS=$'\t' read -r s st u sh mm < "$f"
        printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\n" "$sample" "$cond" "$tp" "$st" "$u" "$sh" "$mm" >> "$REP"
    else
        printf "%s\t%s\t%s\tNA\tNA\tNA\tNA\n" "$sample" "$cond" "$tp" >> "$REP"
    fi
done < <(tail -n +2 "$SAMPLE_SHEET")

DONE=$(awk -F'\t' 'NR>1 && $5!="NA"' "$REP" | wc -l)
TOTAL=$(( $(wc -l < "$REP") - 1 ))
echo "samples with results: ${DONE} / ${TOTAL}"
echo
[ "$DONE" -eq 0 ] && { echo "Nothing to report yet - is the array still running?"; exit 0; }

column -t -s$'\t' "$REP"

echo
echo "== mean unique mapping by condition =="
awk -F'\t' 'NR>1 && $5!="NA" {s[$2]+=$5; n[$2]++}
    END{for(c in s) printf "  %-16s %5.1f%%  (n=%d)\n", c, s[c]/n[c], n[c]}' "$REP"

echo
cat <<'NOTES'
== how to read this ==

 unique 70-85%, too_short <10%   Healthy for a same-species reference.

 unique 50-60%, too_short >30%,
 mismatch ~1.5%                  Reads align CLEANLY but partially. Not
                                 species divergence - assembly fragmentation
                                 and incomplete annotation. Lenient
                                 thresholds are appropriate.

 unique low, mismatch >5%        Genuine sequence divergence: wrong species,
                                 or heavy contamination.

 unique varying WITH condition   Look closely. The sediment and enrichment
                                 arms may carry real non-host content, which
                                 is biology, not a mapping problem. The same
                                 pattern in Untreated would not be.
NOTES
