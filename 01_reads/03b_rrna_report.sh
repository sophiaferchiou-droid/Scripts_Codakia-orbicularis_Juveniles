#!/usr/bin/env bash
# Collate rRNA filtering stats across all samples. Login node, seconds.
#   bash scripts/03b_rrna_report.sh
set -euo pipefail

PIPELINE_ROOT="${PIPELINE_ROOT:-/lisc/data/scratch/dome/petersen/ferchiou/Codakia_Transcriptomics}"

source "${PIPELINE_ROOT}/scripts/config.sh"

OUT=$ANALYSIS/03_rrna_filtered
REP=$OUT/rrna_summary_all.tsv

printf "sample_id\tcondition\ttimepoint\tinput_pairs\trrna_pct\tkept_pairs\n" > "$REP"

while IFS=$'\t' read -r sample run treat time cond tp; do
    f="$OUT/${sample}.rrna_summary.tsv"
    if [ -s "$f" ]; then
        IFS=$'\t' read -r s total pct kept < "$f"
        printf "%s\t%s\t%s\t%s\t%s\t%s\n" "$sample" "$cond" "$tp" "$total" "$pct" "$kept" >> "$REP"
    else
        printf "%s\t%s\t%s\tNA\tNA\tNA\n" "$sample" "$cond" "$tp" >> "$REP"
    fi
done < <(tail -n +2 "$SAMPLE_SHEET")

column -t -s$'\t' "$REP"

echo
echo "== rRNA % by condition =="
awk -F'\t' 'NR>1 && $5!="NA" {s[$2]+=$5; n[$2]++}
    END{for(c in s) printf "  %-16s mean %.1f%%  (n=%d)\n", c, s[c]/n[c], n[c]}' "$REP"

echo
echo "== samples missing results =="
awk -F'\t' 'NR>1 && $4=="NA" {print "  "$1}' "$REP" || echo "  none"

echo
cat <<'NOTES'
== how to read this ==

 <5%    Efficient rRNA depletion. Normal for a well-executed Ribo-Zero /
        RiboCop prep.

 5-30%  Typical for rRNA-depleted libraries from a non-model host, where
        the depletion probes match imperfectly. Nothing to fix.

 30-70% Substantial residual rRNA. Reduces effective depth but is workable;
        just note the real per-sample depth is lower than the raw counts
        suggest.

 >70%   Something is wrong - either depletion largely failed, or these are
        total-RNA libraries.

 <1% across every sample, WITH very low symbiont signal later
        Suggests poly-A selection rather than rRNA depletion. Poly-A capture
        removes rRNA incidentally AND removes bacterial mRNA, which is not
        polyadenylated. If the sourmash screen also shows near-zero symbiont
        content, that is the explanation, and the symbiont arm of this
        project would need different libraries rather than different
        parameters.

 Also watch for rRNA % varying systematically WITH treatment. Because the
 reference contains both host and symbiont rRNA, a shift can reflect a real
 change in the host:symbiont ratio rather than a prep artefact - which is
 itself a result worth keeping.
NOTES
