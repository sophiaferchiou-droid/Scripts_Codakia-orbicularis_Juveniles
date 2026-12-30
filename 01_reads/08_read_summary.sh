#!/usr/bin/env bash
# Read accounting across the whole pipeline, per sample.
# Login node, seconds.   bash scripts/08_read_summary.sh
#
# Columns are FRAGMENTS (pairs) at each stage, so numbers are comparable:
#   raw        input pairs to fastp
#   clean      after adapter/quality trimming
#   mRNA       after rRNA removal
#   uniq_map   uniquely mapped by STAR
#   host/endoluc  primary mapped in the split BAM
#   *_dedup    after umi_tools
#   dup%       duplication rate for that organism
set -euo pipefail

PIPELINE_ROOT="${PIPELINE_ROOT:-/lisc/data/scratch/dome/petersen/ferchiou/Codakia_Transcriptomics}"

source "${PIPELINE_ROOT}/scripts/config.sh"

A=$ANALYSIS
OUT=$A/read_summary.tsv

hdr="sample_id\tcondition\ttime\traw\tclean\trRNA%\tmRNA\tuniq%\thost\thost_dedup\thost_dup%\tendoluc\tendoluc_dedup"
echo -e "$hdr" > "$OUT"

while IFS=$'\t' read -r s run tr tm cond tp; do
    [ -z "${s:-}" ] && continue

    # fastp json: read1_before/after are READS; /2 gives pairs
    fj="$A/02_fastp/${s}.fastp.json"
    raw=NA; clean=NA
    if [ -s "$fj" ]; then
        raw=$(grep -m1 -A2 '"before_filtering"' "$fj" | grep -oP '(?<="total_reads":)[0-9]+' | head -1)
        clean=$(grep -m1 -A2 '"after_filtering"' "$fj" | grep -oP '(?<="total_reads":)[0-9]+' | head -1)
        [ -n "$raw" ] && raw=$((raw/2))
        [ -n "$clean" ] && clean=$((clean/2))
    fi

    # rRNA stats
    rr=NA; mrna=NA
    rl="$A/03_rrna_filtered/${s}_rrna_stats.log"
    [ -s "$rl" ] && rr=$(grep -oP '[0-9.]+(?=% overall alignment rate)' "$rl" || echo NA)
    rs="$A/03_rrna_filtered/${s}.rrna_summary.tsv"
    [ -s "$rs" ] && mrna=$(cut -f4 "$rs")

    # STAR
    uq=NA
    sl="$A/04_star_competitive/${s}_Log.final.out"
    [ -s "$sl" ] && uq=$(grep -oP '(?<=Uniquely mapped reads % \|\t)[0-9.]+' "$sl" || echo NA)

    # split + dedup, per organism (flagstat "primary mapped" counts READS)
    get() { [ -s "$1" ] && grep 'primary mapped' "$1" | head -1 | awk '{print int($1/2)}' || echo NA; }
    h=$(get "$A/05_bam_split/host/${s}.host.flagstat")
    hd=$(get "$A/06_dedup/host/${s}.host.dedup.flagstat")
    e=$(get "$A/05_bam_split/endoluc/${s}.endoluc.flagstat")
    ed=$(get "$A/06_dedup/endoluc/${s}.endoluc.dedup.flagstat")

    hdup=NA
    if [ "$h" != "NA" ] && [ "$hd" != "NA" ] && [ "$h" -gt 0 ] 2>/dev/null; then
        hdup=$(awk -v a="$h" -v b="$hd" 'BEGIN{printf "%.1f", 100-100*b/a}')
    fi

    printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" \
        "$s" "$cond" "$tp" "$raw" "$clean" "$rr" "$mrna" "$uq" \
        "$h" "$hd" "$hdup" "$e" "$ed" >> "$OUT"
done < <(tail -n +2 "$SAMPLE_SHEET")

column -t -s$'\t' "$OUT"

echo
echo "== means by condition =="
awk -F'\t' 'NR>1 && $4!="NA" {
    n[$2]++; raw[$2]+=$4; mr[$2]+=$7; h[$2]+=$9; hd[$2]+=$10; e[$2]+=$12; ed[$2]+=$13
} END {
    printf "  %-15s %10s %10s %10s %10s %8s %8s\n","condition","raw","mRNA","host","host_dedup","endoluc","dedup"
    for (c in n) printf "  %-15s %10.0f %10.0f %10.0f %10.0f %8.0f %8.0f\n",
        c, raw[c]/n[c], mr[c]/n[c], h[c]/n[c], hd[c]/n[c], e[c]/n[c], ed[c]/n[c]
}' "$OUT" | sort

echo
echo "== retention through the pipeline (all samples) =="
awk -F'\t' 'NR>1 && $4!="NA" && $4>0 {
    raw+=$4; cl+=$5; mr+=$7; h+=$9; hd+=$10
} END {
    printf "  raw pairs        %12.0f  100.0%%\n", raw
    printf "  after fastp      %12.0f  %5.1f%%\n", cl, 100*cl/raw
    printf "  after rRNA       %12.0f  %5.1f%%\n", mr, 100*mr/raw
    printf "  host mapped      %12.0f  %5.1f%%\n", h, 100*h/raw
    printf "  host deduped     %12.0f  %5.1f%%\n", hd, 100*hd/raw
}' "$OUT"

echo
echo "written: $OUT"
