#!/usr/bin/env bash
# Symbiont mapping audit, v2.
#
# FIX vs v1: the split and dedup BAMs live in per-organism SUBDIRECTORIES
# (05_bam_split/endoluc/<sample>.endoluc.bam), so v1's glob matched nothing
# and the per-sample loop silently produced an empty table.
#
# WHAT IS ALREADY SETTLED, from the featureCounts summary v1 printed:
#   The PGAP annotation is NOT the explanation. Counting every endolucinida
#   read (Assigned + NoFeatures + Ambiguity) leaves the direction unchanged:
#   CrudeSed 277 -> 736 from T1 to T3, EnrichCod 1016 -> 378. So the
#   disagreement with the pipeline strategy table must arise BEFORE
#   featureCounts, i.e. at dedup. That is what this script measures.
#
# Run on the login node:  cd $ROOT && bash scripts/22b_symbiont_mapping_audit.sh
set -euo pipefail

ROOT="${ROOT:-/lisc/data/scratch/dome/petersen/ferchiou/Codakia_Transcriptomics}"

OUT="$ROOT/analysis/22_symbiont_load"
META="$ROOT/metadata/samples.tsv"
mkdir -p "$OUT"

module load SAMtools/1.21-GCC-13.3.0 2>/dev/null || module load SAMtools || true

SPLIT="$ROOT/analysis/05_bam_split/endoluc"
DEDUP="$ROOT/analysis/06_dedup/endoluc"
[ -d "$SPLIT" ] || SPLIT="$ROOT/analysis/05_bam_split"
[ -d "$DEDUP" ] || DEDUP="$ROOT/analysis/06_dedup"

echo "split: $SPLIT"
echo "dedup: $DEDUP"
echo
echo "== BAMs found =="
printf '  split: %s files\n' "$(find "$SPLIT" -name '*.bam' | wc -l)"
printf '  dedup: %s files\n' "$(find "$DEDUP" -name '*.bam' | wc -l)"
find "$SPLIT" -name '*.bam' | awk 'NR<=2 {print "    e.g. "$0}'
echo

GSIZE=4489993
RRNA_CONTIG="MARB01000011.1"

TSV="$OUT/symbiont_mapping_audit_v2.tsv"
printf 'sample\tcondition\ttimepoint\tsplit_total\tsplit_primary\tsplit_q20\tdedup_primary\tdup_rate_pct\trRNA_reads\trRNA_frac\tbreadth_pct\n' > "$TSV"

mapfile -t ROWS < <(awk -F'\t' 'NR>1 && $1!="" {print $1"\t"$5"\t"$6}' "$META")
echo "samples in metadata: ${#ROWS[@]}"
echo

for row in "${ROWS[@]}"; do
    S=$(printf '%s' "$row" | cut -f1)
    CND=$(printf '%s' "$row" | cut -f2)
    TP=$(printf '%s' "$row" | cut -f3)

    SB=$(find "$SPLIT" -name "${S}.endoluc*.bam" ! -name '*dedup*' | awk 'NR==1')
    [ -z "$SB" ] && SB=$(find "$SPLIT" -name "${S}.*.bam" ! -name '*dedup*' | awk 'NR==1')
    if [ -z "$SB" ]; then echo "  !! no split BAM for $S"; continue; fi
    [ -s "${SB}.bai" ] || samtools index -@ 4 "$SB" 2>/dev/null || true

    TOT=$(samtools view -c "$SB")
    PRI=$(samtools view -c -F 0x904 "$SB")
    Q20=$(samtools view -c -F 0x904 -q 20 "$SB")

    RR=0
    if samtools idxstats "$SB" 2>/dev/null | cut -f1 | grep -qx "$RRNA_CONTIG"; then
        RR=$(samtools view -c -F 0x904 "$SB" "$RRNA_CONTIG" 2>/dev/null || printf 0)
    fi
    RRF=$(awk -v r="$RR" -v p="$PRI" 'BEGIN{printf "%.4f", (p>0? r/p : 0)}')

    COVBP=$(samtools depth -Q 20 "$SB" 2>/dev/null | awk '$3>0{n++} END{print n+0}')
    BR=$(awk -v c="$COVBP" -v g="$GSIZE" 'BEGIN{printf "%.4f", 100*c/g}')

    DD="NA"; DUP="NA"
    DB=$(find "$DEDUP" -name "${S}.endoluc*.bam" | awk 'NR==1')
    if [ -n "$DB" ] && [ -s "$DB" ]; then
        DD=$(samtools view -c -F 0x904 "$DB")
        DUP=$(awk -v d="$DD" -v p="$PRI" 'BEGIN{printf "%.1f", (p>0? 100*(1-d/p) : 0)}')
    fi

    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
      "$S" "$CND" "$TP" "$TOT" "$PRI" "$Q20" "$DD" "$DUP" "$RR" "$RRF" "$BR" >> "$TSV"
    printf '  %-8s %-14s %-3s  split=%-8s dedup=%-7s dup=%-6s rRNA=%-7s breadth=%s%%\n' \
      "$S" "$CND" "$TP" "$PRI" "$DD" "${DUP}%" "$RRF" "$BR"
done

echo
echo "== group means =="
awk -F'\t' '
  NR>1 && $2!="" {
    k=$2"_"$3; n[k]++
    pri[k]+=$5; q20[k]+=$6; rr[k]+=$10; br[k]+=$11
    if ($7!="NA") { dd[k]+=$7; du[k]+=$8; dn[k]++ }
  }
  END {
    printf "%-22s %3s %11s %11s %9s %9s %9s\n","group","n","split_pri","dedup_pri","dup_rate","rRNA_frac","breadth%"
    for (k in n)
      printf "%-22s %3d %11.0f %11s %8s%% %9.3f %9.4f\n", k, n[k], pri[k]/n[k],
        (dn[k]? sprintf("%.0f",dd[k]/dn[k]) : "NA"),
        (dn[k]? sprintf("%.1f",du[k]/dn[k]) : "NA"), rr[k]/n[k], br[k]/n[k]
  }' "$TSV" | sort

echo
echo "Table -> $TSV"
echo
echo "READING IT"
echo " * If split_pri rises T1->T3 in EnrichCod while dedup_pri falls, the"
echo "   strategy-table numbers were PCR duplicates and the dedup numbers win."
echo " * dup_rate is the number to compare across timepoints. A rate that"
echo "   climbs with timepoint is the signature of that artefact."
echo " * rRNA_frac high in Untreated/Sedimenticola but low in CrudeSed/EnrichCod"
echo "   would confirm that the background arms carry conserved-locus"
echo "   cross-mapping rather than symbiont transcription."
