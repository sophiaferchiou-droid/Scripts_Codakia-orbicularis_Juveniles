#!/bin/bash
#SBATCH --job-name=fc_merged
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --time=6:00:00
#SBATCH --output=/lisc/data/scratch/dome/petersen/ferchiou/Codakia_Transcriptomics/analysis/logs/fc_merged_%j.out
#SBATCH --error=/lisc/data/scratch/dome/petersen/ferchiou/Codakia_Transcriptomics/analysis/logs/fc_merged_%j.err
#SBATCH --mail-type=END,FAIL
#
# Re-count the host against the StringTie-merged annotation, and report the
# improvement over BRAKER side by side.
#
# Counting is at gene level (-g gene_id) so novel MSTRG loci and extended UTRs
# are folded into the gene they belong to.
#
#   cd $ROOT && sbatch scripts/10c_featurecounts_merged.sh
set -euo pipefail

PIPELINE_ROOT="${PIPELINE_ROOT:-/lisc/data/scratch/dome/petersen/ferchiou/Codakia_Transcriptomics}"

source "${PIPELINE_ROOT}/scripts/config.sh"

IN=$ANALYSIS/06_dedup/host
OUT=$ANALYSIS/11_counts_merged
MERGED=$ANALYSIS/10_stringtie_strict/merged.filtered.gtf
BRAKER=$COMB/host.HOSTpref.gtf
mkdir -p "$OUT"
cd "$WORK"

[ -s "$MERGED" ] || { echo "ERROR: $MERGED missing - run 10b first." >&2; exit 1; }

module purge
module load $MOD_SUBREAD
NCPU="${SLURM_CPUS_PER_TASK:-16}"

shopt -s nullglob
BAMS=( "$IN"/*.host.dedup.bam )
shopt -u nullglob
echo "BAMs: ${#BAMS[@]}"

# --- head-to-head on one sample -------------------------------------------
echo
echo "===== BRAKER vs merged, one sample ====="
TEST=${BAMS[0]}
echo "  $(basename "$TEST")"
for tag in braker merged; do
    ann=$BRAKER; [ "$tag" = merged ] && ann=$MERGED
    featureCounts -a "$ann" -F GTF -t exon -g gene_id \
        -p --countReadPairs -s "$STRANDEDNESS" -T "$NCPU" --primary -M \
        -o "$OUT/.cmp_${tag}.txt" "$TEST" &> /dev/null
    a=$(awk '$1=="Assigned"{print $2}' "$OUT/.cmp_${tag}.txt.summary")
    t=$(awk 'NR>1{s+=$2} END{print s}' "$OUT/.cmp_${tag}.txt.summary")
    printf "  %-8s %10d assigned  (%.1f%%)\n" "$tag" "$a" \
        "$(awk -v a=$a -v t=$t 'BEGIN{print 100*a/t}')"
done
rm -f "$OUT"/.cmp_*.txt*

# --- strandedness, re-checked on the new annotation ------------------------
echo
echo "===== strandedness on merged annotation ====="
for s in 0 1 2; do
    featureCounts -a "$MERGED" -F GTF -t exon -g gene_id \
        -p --countReadPairs -s $s -T "$NCPU" --primary -M \
        -o "$OUT/.s${s}.txt" "$TEST" &> /dev/null
    a=$(awk '$1=="Assigned"{print $2}' "$OUT/.s${s}.txt.summary")
    t=$(awk 'NR>1{s2+=$2} END{print s2}' "$OUT/.s${s}.txt.summary")
    printf "  -s %d : %10d  (%.1f%%)\n" "$s" "$a" "$(awk -v a=$a -v t=$t 'BEGIN{print 100*a/t}')"
done
rm -f "$OUT"/.s*.txt*

# --- full count ------------------------------------------------------------
echo
echo "===== counting all samples ====="
featureCounts -a "$MERGED" -F GTF -t exon -g gene_id \
    -p --countReadPairs -s "$STRANDEDNESS" -T "$NCPU" --primary -M \
    -o "$OUT/host.merged.counts.txt" \
    "${BAMS[@]}" 2> "$OUT/host.merged.featureCounts.log"

awk 'BEGIN{FS=OFS="\t"}
     NR==2{for(i=7;i<=NF;i++){n=split($i,a,"/"); sub(/\..*$/,"",a[n]); $i=a[n]}}
     {print}' "$OUT/host.merged.counts.txt" > "$OUT/host.merged.counts.clean.txt"

echo
echo "===== assignment summary ====="
awk 'NR==1{next} $2>0{t+=$2; r[$1]=$2} END{
    for(k in r) printf "  %-28s %12d  (%5.1f%%)\n", k, r[k], 100*r[k]/t}' \
    "$OUT/host.merged.counts.txt.summary" | sort -k2 -rn

echo
echo "===== per-sample depth ====="
awk 'BEGIN{FS="\t"}
     NR==2{for(i=7;i<=NF;i++) nm[i]=$i; next}
     NR>2{for(i=7;i<=NF;i++){tot[i]+=$i; if($i>0) det[i]++}}
     END{printf "  %-12s %12s %10s\n","sample","assigned","genes>0"
         for(i=7;i<=NF;i++) printf "  %-12s %12d %10d\n", nm[i], tot[i], det[i]}' \
    "$OUT/host.merged.counts.clean.txt"

echo
echo "done. To run DESeq2 on these counts, point COUNTS at:"
echo "  $OUT/host.merged.counts.txt"
