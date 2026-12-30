#!/bin/bash
#SBATCH --job-name=fc
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --time=8:00:00
#SBATCH --output=/lisc/data/scratch/dome/petersen/ferchiou/Codakia_Transcriptomics/analysis/logs/fc_%j.out
#SBATCH --error=/lisc/data/scratch/dome/petersen/ferchiou/Codakia_Transcriptomics/analysis/logs/fc_%j.err
#SBATCH --mail-type=BEGIN,END,FAIL
#
# featureCounts per organism, on umi_tools-deduplicated BAMs.
#
# Settings carried over from the Loripes pipeline:
#   -p --countReadPairs   count fragments, not reads
#   --primary             one alignment per read
#   -M                    count multimapper primaries; STAR already reduced
#                         each read to its best locus via --outSAMmultNmax 1
#   no -Q filter          STAR gives multimappers MAPQ<=3, so -Q 10 would drop
#                         exactly what -M is meant to keep
#
# Per-organism annotation, feature type and attribute come from config.sh:
#   host     GTF / exon / gene_id      (BRAKER, 18,835 genes)
#   endoluc  GFF / CDS  / locus_tag    (PGAP, 4,135 CDS)
#
# NOTE ON -M FOR THE SYMBIONT: with endolucinida at ~0.25% of the reference
# and only tens to hundreds of reads per sample in the treated arms, a handful
# of cross-mapped host fragments can dominate its counts. The symbiont matrix
# here is an ABUNDANCE readout, not an expression matrix - see the depth
# warning printed at the end.
#
#   cd $ROOT && sbatch scripts/07_featurecounts.sh
set -euo pipefail

PIPELINE_ROOT="${PIPELINE_ROOT:-/lisc/data/scratch/dome/petersen/ferchiou/Codakia_Transcriptomics}"

source "${PIPELINE_ROOT}/scripts/config.sh"

IN=$ANALYSIS/06_dedup
OUT=$ANALYSIS/07_counts
mkdir -p "$OUT"
cd "$WORK"

module purge
module load $MOD_SUBREAD

NCPU="${SLURM_CPUS_PER_TASK:-16}"

echo "=========================================================="
echo " featureCounts   $(date)"
echo " organisms: ${ORGANISMS[*]}"
echo "=========================================================="

# --- preflight -------------------------------------------------------------
for org in "${ORGANISMS[@]}"; do
    ann="${ORG_ANNOT[$org]}"
    [ -s "$ann" ] || { echo "ERROR: annotation missing for ${org}: $ann" >&2; exit 1; }
    shopt -s nullglob
    bams=( "$IN/$org"/*.${org}.dedup.bam )
    shopt -u nullglob
    [ ${#bams[@]} -gt 0 ] || { echo "ERROR: no dedup BAMs for ${org} in $IN/$org" >&2; exit 1; }
    printf "  %-9s %3d BAMs   %s\n" "$org" "${#bams[@]}" "$(basename "$ann")"
done

# ---------------------------------------------------------------------------
# STRANDEDNESS CHECK
# The Loripes libraries were dUTP (-s 2). If this kit differs, -s 2 silently
# discards most reads and you get a mysteriously empty matrix. Counting one
# host sample all three ways costs a minute; the correct setting wins by a
# wide margin.
# ---------------------------------------------------------------------------
echo
echo "===== strandedness check (host, one sample) ====="
CHECK_BAM=$(ls "$IN/host"/*.host.dedup.bam | head -1)
echo "  sample: $(basename "$CHECK_BAM")"
BEST_S=""; BEST_N=0
for s in 0 1 2; do
    featureCounts -a "${ORG_ANNOT[host]}" -F "${ORG_ANNOT_FMT[host]}" \
        -t "${ORG_FEATURE[host]}" -g "${ORG_ATTR[host]}" \
        -p --countReadPairs -s $s -T "$NCPU" --primary -M \
        -o "$OUT/.strandcheck_s${s}.txt" "$CHECK_BAM" &> /dev/null
    a=$(awk '$1=="Assigned"{print $2}' "$OUT/.strandcheck_s${s}.txt.summary")
    t=$(awk 'NR>1{s+=$2} END{print s}' "$OUT/.strandcheck_s${s}.txt.summary")
    printf "  -s %d : %12d assigned  (%.1f%% of %d)\n" "$s" "$a" "$(awk -v a="$a" -v t="$t" 'BEGIN{print 100*a/t}')" "$t"
    if [ "$a" -gt "$BEST_N" ]; then BEST_N=$a; BEST_S=$s; fi
done
rm -f "$OUT"/.strandcheck_s*.txt*
echo "  best: -s ${BEST_S}     config.sh has STRANDEDNESS=${STRANDEDNESS}"
if [ "$BEST_S" != "$STRANDEDNESS" ]; then
    echo
    echo "  *** MISMATCH: the data prefer -s ${BEST_S}, config says ${STRANDEDNESS}."
    echo "  *** Counting proceeds with ${STRANDEDNESS}. If that is wrong, fix"
    echo "  *** STRANDEDNESS in config.sh and re-run - do NOT use these counts."
fi

# ---------------------------------------------------------------------------
# COUNTING
# ---------------------------------------------------------------------------
for org in "${ORGANISMS[@]}"; do
    echo
    echo "===== ${org} ====="
    ann="${ORG_ANNOT[$org]}"
    shopt -s nullglob
    bams=( "$IN/$org"/*.${org}.dedup.bam )
    shopt -u nullglob

    featureCounts \
        -a "$ann" -F "${ORG_ANNOT_FMT[$org]}" \
        -t "${ORG_FEATURE[$org]}" -g "${ORG_ATTR[$org]}" \
        -p --countReadPairs -s "$STRANDEDNESS" -T "$NCPU" --primary -M \
        -o "$OUT/${org}.counts.txt" \
        "${bams[@]}" 2> "$OUT/${org}.featureCounts.log"

    tail -12 "$OUT/${org}.featureCounts.log"

    # tidy the header: full BAM paths -> sample ids, so the matrix is usable
    # directly in R without string surgery
    awk 'BEGIN{FS=OFS="\t"}
         NR==2{for(i=7;i<=NF;i++){n=split($i,a,"/"); sub(/\..*$/,"",a[n]); $i=a[n]}}
         {print}' "$OUT/${org}.counts.txt" > "$OUT/${org}.counts.clean.txt"

    echo "  -> ${org}.counts.txt  (+ .clean.txt with sample-id headers)"
done

# ---------------------------------------------------------------------------
# SUMMARY
# ---------------------------------------------------------------------------
echo
echo "=========================================================="
echo " assignment summary"
echo "=========================================================="
for org in "${ORGANISMS[@]}"; do
    f="$OUT/${org}.counts.txt.summary"
    [ -s "$f" ] || continue
    echo
    echo "--- ${org} ---"
    awk 'NR==1{next} $2>0 {t+=$2; r[$1]=$2} END{
        for(k in r) printf "  %-28s %12d  (%5.1f%%)\n", k, r[k], 100*r[k]/t
    }' "$f" | sort -k2 -rn
done

echo
echo "=========================================================="
echo " per-sample depth"
echo "=========================================================="
for org in "${ORGANISMS[@]}"; do
    f="$OUT/${org}.counts.clean.txt"
    [ -s "$f" ] || continue
    echo
    echo "--- ${org} ---"
    awk 'BEGIN{FS="\t"}
         NR==2{for(i=7;i<=NF;i++) name[i]=$i; next}
         NR>2{for(i=7;i<=NF;i++){tot[i]+=$i; if($i>0) det[i]++}}
         END{
           printf "  %-12s %12s %10s\n","sample","assigned","genes>0"
           for(i=7;i<=NF;i++) printf "  %-12s %12d %10d\n", name[i], tot[i], det[i]
         }' "$f"
done

echo
cat <<'NOTES'
==========================================================
 reading these numbers
==========================================================
 HOST: expect several million assigned fragments per sample and 10,000-15,000
 genes with non-zero counts. "Unassigned_NoFeatures" of 20-40% is normal for
 a BRAKER annotation covering only 108 of 1,190 contigs - intergenic and
 unannotated transcription has nowhere to go.

 ENDOLUC: expect tens to a few hundred assigned fragments in the treated
 arms, near zero in Untreated, and large numbers only in PLR/PRR and the
 Infection samples. This matrix is an ABUNDANCE readout - with <1 fragment
 per gene it does NOT support differential expression, and DESeq2 on it would
 produce dispersion estimates from noise. Use it for colonisation dynamics
 (endolucinida rising T1->T3 in CrudeSed against a stable Untreated floor),
 not for gene-level tests.
NOTES
echo
echo "done $(date)"
echo "Next: sbatch scripts/09_deseq2.sh"
