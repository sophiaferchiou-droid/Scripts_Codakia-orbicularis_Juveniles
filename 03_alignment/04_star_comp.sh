#!/bin/bash
#SBATCH --job-name=star_comp
#SBATCH --array=0-42%8
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=08:00:00
#SBATCH --output=/lisc/data/scratch/dome/petersen/ferchiou/Codakia_Transcriptomics/analysis/logs/star_%A_%a.out
#SBATCH --error=/lisc/data/scratch/dome/petersen/ferchiou/Codakia_Transcriptomics/analysis/logs/star_%A_%a.err
#SBATCH --mail-type=BEGIN,END,FAIL
#
# Competitive STAR alignment against the combined reference:
#   HOST_*    genome.fa      1,190 contigs, 1.777 Gb, braker.gtf (18,835 genes)
#   ENDOLUC_* Endolucinida_genomic.fna   55 contigs, 4.55 Mb, PGAP GFF
# Index verified: 1,245 contigs, sjdbOverhang=149, 92,349 splice junctions.
#
# ---------------------------------------------------------------------------
# ON THE FILTER THRESHOLDS  (set via STRICTNESS below)
#
# The Loripes pipeline used 0.30 because its host reference was Lucinella
# divaricata standing in for Loripes orbiculatus - cross-genus divergence.
# That reasoning does NOT apply here; genome.fa is the sampled species.
#
# But a first run at 0.66 (STAR's default) gave, consistently across samples:
#     53.3% uniquely mapped
#     36.4% unmapped "too short"
#      1.4% mismatch rate
# Reads that aligned, aligned cleanly - so this is not species divergence. It
# is the assembly and annotation: 1,190 contigs with only 108 carrying BRAKER
# genes, so many legitimate alignments are partial (reads spanning contig
# breaks, unannotated introns, unannotated UTRs) and get rejected on length.
#
# SET STRICTNESS FROM THE TEST RESULT:
#   strict   0.66 / 0.06  - STAR defaults. Fewer reads, higher confidence.
#   lenient  0.30 / 0.10  - recovers partial alignments. Use if the lenient
#                           test raised unique mapping substantially while
#                           mismatch rate stayed ~1.5%.
#
# CAVEAT for lenient on a COMPETITIVE reference: short partial alignments are
# likelier to be assigned to the wrong organism. A 45 bp fragment of a
# conserved gene can match symbiont as well as host. Host counts absorb this
# (the host is ~390x the symbiont in sequence space); SYMBIONT counts can be
# inflated by host reads bleeding across. If symbiont numbers later look
# implausibly high, this is the first thing to check.
# ---------------------------------------------------------------------------
set -euo pipefail

PIPELINE_ROOT="${PIPELINE_ROOT:-/lisc/data/scratch/dome/petersen/ferchiou/Codakia_Transcriptomics}"

source "${PIPELINE_ROOT}/scripts/config.sh"

# ---- the one knob -------------------------------------------------------
# Override at submission without editing:
#   sbatch --export=ALL,STRICTNESS=strict scripts/rnaseq/04_star_comp.sh
STRICTNESS="${STRICTNESS:-lenient}"

case "${STRICTNESS}" in
    strict)   MATCH_MIN=0.66; SCORE_MIN=0.66; MM_MAX=0.06 ;;
    lenient)  MATCH_MIN=0.30; SCORE_MIN=0.30; MM_MAX=0.10 ;;
    *) echo "ERROR: STRICTNESS must be 'strict' or 'lenient', got '${STRICTNESS}'" >&2; exit 1 ;;
esac

IN=$ANALYSIS/03_rrna_filtered
OUT=$ANALYSIS/04_star_competitive
mkdir -p "$OUT"
cd "$WORK"

SAMPLE=$(this_sample)
echo "[$(date +%T)] ${SAMPLE}  (task ${SLURM_ARRAY_TASK_ID:-0} of ${N_SAMPLES})"
echo "  strictness: ${STRICTNESS}  (MatchNmin/ScoreMin=${MATCH_MIN}, MismatchNoverReadL=${MM_MAX})"

# --- preflight -------------------------------------------------------------
[ -s "$REFS/star_index_combined/SA" ] || {
    echo "ERROR: STAR index missing - run 04a_build_combined_ref.sh." >&2; exit 1; }

R1=$IN/${SAMPLE}_R1.mRNA.fastq.gz
R2=$IN/${SAMPLE}_R2.mRNA.fastq.gz
for f in "$R1" "$R2"; do
    [ -s "$f" ] || { echo "ERROR: missing $f" >&2; exit 1; }
done

# --- idempotence -----------------------------------------------------------
# IMPORTANT: if you change STRICTNESS, delete the old BAMs first. Otherwise
# completed samples are skipped and you end up with a mixed dataset - some
# aligned at 0.66, some at 0.30 - which is worse than either alone.
BAM=$OUT/${SAMPLE}_Aligned.sortedByCoord.out.bam
if [ -s "${BAM}.bai" ]; then
    PREV=$(grep -oP '(?<=outFilterMatchNminOverLread\s{4})[0-9.]+' \
           "$OUT/${SAMPLE}_Log.out" 2>/dev/null | head -1 || echo "?")
    echo "  already aligned (MatchNmin was ${PREV}) - skipping"
    if [ "${PREV}" != "${MATCH_MIN}" ] && [ "${PREV}" != "?" ]; then
        echo "  WARNING: existing BAM used ${PREV}, this run wants ${MATCH_MIN}."
        echo "           Delete analysis/04_star_competitive/* and resubmit."
    fi
    exit 0
fi

module purge
module load $MOD_STAR
module load $MOD_SAMTOOLS

STAR --runThreadN "${SLURM_CPUS_PER_TASK:-16}" \
     --genomeDir "$REFS/star_index_combined" \
     --readFilesIn "$R1" "$R2" \
     --readFilesCommand zcat \
     --outSAMtype BAM SortedByCoordinate \
     --outSAMunmapped Within \
     --outSAMattributes NH HI AS nM NM MD XS \
     --outFileNamePrefix "$OUT/${SAMPLE}_" \
     --alignIntronMin 20 \
     --alignIntronMax 1000000 \
     --alignMatesGapMax 1000000 \
     --outFilterMultimapNmax 20 \
     --outFilterMismatchNmax 999 \
     --outFilterMismatchNoverReadLmax "${MM_MAX}" \
     --outFilterMatchNminOverLread "${MATCH_MIN}" \
     --outFilterScoreMinOverLread "${SCORE_MIN}" \
     --outSAMmultNmax 1 \
     --limitBAMsortRAM 60000000000 \
     --runRNGseed 42

samtools index "$BAM"

# --- report ----------------------------------------------------------------
LOG=$OUT/${SAMPLE}_Log.final.out
echo
echo "===== ${SAMPLE} ====="
grep -E "Number of input reads|Uniquely mapped reads %|Mismatch rate per base|% of reads mapped to multiple loci|% of reads unmapped: too short|% of reads unmapped: other" "$LOG"

# one-line summary for later collation
UNIQ=$(grep -oP '(?<=Uniquely mapped reads % \|\t)[0-9.]+' "$LOG")
SHORT=$(grep -oP '(?<=% of reads unmapped: too short \|\t)[0-9.]+' "$LOG")
MM=$(grep -oP '(?<=Mismatch rate per base, % \|\t)[0-9.]+' "$LOG")
printf "%s\t%s\t%s\t%s\t%s\n" "$SAMPLE" "$STRICTNESS" "$UNIQ" "$SHORT" "$MM" \
    > "$OUT/${SAMPLE}.star_summary.tsv"

echo "[$(date +%T)] done ${SAMPLE}"
