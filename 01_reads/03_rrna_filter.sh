#!/bin/bash
#SBATCH --job-name=rrna_filter
#SBATCH --array=0-42%12
#SBATCH --cpus-per-task=16
#SBATCH --mem=8G
#SBATCH --time=10:00:00
#SBATCH --output=/lisc/data/scratch/dome/petersen/ferchiou/Codakia_Transcriptomics/analysis/logs/rrna_filter_%A_%a.out
#SBATCH --error=/lisc/data/scratch/dome/petersen/ferchiou/Codakia_Transcriptomics/analysis/logs/rrna_filter_%A_%a.err
#SBATCH --mail-type=END,FAIL
#
# Remove rRNA reads before alignment.
#
# Bowtie2 rather than STAR: the reference is small and bounded (~10 kb), reads
# are short, and rRNA hits are often divergent. STAR's seed-and-extend rejects
# most rRNA alignments as "too short" on a reference this size.
#
# --un-conc-gz keeps pairs where BOTH mates failed to align concordantly to
# rRNA - those are the mRNA candidates. The overall alignment rate in the
# stats log IS your rRNA fraction, which is one of the most diagnostic numbers
# in the whole run (see interpretation notes at the end of this file).
#
#   cd $ROOT && sbatch scripts/03_rrna_filter.sh
set -euo pipefail

PIPELINE_ROOT="${PIPELINE_ROOT:-/lisc/data/scratch/dome/petersen/ferchiou/Codakia_Transcriptomics}"

source "${PIPELINE_ROOT}/scripts/config.sh"

IN=$ANALYSIS/02_fastp
OUT=$ANALYSIS/03_rrna_filtered
mkdir -p "$OUT"
cd "$WORK"

SAMPLE=$(this_sample)
IDX=$REFS/bowtie2_rrna_index/rrna

echo "[$(date +%T)] ${SAMPLE} (task ${SLURM_ARRAY_TASK_ID:-0})"


module purge
module load $MOD_SAMTOOLS
module load $MOD_BOWTIE2

# --- preflight -------------------------------------------------------------
[ -s "${IDX}.1.bt2" ] || [ -s "${IDX}.1.bt2l" ] || {
    echo "ERROR: bowtie2 index missing at ${IDX} - run 03a first." >&2; exit 1; }

R1=$IN/${SAMPLE}_R1.clean.fastq.gz
R2=$IN/${SAMPLE}_R2.clean.fastq.gz
for f in "$R1" "$R2"; do
    [ -s "$f" ] || { echo "ERROR: missing input $f" >&2; exit 1; }
    # a truncated gzip here would silently lose reads
    gzip -t "$f" 2>/dev/null || { echo "ERROR: corrupt gzip: $f" >&2; exit 1; }
done

# --- idempotence: skip if already done -------------------------------------
if [ -s "$OUT/${SAMPLE}_R1.mRNA.fastq.gz" ] && \
   [ -s "$OUT/${SAMPLE}_R2.mRNA.fastq.gz" ] && \
   gzip -t "$OUT/${SAMPLE}_R1.mRNA.fastq.gz" 2>/dev/null; then
    echo "  already complete - skipping (delete outputs to force re-run)"
    exit 0
fi

# --- filter ----------------------------------------------------------------
# --very-sensitive-local : local alignment with relaxed scoring, so divergent
#                          and partial rRNA hits are still caught
# --no-unal / -S /dev/null : we discard the rRNA alignments themselves
bowtie2 \
    -x "$IDX" \
    -1 "$R1" \
    -2 "$R2" \
    --un-conc-gz "$OUT/${SAMPLE}_R%.mRNA.fastq.gz" \
    -S /dev/null \
    --very-sensitive-local \
    --no-unal \
    -p "${SLURM_CPUS_PER_TASK:-16}" \
    2> "$OUT/${SAMPLE}_rrna_stats.log"

# --- verify + report -------------------------------------------------------
for f in "$OUT/${SAMPLE}_R1.mRNA.fastq.gz" "$OUT/${SAMPLE}_R2.mRNA.fastq.gz"; do
    [ -s "$f" ] || { echo "ERROR: bowtie2 produced no $f" >&2; exit 1; }
    gzip -t "$f" || { echo "ERROR: corrupt output $f" >&2; exit 1; }
done

echo "===== ${SAMPLE} ====="
cat "$OUT/${SAMPLE}_rrna_stats.log"

TOTAL=$(grep -oP '^\d+(?= reads; of these)' "$OUT/${SAMPLE}_rrna_stats.log" || echo 0)
RRNA=$(grep -oP '[0-9.]+(?=% overall alignment rate)' "$OUT/${SAMPLE}_rrna_stats.log" || echo NA)
KEPT=$(( $(zcat "$OUT/${SAMPLE}_R1.mRNA.fastq.gz" | wc -l) / 4 ))

printf "%s\t%s\t%s\t%s\n" "$SAMPLE" "$TOTAL" "$RRNA" "$KEPT" \
    > "$OUT/${SAMPLE}.rrna_summary.tsv"

echo
echo "input pairs   : ${TOTAL}"
echo "rRNA fraction : ${RRNA}%"
echo "pairs kept    : ${KEPT}"
echo "[$(date +%T)] done"
