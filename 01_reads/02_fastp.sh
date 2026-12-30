#!/bin/bash
#SBATCH --job-name=fastp
#SBATCH --array=0-42
#SBATCH --cpus-per-task=8
#SBATCH --mem=8G
#SBATCH --time=10:00:00
#SBATCH --output=/lisc/data/scratch/dome/petersen/ferchiou/Codakia_Transcriptomics/analysis/logs/fastp_%A_%a.out
#SBATCH --error=/lisc/data/scratch/dome/petersen/ferchiou/Codakia_Transcriptomics/analysis/logs/fastp_%A_%a.err
#SBATCH --mail-type=END,FAIL
#
# ARRAY RANGE: 0-42 = 43 samples (RRT2.1, RRT2.2, RRT3.1 dropped - failed
# libraries with 147/115/2125 read pairs). Prefer `bash scripts/submit.sh
# 02_fastp.sh`, which derives the range from the sample sheet so this number
# can never drift out of date again.
set -euo pipefail
PIPELINE_ROOT="${PIPELINE_ROOT:-/lisc/data/scratch/dome/petersen/ferchiou/Codakia_Transcriptomics}"

source "${PIPELINE_ROOT}/scripts/config.sh"

IN=$ANALYSIS/01_umi_injected
OUT=$ANALYSIS/02_fastp
mkdir -p "$OUT"
cd "$WORK"

SAMPLE=$(this_sample)
echo "[$(date +%T)] ${SAMPLE} (task ${SLURM_ARRAY_TASK_ID:-0} of ${N_SAMPLES})"

R1=$IN/${SAMPLE}_R1.umi.fastq.gz
R2=$IN/${SAMPLE}_R2.umi.fastq.gz
for f in "$R1" "$R2"; do
    [ -s "$f" ] || { echo "ERROR: missing $f" >&2; exit 1; }
done

if [ -s "$OUT/${SAMPLE}_R1.clean.fastq.gz" ] && \
   gzip -t "$OUT/${SAMPLE}_R1.clean.fastq.gz" 2>/dev/null; then
    echo "  already complete - skipping"; exit 0
fi

module purge
module load $MOD_FASTP

fastp \
    -i "$R1" -I "$R2" \
    -o $OUT/${SAMPLE}_R1.clean.fastq.gz -O $OUT/${SAMPLE}_R2.clean.fastq.gz \
    --detect_adapter_for_pe \
    --trim_poly_g \
    --qualified_quality_phred 20 \
    --length_required 36 \
    --json $OUT/${SAMPLE}.fastp.json --html $OUT/${SAMPLE}.fastp.html \
    --thread ${SLURM_CPUS_PER_TASK:-8}

for f in $OUT/${SAMPLE}_R1.clean.fastq.gz $OUT/${SAMPLE}_R2.clean.fastq.gz; do
    gzip -t "$f" || { echo "ERROR: corrupt output $f" >&2; exit 1; }
done
echo "[$(date +%T)] done"
