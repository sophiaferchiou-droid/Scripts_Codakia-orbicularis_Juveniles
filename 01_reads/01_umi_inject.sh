#!/bin/bash
#SBATCH --job-name=umi_inject
#SBATCH --array=0-42
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=20:00:00
#SBATCH --output=analysis/logs/umi_%A_%a.out
#SBATCH --mail-type=BEGIN,END,FAIL
#
# CHANGED FROM LORIPES: array 0-22 -> 0-45, and the UMI now comes from its own
# FASTQ rather than being inline, so inject_umi.py reads three files in
# lockstep and aborts if they desynchronise.
set -euo pipefail

PIPELINE_ROOT="${PIPELINE_ROOT:-/lisc/data/scratch/dome/petersen/ferchiou/Codakia_Transcriptomics}"

source "${PIPELINE_ROOT}/scripts/config.sh"

IN=$ANALYSIS/00_fastq
OUT=$ANALYSIS/01_umi_injected
mkdir -p "$OUT"
cd "$WORK"

SAMPLE=$(this_sample)
echo "[$(date +%T)] $SAMPLE"

module purge
module load Python/3.13.5-GCCcore-14.3.0

python $WORK/scripts/inject_umi.py \
    --r1  $IN/${SAMPLE}_R1.fastq.gz \
    --r2  $IN/${SAMPLE}_R2.fastq.gz \
    --umi $IN/${SAMPLE}_UMI.fastq.gz \
    --out $OUT \
    --sample $SAMPLE \
    --expect-len $UMI_LEN

echo "[$(date +%T)] done"
