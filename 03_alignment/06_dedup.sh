#!/bin/bash
#SBATCH --job-name=dedup
#SBATCH --array=0-42
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=12:00:00
#SBATCH --output=/lisc/data/scratch/dome/petersen/ferchiou/Codakia_Transcriptomics/analysis/logs/dedup_%A_%a.out
#SBATCH --error=/lisc/data/scratch/dome/petersen/ferchiou/Codakia_Transcriptomics/analysis/logs/dedup_%A_%a.err
#SBATCH --mail-type=END,FAIL
#
# UMI-aware deduplication per organism, on the 12-nt UMI injected into read
# names at step 1. Memory raised from the Loripes 32G because the host BAM is
# far larger with a 1.73 Gb genome (umi_tools buffers positions per contig).
#
# ARRAY RANGE: 0-42 = 43 samples. Prefer `bash scripts/submit.sh 06_dedup.sh`.
set -euo pipefail
PIPELINE_ROOT="${PIPELINE_ROOT:-/lisc/data/scratch/dome/petersen/ferchiou/Codakia_Transcriptomics}"

source "${PIPELINE_ROOT}/scripts/config.sh"

IN=$ANALYSIS/05_bam_split
OUT=$ANALYSIS/06_dedup
STATS=$ANALYSIS/06_dedup_stats
for org in "${ORGANISMS[@]}"; do mkdir -p "$OUT/$org"; done
mkdir -p "$STATS"
cd "$WORK"

SAMPLE=$(this_sample)

module purge
module load $MOD_UMITOOLS
module load $MOD_SAMTOOLS_OLD

for org in "${ORGANISMS[@]}"; do
    IN_BAM=$IN/$org/${SAMPLE}.${org}.bam
    OUT_BAM=$OUT/$org/${SAMPLE}.${org}.dedup.bam
    [ -s "$IN_BAM" ] || { echo "ERROR: missing $IN_BAM" >&2; exit 1; }
    [ -s "${OUT_BAM}.bai" ] && { echo "  $org already done"; continue; }

    umi_tools dedup --paired \
        --stdin=$IN_BAM \
        --stdout=$OUT_BAM \
        --output-stats=$STATS/${SAMPLE}_${org} \
        --log=$STATS/${SAMPLE}_${org}.log

    samtools index $OUT_BAM
    samtools flagstat $OUT_BAM > $OUT/$org/${SAMPLE}.${org}.dedup.flagstat
done

echo "===== ${SAMPLE} dedup ====="
for org in "${ORGANISMS[@]}"; do
    b=$(grep "primary mapped" $IN/$org/${SAMPLE}.${org}.flagstat | head -1 | awk '{print $1}')
    a=$(grep "primary mapped" $OUT/$org/${SAMPLE}.${org}.dedup.flagstat | head -1 | awk '{print $1}')
    if [ -n "$b" ] && [ "$b" -gt 0 ]; then
        echo "  $org: $b -> $a (dup rate $(echo "scale=1; 100 - $a*100/$b" | bc)%)"
    fi
done
