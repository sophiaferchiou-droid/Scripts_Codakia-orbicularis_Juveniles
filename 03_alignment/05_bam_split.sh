#!/bin/bash
#SBATCH --job-name=bamsplit
#SBATCH --array=0-42
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=3:00:00
#SBATCH --output=/lisc/data/scratch/dome/petersen/ferchiou/Codakia_Transcriptomics/analysis/logs/bamsplit_%A_%a.out
#SBATCH --error=/lisc/data/scratch/dome/petersen/ferchiou/Codakia_Transcriptomics/analysis/logs/bamsplit_%A_%a.err
#SBATCH --mail-type=END,FAIL
#
# Split the competitive BAM by organism. The organism list comes from
# ORGANISMS in config.sh rather than being hard-coded ("host luna lotti" in
# the Loripes version), so adding a symbiont after the screen needs no edit.
#
# ARRAY RANGE: 0-42 = 43 samples. Prefer `bash scripts/submit.sh 05_bam_split.sh`.
set -euo pipefail
PIPELINE_ROOT="${PIPELINE_ROOT:-/lisc/data/scratch/dome/petersen/ferchiou/Codakia_Transcriptomics}"

source "${PIPELINE_ROOT}/scripts/config.sh"

IN=$ANALYSIS/04_star_competitive
OUT=$ANALYSIS/05_bam_split
for org in "${ORGANISMS[@]}"; do mkdir -p "$OUT/$org"; done
cd "$WORK"

SAMPLE=$(this_sample)
BAM=$IN/${SAMPLE}_Aligned.sortedByCoord.out.bam
[ -s "$BAM" ] || { echo "ERROR: missing $BAM" >&2; exit 1; }

module purge
module load $MOD_SAMTOOLS

for org in "${ORGANISMS[@]}"; do
    BED="$COMB/${org}_contigs.bed"
    [ -s "$BED" ] || { echo "ERROR: missing $BED (run 04a)" >&2; exit 1; }
    samtools view -b -@ ${SLURM_CPUS_PER_TASK:-4} -L "$BED" "$BAM" \
        > "$OUT/$org/${SAMPLE}.${org}.bam"
    samtools index "$OUT/$org/${SAMPLE}.${org}.bam"
    samtools flagstat "$OUT/$org/${SAMPLE}.${org}.bam" \
        > "$OUT/$org/${SAMPLE}.${org}.flagstat"
done

echo "===== ${SAMPLE} split ====="
for org in "${ORGANISMS[@]}"; do
    m=$(grep "primary mapped" "$OUT/$org/${SAMPLE}.${org}.flagstat" | head -1 | awk '{print $1}')
    echo "  $org: $m primary mapped"
done
