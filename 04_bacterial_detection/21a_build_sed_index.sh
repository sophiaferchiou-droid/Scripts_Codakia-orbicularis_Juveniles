#!/bin/bash
#SBATCH --job-name=sed_idx
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=1:00:00
#SBATCH --output=/lisc/data/scratch/dome/petersen/ferchiou/Codakia_Transcriptomics/analysis/logs/sed_idx_%j.out
#
# bowtie2 index for the Sedimenticola genome. Run once, takes ~1 min.
#   cd $ROOT && sbatch scripts/21a_build_sed_index.sh
set -euo pipefail
PIPELINE_ROOT="${PIPELINE_ROOT:-/lisc/data/scratch/dome/petersen/ferchiou/Codakia_Transcriptomics}"

source "${PIPELINE_ROOT}/scripts/config.sh"

FA=$REFS/Sedimenticola/Sedimenticola_Genome.fasta
IDX=$REFS/Sedimenticola/bt2/sed
mkdir -p "$(dirname "$IDX")"

module purge
module load $MOD_BOWTIE2
module load $MOD_SAMTOOLS

[ -s "$FA" ] || { echo "ERROR: $FA missing" >&2; exit 1; }
echo "contigs: $(grep -c '^>' "$FA")"
grep '^>' "$FA"
samtools faidx "$FA"
awk '{s+=$2} END{print "genome size:", s, "bp"}' "${FA}.fai"

bowtie2-build --threads 8 "$FA" "$IDX" > "$REFS/Sedimenticola/bt2_build.log" 2>&1
ls -lh "$(dirname "$IDX")"
echo "done"
