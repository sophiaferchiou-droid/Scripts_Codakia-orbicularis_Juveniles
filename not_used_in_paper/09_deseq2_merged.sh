#!/bin/bash
#SBATCH --job-name=deseq_main
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=4:00:00
#SBATCH --output=/lisc/data/scratch/dome/petersen/ferchiou/Codakia_Transcriptomics/analysis/logs/deseq2_main_%j.out
#SBATCH --error=/lisc/data/scratch/dome/petersen/ferchiou/Codakia_Transcriptomics/analysis/logs/deseq2_main_%j.err
#SBATCH --mail-type=BEGIN,END,FAIL
#
# DESeq2 on the four main arms only (35 samples).
#   cd $ROOT && sbatch scripts/09_deseq2_main.sh
set -euo pipefail
PIPELINE_ROOT="${PIPELINE_ROOT:-/lisc/data/scratch/dome/petersen/ferchiou/Codakia_Transcriptomics}"

source "${PIPELINE_ROOT}/scripts/config.sh"
cd "$WORK"

module purge
module load $MOD_R

Rscript -e 'for (p in c("DESeq2","ggplot2","pheatmap")) if (!requireNamespace(p, quietly=TRUE)) { cat("MISSING:",p,"\n"); quit(status=1) }; cat("R packages OK\n")'

Rscript "${PIPELINE_ROOT}/scripts/deseq2_main_merged.R" 2>&1 \
    | tee "$LOGS/deseq2_merged_console.log"
