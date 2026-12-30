#!/bin/bash
#SBATCH --job-name=deseq2
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=4:00:00
#SBATCH --output=/lisc/data/scratch/dome/petersen/ferchiou/Codakia_Transcriptomics/analysis/logs/deseq2_%j.out
#SBATCH --error=/lisc/data/scratch/dome/petersen/ferchiou/Codakia_Transcriptomics/analysis/logs/deseq2_%j.err
#SBATCH --mail-type=BEGIN,END,FAIL
#
#   cd $ROOT && sbatch scripts/09_deseq2.sh
set -euo pipefail

PIPELINE_ROOT="${PIPELINE_ROOT:-/lisc/data/scratch/dome/petersen/ferchiou/Codakia_Transcriptomics}"

source "${PIPELINE_ROOT}/scripts/config.sh"
cd "$WORK"

module purge
module load $MOD_R

# ashr is used for lfcShrink; check it is installed before the long run
Rscript -e 'for (p in c("DESeq2","ggplot2","pheatmap","ashr")) {
  if (!requireNamespace(p, quietly=TRUE)) {
    cat("MISSING R PACKAGE:", p, "\n")
    cat("  install with: Rscript -e \x27install.packages(\"", p, "\")\x27\n", sep="")
    quit(status=1)
  }
}; cat("R packages OK\n")'

Rscript "${PIPELINE_ROOT}/scripts/deseq2_analysis.R" 2>&1 \
    | tee "$LOGS/deseq2_console.log"
