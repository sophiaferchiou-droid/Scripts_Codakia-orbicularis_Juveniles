#!/usr/bin/env bash
# Add best-hit annotation to the DE tables already produced by
# deseq2_main_arms.R.   bash scripts/annotate_de.sh
set -euo pipefail
ROOT="${ROOT:-/lisc/data/scratch/dome/petersen/ferchiou/Codakia_Transcriptomics}"

IN=$ROOT/analysis/09_deseq2_main
ANN=$ROOT/metadata/gene_best_annotation.tsv
OUT=$IN/annotated
mkdir -p "$OUT"

[ -s "$ANN" ] || { echo "ERROR: $ANN missing" >&2; exit 1; }

for f in "$IN"/*_vs_*.csv; do
    b=$(basename "$f" .csv)
    Rscript -e "
      r <- read.csv('$f', row.names=1)
      r\$gene_id <- rownames(r)
      a <- read.delim('$ANN', stringsAsFactors=FALSE)
      m <- merge(r, a, by='gene_id', all.x=TRUE)
      m <- m[order(m\$padj), ]
      write.csv(m, '$OUT/${b}.annotated.csv', row.names=FALSE)
      sig <- subset(m, !is.na(padj) & padj < 0.05 & abs(log2FoldChange) > 1)
      cat(sprintf('%-40s %4d significant, %4d annotated\n', '$b', nrow(sig), sum(!is.na(sig\$interpro))))
    "
done
echo
echo "annotated tables -> $OUT"
