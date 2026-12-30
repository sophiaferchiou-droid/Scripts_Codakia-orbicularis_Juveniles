# ===========================================================================
# GO enrichment by hypergeometric test, with no external packages.
#
# WHY NOT topGO: not installed, and installing Bioconductor packages on a
# cluster R module is often blocked. A plain hypergeometric test over the
# gene-to-GO mapping is transparent and adequate here. It is less refined
# than topGO's graph-aware "elim"/"weight" algorithms, which down-weight a
# parent term when a child already explains the signal - so expect some
# redundancy between related terms in the output. Judge terms by the GENES
# behind them, not by rank alone.
#
# BACKGROUND UNIVERSE: the genes that survived DESeq2 prefiltering, NOT all
# 18,835. A gene that was never expressed cannot be differentially expressed;
# including it inflates significance for every term.
#
# NO GO HIERARCHY PROPAGATION: gene2go.tsv maps each gene only to the GO
# terms directly attached to its InterPro entries. Ancestor terms are not
# added, so broad categories are under-counted. This makes the test
# conservative for general terms and fine for specific ones.
#
# Usage:
#   Rscript scripts/go_enrichment.R <de_table.csv> [output_prefix]
#   Rscript scripts/go_enrichment.R analysis/09_deseq2_main/Sedimenticola_vs_Untreated_T1.csv
# ===========================================================================

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) stop("usage: go_enrichment.R <de_table.csv> [out_prefix]")

W       <- "/lisc/data/scratch/dome/petersen/ferchiou/Codakia_Transcriptomics"
DE      <- args[1]
PREFIX  <- if (length(args) >= 2) args[2] else sub("\\.csv$", "", basename(DE))
OUTDIR  <- file.path(W, "analysis/12_go")
G2GO    <- file.path(W, "metadata/gene2go.tsv")
ANN     <- file.path(W, "metadata/gene_best_annotation.tsv")
dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)

ALPHA <- 0.05
LFC   <- 1

# --- DE table --------------------------------------------------------------
d <- read.csv(DE, stringsAsFactors = FALSE)
if (!"gene_id" %in% names(d)) d$gene_id <- read.csv(DE, row.names = 1) |> rownames()
d <- d[!is.na(d$padj), ]

universe <- unique(d$gene_id)                       # tested genes = background
sig_all  <- d$gene_id[d$padj < ALPHA & abs(d$log2FoldChange) > LFC]
sig_up   <- d$gene_id[d$padj < ALPHA & d$log2FoldChange >  LFC]
sig_down <- d$gene_id[d$padj < ALPHA & d$log2FoldChange < -LFC]

cat("== ", PREFIX, " ==\n", sep = "")
cat("  background (tested): ", length(universe), "\n", sep = "")
cat("  significant: ", length(sig_all),
    "  (up ", length(sig_up), ", down ", length(sig_down), ")\n\n", sep = "")

if (length(sig_all) < 5) {
  cat("  fewer than 5 significant genes - enrichment not meaningful, stopping.\n")
  quit(save = "no")
}

# --- gene -> GO ------------------------------------------------------------
g2go <- read.delim(G2GO, header = FALSE, col.names = c("gene_id", "go"),
                   stringsAsFactors = FALSE)
g2go <- g2go[g2go$gene_id %in% universe, ]
cat("  genes in background with >=1 GO term: ",
    length(unique(g2go$gene_id)), "\n", sep = "")

ann <- if (file.exists(ANN)) read.delim(ANN, stringsAsFactors = FALSE) else NULL

# --- hypergeometric test ---------------------------------------------------
# For each GO term:
#   N = background genes with any GO annotation
#   K = background genes carrying this term
#   n = significant genes with any GO annotation
#   k = significant genes carrying this term
# p = P(X >= k) under the hypergeometric null.
enrich <- function(genes, label) {
  ann_bg  <- unique(g2go$gene_id)
  N <- length(ann_bg)
  hits <- intersect(genes, ann_bg)
  n <- length(hits)
  if (n < 3) {
    cat("\n-- ", label, ": only ", n, " annotated genes, skipped\n", sep = "")
    return(NULL)
  }
  bg_counts  <- table(g2go$go)
  sig_counts <- table(g2go$go[g2go$gene_id %in% hits])

  terms <- names(sig_counts)
  res <- data.frame(
    go        = terms,
    n_sig     = as.integer(sig_counts[terms]),
    n_bg      = as.integer(bg_counts[terms]),
    n_sig_tot = n,
    n_bg_tot  = N,
    stringsAsFactors = FALSE
  )
  res$expected <- res$n_bg * n / N
  res$fold     <- res$n_sig / res$expected
  res$pvalue   <- phyper(res$n_sig - 1, res$n_bg, N - res$n_bg, n, lower.tail = FALSE)
  res$padj     <- p.adjust(res$pvalue, method = "BH")

  # which genes drive each term - the column you actually read
  gl <- tapply(g2go$gene_id[g2go$gene_id %in% hits],
               g2go$go[g2go$gene_id %in% hits],
               function(x) paste(sort(unique(x)), collapse = ";"))
  res$genes <- gl[res$go]

  # a readable label per term from the InterPro descriptions of its genes
  if (!is.null(ann)) {
    desc <- sapply(res$go, function(g) {
      gs <- unlist(strsplit(res$genes[res$go == g], ";"))
      dd <- ann$interpro_desc[match(gs, ann$gene_id)]
      dd <- dd[!is.na(dd)]
      if (!length(dd)) return("")
      paste(head(names(sort(table(dd), decreasing = TRUE)), 2), collapse = " | ")
    })
    res$example_domains <- desc
  }

  res <- res[order(res$pvalue), ]
  f <- file.path(OUTDIR, paste0(PREFIX, "_", label, "_GO.csv"))
  write.csv(res, f, row.names = FALSE)

  cat("\n-- ", label, " (", n, " annotated of ", length(genes), ") --\n", sep = "")
  top <- head(res[res$n_sig >= 2, ], 12)
  if (nrow(top)) {
    for (i in seq_len(nrow(top))) {
      cat(sprintf("  %-12s %2d/%-4d  fold %5.1f  p %8.2e  padj %8.2e  %s\n",
                  top$go[i], top$n_sig[i], top$n_bg[i], top$fold[i],
                  top$pvalue[i], top$padj[i], substr(top$example_domains[i], 1, 46)))
    }
  } else cat("  nothing with >=2 genes\n")
  cat("  -> ", f, "\n", sep = "")
  invisible(res)
}

enrich(sig_all,  "all")
enrich(sig_up,   "up")
enrich(sig_down, "down")

cat("\nNOTE: GO ids are not expanded to ancestors, so broad terms are\n")
cat("under-counted and specific terms are the informative ones. Read the\n")
cat("'genes' column before trusting any term.\n")
