# ============================================================================
# geneset_tests.R  —  Codakia host
#
# Tests the domain-anchored sets from build_function_sets.R against every
# treatment-vs-Untreated and within-arm time contrast.
#
# TWO TESTS PER SET x CONTRAST, because they answer different questions and
# disagreeing is informative:
#
#   COMPETITIVE (Fisher): are DE genes over-represented in this set relative
#     to the rest of the tested genes? Sensitive to how many genes pass the
#     padj/LFC cut, so it is weak when a contrast has few DE genes.
#
#   SELF-CONTAINED (Wilcoxon on log2FC): is the set's fold-change distribution
#     shifted relative to background, regardless of significance? This picks
#     up coordinated small shifts that the Fisher test misses entirely - which
#     matters here, where per-sample depth is ~700k fragments and individual
#     genes rarely clear padj<0.05.
#
# A set shifted by Wilcoxon but null by Fisher = coordinated subthreshold
# response. Report it as such, not as "significant DE".
#
#   Rscript scripts/geneset_tests.R
# ============================================================================

W    <- "/lisc/data/scratch/dome/petersen/ferchiou/Codakia_Transcriptomics"
DE1  <- file.path(W, "analysis/09_deseq2_main")
DE2  <- file.path(W, "analysis/09_deseq2_extra")
SETS <- file.path(W, "analysis/17_function_sets/codakia_sets.rds")
OUT  <- file.path(W, "analysis/18_geneset_tests")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

ALPHA <- 0.05; LFC <- 1
setlist <- readRDS(SETS)
cat(sprintf("sets: %d\n", length(setlist)))

files <- c(list.files(DE1, pattern="_vs_Untreated_T[123]\\.csv$", full.names=TRUE),
           list.files(DE1, pattern="_T[23]_vs_T1\\.csv$",        full.names=TRUE),
           list.files(DE2, pattern="^INT_.*\\.csv$",             full.names=TRUE))
files <- files[!grepl("annotated|summary", files)]
cat(sprintf("contrasts: %d\n\n", length(files)))

res <- list()
for (f in files) {
  nm <- sub("\\.csv$", "", basename(f))
  d  <- read.csv(f, row.names = 1)
  d  <- d[!is.na(d$padj) & !is.na(d$log2FoldChange), ]
  if (!nrow(d)) next
  universe <- rownames(d)
  sig <- universe[d$padj < ALPHA & abs(d$log2FoldChange) > LFC]

  for (s in names(setlist)) {
    g <- intersect(setlist[[s]], universe)
    if (length(g) < 5) next
    inset_sig <- length(intersect(g, sig))
    # competitive
    m <- matrix(c(inset_sig, length(g) - inset_sig,
                  length(sig) - inset_sig,
                  length(universe) - length(g) - length(sig) + inset_sig), 2)
    fi <- fisher.test(m, alternative = "greater")
    # self-contained, directional
    lf_in  <- d$log2FoldChange[rownames(d) %in% g]
    lf_out <- d$log2FoldChange[!rownames(d) %in% g]
    wt <- suppressWarnings(wilcox.test(lf_in, lf_out))
    res[[length(res)+1]] <- data.frame(
      contrast = nm, set = s, n_set = length(g),
      n_sig_in_set = inset_sig, n_sig_total = length(sig),
      fisher_OR = unname(fi$estimate), fisher_p = fi$p.value,
      median_lfc_set = median(lf_in), median_lfc_bg = median(lf_out),
      wilcox_p = wt$p.value, stringsAsFactors = FALSE)
  }
}
r <- do.call(rbind, res)
r$fisher_padj <- ave(r$fisher_p, r$contrast, FUN=function(p) p.adjust(p,"BH"))
r$wilcox_padj <- ave(r$wilcox_p, r$contrast, FUN=function(p) p.adjust(p,"BH"))
r$direction <- ifelse(r$median_lfc_set > r$median_lfc_bg, "up", "down")
write.csv(r, file.path(OUT, "geneset_tests.csv"), row.names = FALSE)

cat("== competitive (Fisher, padj < 0.1) ==\n")
a <- r[r$fisher_padj < 0.1, ]
a <- a[order(a$contrast, a$fisher_padj), ]
if (nrow(a)) for (i in seq_len(nrow(a)))
  cat(sprintf("  %-34s %-18s %2d/%-3d  OR %5.1f  padj %.3f\n",
      a$contrast[i], a$set[i], a$n_sig_in_set[i], a$n_set[i],
      a$fisher_OR[i], a$fisher_padj[i]))
if (!nrow(a)) cat("  none\n")

cat("\n== self-contained (Wilcoxon, padj < 0.05) ==\n")
b <- r[r$wilcox_padj < 0.05, ]
b <- b[order(b$contrast, b$wilcox_padj), ]
if (nrow(b)) for (i in seq_len(nrow(b)))
  cat(sprintf("  %-34s %-18s n=%-3d  median LFC %+5.2f vs %+5.2f  %-4s padj %.2e\n",
      b$contrast[i], b$set[i], b$n_set[i], b$median_lfc_set[i],
      b$median_lfc_bg[i], b$direction[i], b$wilcox_padj[i]))
if (!nrow(b)) cat("  none\n")

cat("\n-> ", OUT, "\n")
