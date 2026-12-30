# ===========================================================================
# DESeq2 - MAIN ARMS ONLY
#
#   CrudeSed / EnrichCod / Sedimenticola / Untreated  x  T1, T2, T3
#   n=3 per cell, except CrudeSed T3 (n=2, see CC12T3 note below)
#   = 35 samples
#
# Everything else is EXCLUDED here and handled separately:
#   Infection (RRT1.1-1.3, NRR1-3)  different library chemistry - four
#                                   independent metrics separate them from
#                                   the main arms (rRNA %, unique mapping %,
#                                   multi-mapping %, symbiont load), so
#                                   chemistry is confounded with group.
#   PosCtrl1/2 (PLR, PRR)           n=1 each; no within-group variance.
#
# MODEL: ~ group, where group = condition_timepoint.
# Each treatment is contrasted against Untreated WITHIN its timepoint, and
# T3-vs-T1 is computed within each arm. An additive ~condition + timepoint
# model would assume parallel time trends across arms - the very thing being
# tested.
#
# PREFILTER: >=10 counts in at least `smallest group size` samples. A global
# rowSums filter would structurally remove genes that are OFF in one condition
# and ON in another - exactly the on/off responses this design targets.
#
# NOTE ON CC12T3: this sample breaks the CC1/CC2/CC3 naming of its arm and
# leaves CrudeSed T3 with n=2. If it is a POOLED sample its variance structure
# differs from its neighbours. Unresolved - flagged in the output.
# ===========================================================================

suppressPackageStartupMessages({
  library(DESeq2); library(ggplot2); library(pheatmap)
})

WORK   <- "/lisc/data/scratch/dome/petersen/ferchiou/Codakia_Transcriptomics"
COUNTS <- file.path(WORK, "analysis/11_counts_merged")
OUTDIR <- file.path(WORK, "analysis/09_deseq2_merged")
META   <- file.path(WORK, "metadata/samples.tsv")
dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)

MAIN_ARMS <- c("CrudeSed", "EnrichCod", "Sedimenticola", "Untreated")
REFERENCE <- "Untreated"
ALPHA <- 0.05
LFC   <- 1

# lfcShrink: ashr if available, otherwise DESeq2's built-in normal
SHRINK <- if (requireNamespace("ashr", quietly = TRUE)) "ashr" else "normal"
message("shrinkage estimator: ", SHRINK)

# ---------------------------------------------------------------------------
meta <- read.delim(META, stringsAsFactors = FALSE)
rownames(meta) <- meta$sample_id

f <- file.path(COUNTS, "host.merged.counts.txt")
if (!file.exists(f)) stop("host counts not found: ", f)
cts <- read.delim(f, comment.char = "#", check.names = FALSE)
rownames(cts) <- cts$Geneid
cts <- as.matrix(cts[, -(1:6), drop = FALSE])
colnames(cts) <- sub("\\..*$", "", basename(colnames(cts)))

# --- subset to the main arms ------------------------------------------------
keep <- intersect(colnames(cts), rownames(meta))
md   <- meta[keep, ]
md   <- md[md$condition %in% MAIN_ARMS, ]
md$group     <- factor(paste(md$condition, md$timepoint, sep = "_"))
md$condition <- factor(md$condition, levels = c(REFERENCE,
                        setdiff(MAIN_ARMS, REFERENCE)))
md$timepoint <- factor(md$timepoint, levels = c("T1", "T2", "T3"))
cm <- cts[, md$sample_id, drop = FALSE]

message("\n=== main arms ===")
message("samples: ", nrow(md), "   genes: ", nrow(cm))
print(table(md$condition, md$timepoint))
message("excluded: ",
        paste(setdiff(colnames(cts), md$sample_id), collapse = ", "))

# --- library sizes, before anything else -----------------------------------
ls_df <- data.frame(sample_id = md$sample_id, condition = md$condition,
                    timepoint = md$timepoint,
                    assigned = colSums(cm), genes_detected = colSums(cm > 0))
write.csv(ls_df, file.path(OUTDIR, "library_sizes.csv"), row.names = FALSE)
message("\nassigned fragments: min ", format(min(ls_df$assigned), big.mark = ","),
        "  median ", format(median(ls_df$assigned), big.mark = ","),
        "  max ", format(max(ls_df$assigned), big.mark = ","))
message("genes detected: min ", min(ls_df$genes_detected),
        "  median ", median(ls_df$genes_detected),
        "  max ", max(ls_df$genes_detected))

# ---------------------------------------------------------------------------
dds <- DESeqDataSetFromMatrix(cm, md, ~ group)

smallest <- min(table(md$group))
keepg <- rowSums(counts(dds) >= 10) >= smallest
message("\nprefilter: ", sum(keepg), " / ", nrow(dds),
        " genes kept (>=10 counts in >= ", smallest, " samples)")
dds <- dds[keepg, ]

dds <- DESeq(dds)
saveRDS(dds, file.path(OUTDIR, "host_dds_main.rds"))
write.csv(counts(dds, normalized = TRUE),
          file.path(OUTDIR, "host_normalized_counts.csv"))

# --- QC ---------------------------------------------------------------------
vsd <- vst(dds, blind = TRUE)
saveRDS(vsd, file.path(OUTDIR, "host_vsd_main.rds"))

pca <- plotPCA(vsd, intgroup = c("condition", "timepoint"), returnData = TRUE)
pv  <- round(100 * attr(pca, "percentVar"))
p <- ggplot(pca, aes(PC1, PC2, colour = condition, shape = timepoint)) +
     geom_point(size = 3.5, alpha = 0.85) +
     geom_text(aes(label = name), size = 2.3, vjust = -1.1, show.legend = FALSE) +
     xlab(paste0("PC1: ", pv[1], "% variance")) +
     ylab(paste0("PC2: ", pv[2], "% variance")) +
     ggtitle("Host, main arms - VST PCA") + theme_bw()
ggsave(file.path(OUTDIR, "PCA.pdf"), p, width = 8.5, height = 6.5)
write.csv(pca, file.path(OUTDIR, "PCA_coordinates.csv"), row.names = FALSE)

d <- as.matrix(dist(t(assay(vsd))))
ann <- as.data.frame(md[, c("condition", "timepoint")])
rownames(ann) <- md$sample_id
pdf(file.path(OUTDIR, "sample_distances.pdf"), width = 10, height = 9)
pheatmap(d, annotation_col = ann, annotation_row = ann,
         main = "Host, main arms - VST sample distances")
dev.off()

pdf(file.path(OUTDIR, "dispersion.pdf"), width = 7, height = 6)
plotDispEsts(dds, main = "Host, main arms")
dev.off()

# --- contrasts ---------------------------------------------------------------
summ <- list()
do_contrast <- function(a, b, nm) {
  if (!all(c(a, b) %in% levels(md$group))) return(invisible(NULL))
  r <- results(dds, contrast = c("group", a, b), alpha = ALPHA)
  r <- lfcShrink(dds, contrast = c("group", a, b), res = r, type = SHRINK)
  write.csv(as.data.frame(r[order(r$padj), ]),
            file.path(OUTDIR, paste0(nm, ".csv")))
  up   <- sum(!is.na(r$padj) & r$padj < ALPHA & r$log2FoldChange >  LFC)
  down <- sum(!is.na(r$padj) & r$padj < ALPHA & r$log2FoldChange < -LFC)
  message(sprintf("  %-36s up %5d   down %5d", nm, up, down))
  summ[[nm]] <<- c(up = up, down = down)
}

message("\n--- treatment vs Untreated, within timepoint ---")
for (tp in levels(md$timepoint)) {
  for (cond in setdiff(MAIN_ARMS, REFERENCE)) {
    do_contrast(paste0(cond, "_", tp), paste0(REFERENCE, "_", tp),
                paste0(cond, "_vs_Untreated_", tp))
  }
}

message("\n--- time within arm ---")
for (cond in MAIN_ARMS) {
  do_contrast(paste0(cond, "_T2"), paste0(cond, "_T1"), paste0(cond, "_T2_vs_T1"))
  do_contrast(paste0(cond, "_T3"), paste0(cond, "_T1"), paste0(cond, "_T3_vs_T1"))
}

s <- do.call(rbind, summ)
write.csv(data.frame(contrast = rownames(s), s),
          file.path(OUTDIR, "DE_summary.csv"), row.names = FALSE)

message("\n--- summary ---")
print(data.frame(contrast = rownames(s), s), row.names = FALSE)

message("\nNOTE: Untreated_T3_vs_T1 measures aquarium acclimation, not")
message("treatment. Genes changing there are a baseline to subtract, not a")
message("colonisation response.")
message("\nOutputs -> ", OUTDIR)
sink(file.path(OUTDIR, "sessionInfo.txt")); print(sessionInfo()); sink()
