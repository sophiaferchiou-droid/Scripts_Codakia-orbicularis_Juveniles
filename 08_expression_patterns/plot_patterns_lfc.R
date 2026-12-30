# ============================================================================
# plot_patterns_lfc.R
#
# Redraws patterns.pdf and pattern_heatmap.pdf with log2 fold-changes instead
# of z-scores, and exports the numbers.
#
# Z-SCORES vs LOG2FC. The z-score versions show the SHAPE of each response
# (every gene scaled to its own average), which is what the clustering used.
# They hide magnitude: a 1.2-fold and a 30-fold change can look identical.
# These versions show magnitude.
#
# TWO REFERENCES, because they answer different questions:
#   vs_matched   each treatment vs Untreated at the SAME timepoint.
#                = treatment effect. Untreated is 0 by definition, so time in
#                the aquarium is invisible.
#   vs_UntrT1    every group vs Untreated T1 (day-2 controls).
#                Untreated gets its own line, so patterns shared with controls
#                (P01, P02) remain visible as such.
#
# SOURCE OF THE NUMBERS. Fold-changes come straight from DESeq2 (results() +
# lfcShrink, ashr if installed, else normal), on the same fitted model as all
# the contrast tables - not from differences of VST means, which compress
# fold-changes at low counts. Shrinkage pulls noisy low-count genes toward 0,
# so these are conservative.
#
# The clustering into P01..P10 is unchanged; only the displayed values differ.
#
# Outputs -> analysis/20_de_patterns/
#   patterns_lfc_vs_matched.pdf / patterns_lfc_vs_UntrT1.pdf
#   pattern_heatmap_lfc_vs_matched.pdf / pattern_heatmap_lfc_vs_UntrT1.pdf
#   pattern_lfc_trajectories.csv        mean/SE log2FC per pattern x group, both refs
#   pattern_lfc_matrix_vs_matched.csv   gene x 9 columns
#   pattern_lfc_matrix_vs_UntrT1.csv    gene x 12 columns
#
# ~20 shrinkage runs; a few minutes. Safer as a job:
#   sbatch --job-name=lfcplot --cpus-per-task=2 --mem=16G --time=1:00:00 \
#     --output=analysis/logs/lfcplot.out \
#     --wrap "module load R/4.5.2-gfbf-2025b && Rscript scripts/plot_patterns_lfc.R"
# ============================================================================
suppressPackageStartupMessages({
  library(DESeq2); library(pheatmap); library(RColorBrewer)
})
options(stringsAsFactors = FALSE)

W  <- "/lisc/data/scratch/dome/petersen/ferchiou/Codakia_Transcriptomics"
IN <- file.path(W, "analysis/09_deseq2_main")
PD <- file.path(W, "analysis/20_de_patterns")

COND <- c("Untreated","CrudeSed","EnrichCod","Sedimenticola")
TREAT <- COND[-1]
COLS <- c(Untreated="grey45", CrudeSed="#1b9e77", EnrichCod="#d95f02", Sedimenticola="#7570b3")
TPS  <- c("T1","T2","T3")
CAP  <- 4          # heatmap colour range +/- CAP log2FC
SHRINK <- if (requireNamespace("ashr", quietly = TRUE)) "ashr" else "normal"

memb <- read.csv(file.path(PD, "pattern_membership.csv"))
dds  <- readRDS(file.path(IN, "host_dds_main.rds"))
lev  <- levels(colData(dds)$group)
genes <- intersect(memb$gene_id, rownames(dds))
pat   <- setNames(memb$pattern, memb$gene_id)[genes]
cat(sprintf("patterns: %d   genes: %d   shrinkage: %s\n",
            length(unique(pat)), length(genes), SHRINK))

lfc_of <- function(a, b) {
  if (!all(c(a, b) %in% lev)) return(setNames(rep(NA_real_, length(genes)), genes))
  r <- results(dds, contrast = c("group", a, b))
  r <- suppressMessages(lfcShrink(dds, contrast = c("group", a, b), res = r, type = SHRINK))
  r$log2FoldChange[match(genes, rownames(r))]
}

# --- vs matched Untreated: 3 treatments x 3 timepoints -----------------------
cat("computing vs matched Untreated ...\n")
cols_m <- as.vector(outer(TREAT, TPS, paste, sep = "_"))
M <- sapply(cols_m, function(g) lfc_of(g, paste0("Untreated_", sub("^.*_", "", g))))
rownames(M) <- genes

# --- vs Untreated T1: all 12 groups -------------------------------------------
cat("computing vs Untreated T1 ...\n")
cols_b <- as.vector(outer(COND, TPS, paste, sep = "_"))
B <- sapply(cols_b, function(g) if (g == "Untreated_T1") rep(0, length(genes))
                                else lfc_of(g, "Untreated_T1"))
rownames(B) <- genes

# --- tables -------------------------------------------------------------------
ann <- memb[, intersect(c("gene_id","interpro_desc","de_in"), names(memb))]
o   <- order(pat, -rowMeans(M, na.rm = TRUE))
out_m <- merge(data.frame(gene_id = genes[o], pattern = pat[o], round(M[o, ], 3),
                          check.names = FALSE), ann, by = "gene_id", sort = FALSE)
out_b <- merge(data.frame(gene_id = genes[o], pattern = pat[o], round(B[o, ], 3),
                          check.names = FALSE), ann, by = "gene_id", sort = FALSE)
out_m <- out_m[match(genes[o], out_m$gene_id), ]
out_b <- out_b[match(genes[o], out_b$gene_id), ]
write.csv(out_m, file.path(PD, "pattern_lfc_matrix_vs_matched.csv"), row.names = FALSE)
write.csv(out_b, file.path(PD, "pattern_lfc_matrix_vs_UntrT1.csv"),  row.names = FALSE)

traj <- function(X, ref) do.call(rbind, lapply(sort(unique(pat)), function(p) {
  xx <- X[names(pat)[pat == p], , drop = FALSE]
  data.frame(reference = ref, pattern = p, n_genes = nrow(xx), group = colnames(xx),
             condition = sub("_T[123]$", "", colnames(xx)), timepoint = sub("^.*_", "", colnames(xx)),
             mean_log2FC = round(colMeans(xx, na.rm = TRUE), 3),
             se = round(apply(xx, 2, sd, na.rm = TRUE) / sqrt(nrow(xx)), 3),
             median_log2FC = round(apply(xx, 2, median, na.rm = TRUE), 3))
}))
tt <- rbind(traj(M, "vs_matched_Untreated"), traj(B, "vs_Untreated_T1"))
write.csv(tt, file.path(PD, "pattern_lfc_trajectories.csv"), row.names = FALSE)

# --- trajectory plots ---------------------------------------------------------
plot_traj <- function(X, conds, file, ylab, zero_line_label) {
  ps <- sort(unique(pat)); nc <- min(4, length(ps)); nr <- ceiling(length(ps)/nc)
  pdf(file.path(PD, file), width = 3.2*nc, height = 2.9*nr)
  par(mfrow = c(nr, nc), mar = c(3, 3.4, 2.4, 0.6), mgp = c(2, 0.6, 0))
  for (p in ps) {
    xx <- X[names(pat)[pat == p], , drop = FALSE]
    mu <- colMeans(xx, na.rm = TRUE)
    se <- apply(xx, 2, sd, na.rm = TRUE) / sqrt(nrow(xx))
    yl <- range(c(-0.5, 0.5, mu - se, mu + se), na.rm = TRUE)
    plot(NA, xlim = c(0.9, 3.1), ylim = yl, xaxt = "n", xlab = "", ylab = ylab,
         main = sprintf("%s  (n=%d)", p, nrow(xx)))
    axis(1, at = 1:3, labels = c("T1 (2 d)","T2 (4 d)","T3 (8 d)"))
    abline(h = 0, col = "grey70", lty = 2)
    for (cn in conds) {
      y <- mu[paste(cn, TPS, sep = "_")]; s <- se[paste(cn, TPS, sep = "_")]
      arrows(1:3, y - s, 1:3, y + s, angle = 90, code = 3, length = 0.02, col = COLS[cn])
      lines(1:3, y, col = COLS[cn], lwd = 2.2, type = "b", pch = 19)
    }
    if (p == ps[1]) legend("topright", c(conds, zero_line_label),
                           col = c(COLS[conds], "grey70"), lwd = c(rep(2, length(conds)), 1),
                           lty = c(rep(1, length(conds)), 2), bty = "n", cex = 0.65)
  }
  dev.off()
}
plot_traj(M, TREAT, "patterns_lfc_vs_matched.pdf",
          "mean log2FC vs Untreated (same day)", "Untreated = 0")
plot_traj(B, COND,  "patterns_lfc_vs_UntrT1.pdf",
          "mean log2FC vs Untreated T1", "Untreated T1 = 0")

# --- heatmaps -----------------------------------------------------------------
heat <- function(X, file, title) {
  X <- X[genes[o], , drop = FALSE]
  X[X >  CAP] <-  CAP; X[X < -CAP] <- -CAP
  anr <- data.frame(pattern = pat[genes[o]], row.names = genes[o])
  anc <- data.frame(condition = sub("_T[123]$", "", colnames(X)),
                    timepoint = sub("^.*_", "", colnames(X)), row.names = colnames(X))
  gaps <- cumsum(table(pat[genes[o]]))[-length(unique(pat))]
  pdf(file.path(PD, file), width = 7.5, height = 10)
  pheatmap(X, cluster_rows = FALSE, cluster_cols = FALSE,
           annotation_row = anr, annotation_col = anc, show_rownames = FALSE,
           gaps_row = gaps,
           color = colorRampPalette(rev(brewer.pal(11, "RdBu")))(60),
           breaks = seq(-CAP, CAP, length.out = 61), border_color = NA,
           main = title, fontsize_col = 8)
  dev.off()
}
heat(M, "pattern_heatmap_lfc_vs_matched.pdf",
     sprintf("log2FC vs Untreated at the same timepoint (capped at +/-%d)", CAP))
heat(B, "pattern_heatmap_lfc_vs_UntrT1.pdf",
     sprintf("log2FC vs Untreated T1 (capped at +/-%d)", CAP))

# --- console summary ------------------------------------------------------------
cat("\n== mean log2FC vs matched Untreated, per pattern ==\n")
s <- reshape(tt[tt$reference == "vs_matched_Untreated", c("pattern","group","mean_log2FC")],
             idvar = "pattern", timevar = "group", direction = "wide")
names(s) <- sub("mean_log2FC\\.", "", names(s))
print(s, row.names = FALSE)
cat("\n-> ", PD, "\n")
