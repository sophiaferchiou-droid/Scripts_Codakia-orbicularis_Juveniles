# ===========================================================================
# Heatmaps of significant genes across treatments and timepoints.
#
# PLOTTED VALUES: VST (variance-stabilised) counts, row-centred (each gene's
# mean subtracted). Raw counts would be dominated by expression level - a
# housekeeping gene at 10,000 counts would swamp an immune gene at 200.
# Centring shows RELATIVE change per gene, which is what the contrasts test.
#
# WHY VST AND NOT log2(normalized+1): VST removes the mean-variance trend, so
# low-count genes do not dominate the clustering with sampling noise. This
# matters here - assigned depth is only ~0.5-1.3M fragments per sample.
#
# SAMPLE ORDER IS FIXED, NOT CLUSTERED, on the columns: condition then
# timepoint. Clustering columns would let library depth drive the dendrogram
# (PC1 correlates with depth at r = -0.52), which would be misleading.
# Rows ARE clustered - that is where the biology is.
#
# Usage:
#   Rscript scripts/heatmaps.R
# ===========================================================================

suppressPackageStartupMessages({
  library(DESeq2); library(pheatmap); library(RColorBrewer)
})

W      <- "/lisc/data/scratch/dome/petersen/ferchiou/Codakia_Transcriptomics"
INDIR  <- file.path(W, "analysis/09_deseq2_main")
EXTRA  <- file.path(W, "analysis/09_deseq2_extra")
OUTDIR <- file.path(W, "analysis/13_heatmaps")
ANN    <- file.path(W, "metadata/gene_best_annotation.tsv")
dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)

ALPHA <- 0.05; LFC <- 1

vsd <- readRDS(file.path(INDIR, "host_vsd_main.rds"))
md  <- as.data.frame(colData(vsd))
mat_all <- assay(vsd)

ann <- read.delim(ANN, stringsAsFactors = FALSE)
lab <- setNames(ann$interpro_desc, ann$gene_id)

# fixed column order: condition, then timepoint
ord <- order(factor(md$condition,
                    levels = c("Untreated","CrudeSed","EnrichCod","Sedimenticola")),
             md$timepoint)
md  <- md[ord, ]; mat_all <- mat_all[, rownames(md)]

anncol <- data.frame(condition = md$condition, timepoint = md$timepoint,
                     row.names = rownames(md))
anncolors <- list(
  condition = c(Untreated="grey70", CrudeSed="#1b9e77",
                EnrichCod="#d95f02", Sedimenticola="#7570b3"),
  timepoint = c(T1="#deebf7", T2="#9ecae1", T3="#3182bd"))

sig_from <- function(path) {
  if (!file.exists(path)) return(character(0))
  d <- read.csv(path, row.names = 1)
  rownames(d)[!is.na(d$padj) & d$padj < ALPHA & abs(d$log2FoldChange) > LFC]
}

# gene label: id + short domain description, truncated so the plot stays legible
mklab <- function(g) {
  d <- lab[g]; d[is.na(d)] <- ""
  d <- substr(d, 1, 38)
  ifelse(d == "", g, paste0(g, "  ", d))
}

draw <- function(genes, title, file, show_names = NA, ph = NULL) {
  genes <- intersect(unique(genes), rownames(mat_all))
  if (length(genes) < 2) { message("  skip (", length(genes), " genes): ", title); return(invisible()) }
  m <- mat_all[genes, , drop = FALSE]
  m <- m - rowMeans(m)                       # row-centre
  if (is.na(show_names)) show_names <- length(genes) <= 60
  rn <- if (show_names) mklab(genes) else rep("", length(genes))
  h  <- if (!is.null(ph)) ph else max(5, min(26, 0.16 * length(genes) + 3))
  pdf(file.path(OUTDIR, file), width = 11, height = h)
  pheatmap(m,
           cluster_rows = TRUE, cluster_cols = FALSE,
           annotation_col = anncol, annotation_colors = anncolors,
           labels_row = rn, show_colnames = TRUE, fontsize_col = 7,
           fontsize_row = if (show_names) 6.5 else 4,
           color = colorRampPalette(rev(brewer.pal(11, "RdBu")))(60),
           breaks = seq(-3, 3, length.out = 61),
           border_color = NA, main = title)
  dev.off()
  message(sprintf("  %-52s %4d genes -> %s", title, length(genes), file))
}

message("heatmaps:")

# --- 1. union of all main contrasts: the global picture ---------------------
files <- list.files(INDIR, pattern = "_vs_.*\\.csv$", full.names = TRUE)
files <- files[!grepl("annotated|DE_summary", files)]
allsig <- unique(unlist(lapply(files, sig_from)))
draw(allsig, "All significant genes (any main contrast)", "01_all_contrasts.pdf",
     show_names = FALSE, ph = 12)

# --- 2. per-contrast -------------------------------------------------------
draw(sig_from(file.path(INDIR,"Sedimenticola_vs_Untreated_T1.csv")),
     "Sedimenticola vs Untreated, T1", "02_Sed_vs_Untr_T1.pdf")
draw(sig_from(file.path(INDIR,"EnrichCod_vs_Untreated_T1.csv")),
     "EnrichCod vs Untreated, T1", "03_Enrich_vs_Untr_T1.pdf")
draw(sig_from(file.path(INDIR,"Sedimenticola_T3_vs_T1.csv")),
     "Sedimenticola, T3 vs T1", "04_Sed_T3vsT1.pdf", show_names = FALSE, ph = 10)
draw(sig_from(file.path(INDIR,"CrudeSed_T3_vs_T1.csv")),
     "CrudeSed, T3 vs T1", "05_CrudeSed_T3vsT1.pdf")
draw(sig_from(file.path(INDIR,"EnrichCod_T3_vs_T1.csv")),
     "EnrichCod, T3 vs T1", "06_Enrich_T3vsT1.pdf", show_names = FALSE, ph = 10)

# --- 3. interaction contrasts: treatment-specific time response ------------
draw(sig_from(file.path(EXTRA,"INT_Sedimenticola_T3vsT1.csv")),
     "Interaction: Sedimenticola time response vs Untreated",
     "07_INT_Sed_T3vsT1.pdf", show_names = FALSE, ph = 11)

# --- 4. the shared Sedimenticola core --------------------------------------
a <- sig_from(file.path(EXTRA,"INT_Sedimenticola_T2vsT1.csv"))
b <- sig_from(file.path(EXTRA,"INT_Sedimenticola_T3vsT1.csv"))
draw(intersect(a,b), "Sedimenticola: sustained interaction genes (T2 and T3)",
     "08_Sed_sustained_core.pdf")

# --- 5. targeted panels from the GO results --------------------------------
panel <- function(pattern, title, file) {
  g <- names(lab)[grepl(pattern, lab, ignore.case = TRUE)]
  g <- intersect(g, allsig)
  draw(g, title, file)
}
panel("ubiquitin|RING|RBR",        "Ubiquitin system (significant genes)",   "09_ubiquitin.pdf")
panel("tRNA ligase|tRNA synthetase","Aminoacyl-tRNA ligases (significant)",  "10_trna_ligases.pdf")
panel("papain|Peptidase C1A",      "Papain-family peptidases (significant)", "11_peptidases.pdf")
panel("bZIP|AP-1|Ets domain",      "bZIP / AP-1 / Ets transcription factors","12_TFs.pdf")

message("\n-> ", OUTDIR)

# --- 6. union of the nine within-timepoint treatment-vs-Untreated contrasts -
wt <- unique(unlist(lapply(
  list.files(INDIR, pattern = "_vs_Untreated_T[123]\\.csv$", full.names = TRUE),
  sig_from)))
draw(wt, "Significant in any treatment-vs-Untreated (matched timepoint)",
     "13_within_timepoint_union.pdf", show_names = FALSE, ph = 11)
