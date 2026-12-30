# ===========================================================================
# Supplementary figures: sample ordination and the full significant-gene set
#   S-PCA   principal components of the VST-transformed host counts
#   S-HEAT  all genes significant in any main contrast, as row z-scores
#
# Both use the palette defined in 00_setup.R, so colours match Figures 1-5:
#   Untreated grey, crude sediment blue, Codakia enrichment orange,
#   Sedimenticola purple.
# ===========================================================================
if (!exists("COL")) {
  # 00_setup.R is not necessarily beside this script: the figure scripts live
  # in reproduce/R while this one may be run from a scripts/ directory or from
  # the project root. Look beside the script, then in the usual relative
  # places, then upwards through the parent directories. CODAKIA_SETUP
  # overrides the search.
  .a   <- commandArgs(trailingOnly = FALSE)
  .f   <- sub("^--file=", "", .a[grep("^--file=", .a)])
  .here <- if (length(.f)) dirname(normalizePath(.f, mustWork = FALSE)) else getwd()

  .try <- character(0)
  .env <- Sys.getenv("CODAKIA_SETUP", "")
  if (nzchar(.env)) .try <- c(.try, .env)
  .roots <- unique(c(.here, getwd()))
  for (.r in .roots) {
    .p <- .r
    for (.up in 0:4) {                      # this directory and four above it
      .try <- c(.try, file.path(.p, c("00_setup.R", "R/00_setup.R",
                                      "reproduce/R/00_setup.R",
                                      "paper_out/R/reproduce/R/00_setup.R")))
      .p <- dirname(.p)
      if (.p == dirname(.p)) break          # reached the filesystem root
    }
  }
  .setup <- Filter(file.exists, unique(.try))[1]
  if (is.na(.setup)) {
    # Last resort: any immediate subdirectory of the script's folder, its
    # parent or the working directory - this catches layouts such as
    # scripts/R_Figures_Paper/00_setup.R without hard-coding the name.
    .scan <- unique(c(.roots, dirname(.roots)))
    .subs <- unlist(lapply(.scan, function(d)
      tryCatch(list.dirs(d, recursive = FALSE, full.names = TRUE),
               error = function(e) character(0))))
    .hit  <- Filter(file.exists, file.path(.subs, "00_setup.R"))
    if (length(.hit)) .setup <- .hit[1]
  }
  if (is.na(.setup))
    stop("Could not find 00_setup.R. It defines the palette (COL, LAB) and the\n",
         "  paths CSVD and FIGD that this script needs. Either run this script\n",
         "  from the folder holding your other figure scripts, or point at it:\n",
         "      CODAKIA_SETUP=/path/to/00_setup.R Rscript 04_pca_heatmap.R\n",
         "  Locate it with:  find . -name 00_setup.R", call. = FALSE)
  message("setup: ", .setup)
  # Not chdir = TRUE: 00_setup.R resolves its own BASE from the --file=
  # argument of the script being run, which is relative to the directory the
  # job was launched from. Changing directory while sourcing breaks it.
  source(.setup)
}
for (.v in c("CSVD", "FIGD", "COL", "LAB", "ARMS", "TPS", "DAYS"))
  if (!exists(.v)) stop("00_setup.R did not define ", .v, call. = FALSE)

# Where the figures are written. FIGD from 00_setup.R is derived from the
# script's own path, so it moves depending on how the script is invoked. Set
# it explicitly here, or pass CODAKIA_FIGDIR, to put the output somewhere
# predictable:
#     CODAKIA_FIGDIR=analysis/30_figures Rscript scripts/04_pca_heatmap.R
if (nzchar(Sys.getenv("CODAKIA_FIGDIR")))
  FIGD <- Sys.getenv("CODAKIA_FIGDIR")
dir.create(FIGD, recursive = TRUE, showWarnings = FALSE)
FIGD <- normalizePath(FIGD)
message("figures -> ", FIGD)

NTOP     <- 500      # genes used for the PCA, by decreasing variance
Z_LIMIT  <- 3        # heatmap colour scale saturates here
LABEL_PCA <- TRUE    # draw sample labels on the PCA

# --- inputs ----------------------------------------------------------------
# VST matrix: genes in rows, samples in columns, first column the gene ID.
# Set VST_FILE explicitly if it is not found automatically.
# Sample names are of the form <code><replicate><timepoint>: U1T1, CC3T2,
# E2T3, S1T1. Declared here because the VST search validates candidate files
# by checking that their column names parse this way.
CODE <- c(U = "Untreated", CC = "CrudeSed", E = "EnrichCod", S = "Sedimenticola")
SAMPLE_RX <- sprintf("^(%s)[0-9]+T[0-9]+$", paste(names(CODE), collapse = "|"))

# A VST matrix has samples as columns. A DESeq2 results table has baseMean,
# log2FoldChange and so on, and must not be accepted: matching on the filename
# alone is not enough, because "T2vsT1" contains the letters "vst".
#
# The matrix may be a CSV, or the saved DESeqTransform object that the DESeq2
# script writes (host_vsd_main.rds) - read whichever is given.
read_vst <- function(path) {
  if (grepl("\\.rds$", path, ignore.case = TRUE)) {
    x <- readRDS(path)
    if (!is.matrix(x) && !is.data.frame(x)) {
      if (!requireNamespace("SummarizedExperiment", quietly = TRUE))
        stop("Reading ", basename(path), " needs the SummarizedExperiment ",
             "package. Load the module that provides DESeq2, or point ",
             "VST_FILE at a CSV instead.", call. = FALSE)
      x <- SummarizedExperiment::assay(x)
    }
    as.matrix(x)
  } else {
    as.matrix(read.csv(path, row.names = 1, check.names = FALSE))
  }
}

vst_colnames <- function(path) {
  tryCatch({
    if (grepl("\\.rds$", path, ignore.case = TRUE)) colnames(read_vst(path))
    else names(read.csv(path, nrows = 1, check.names = FALSE))[-1]
  }, error = function(e) character(0))
}

looks_like_vst <- function(path) {
  cols <- vst_colnames(path)
  length(cols) >= 4 && sum(grepl(SAMPLE_RX, cols)) >= max(4, 0.8 * length(cols))
}

# VST_FILE may be set to an absolute path before sourcing; otherwise the file
# is looked for by name in CSVD and then by a bounded search of the project,
# because the matrix is usually written beside the DESeq2 output rather than
# into the figure CSV folder.
if (!exists("VST_FILE") || !nzchar(VST_FILE) || !file.exists(VST_FILE)) {
  .cand <- c("host_vsd_main.rds", "vst_host.csv", "vst_matrix.csv", "vst.csv",
             "vst_counts.csv", "host_vst.csv", "Patterns/vst_matrix.csv")
  .hit <- Filter(looks_like_vst, Filter(file.exists, file.path(CSVD, .cand)))[1]

  if (is.na(.hit)) {
    # "vst" must appear as its own token, not inside "T2vsT1"; and every
    # candidate is then checked by its header before being accepted.
    .roots <- Filter(dir.exists, unique(c(CSVD, dirname(CSVD), getwd(),
                                          file.path(getwd(), "analysis"))))
    .found <- unique(unlist(lapply(.roots, function(r)
      tryCatch(list.files(r, pattern = "(?i)(^|[._-])(vst|rlog|vsd)([._-]|$)",
                          recursive = TRUE, full.names = TRUE),
               error = function(e) character(0)))))
    .ok <- Filter(looks_like_vst, .found)
    if (length(.ok)) {
      .hit <- .ok[1]
      if (length(.ok) > 1)
        message("several per-sample matrices found; using the first:\n  ",
                paste(.ok, collapse = "\n  "))
    } else if (length(.found)) {
      message(sprintf(paste("%d file(s) matched by name but none has sample",
                            "columns (%s):"), length(.found), SAMPLE_RX),
              "\n  ", paste(utils::head(.found, 10), collapse = "\n  "))
    }
  }

  if (is.na(.hit))
    stop("No per-sample VST matrix found.\n",
         "  It does not appear to have been written to disk - the original\n",
         "  PCA and heatmap were probably drawn inside the DESeq2 script from\n",
         "  the in-memory object. Export it there and rerun:\n\n",
         "      vsd <- DESeq2::vst(dds, blind = FALSE)\n",
         "      write.csv(SummarizedExperiment::assay(vsd),\n",
         "                file.path(ROOT, \"analysis/09_deseq2_main/vst_matrix.csv\"))\n\n",
         "  Then set VST_FILE at the top of this script, or leave it to be\n",
         "  found automatically. Genes in rows, samples in columns, gene ID\n",
         "  in the first column.", call. = FALSE)
  VST_FILE <- .hit
}
message("VST matrix: ", VST_FILE)

vst <- read_vst(VST_FILE)
storage.mode(vst) <- "double"

# --- sample metadata, parsed from the sample names -------------------------
# Parsing the column names avoids depending on a separate sample sheet
# staying in step with the count matrix.
parse_samples <- function(ids) {
  tp   <- toupper(sub("^.*?(T[0-9]+)$", "\\1", ids))
  code <- sub("^([A-Za-z]+).*$", "\\1", ids)
  cond <- unname(CODE[code])
  bad  <- is.na(cond) | !tp %in% TPS
  if (any(bad))
    stop("Could not parse these sample names: ",
         paste(ids[bad], collapse = ", "),
         ". Expected <code><replicate><timepoint>, code one of ",
         paste(names(CODE), collapse = "/"), ".", call. = FALSE)
  data.frame(sample = ids, condition = arm_factor(cond), timepoint = tp_factor(tp),
             stringsAsFactors = FALSE)
}
meta <- parse_samples(colnames(vst))
message(sprintf("samples: %d  (%s)", nrow(meta),
                paste(sprintf("%s n=%d", levels(meta$condition),
                              tabulate(meta$condition, nlevels(meta$condition))),
                      collapse = ", ")))

# ===========================================================  S-PCA
# Same construction as DESeq2::plotPCA: the NTOP most variable genes, samples
# centred but not scaled.
rv   <- apply(vst, 1, var)
sel  <- order(rv, decreasing = TRUE)[seq_len(min(NTOP, sum(rv > 0)))]
pca  <- prcomp(t(vst[sel, , drop = FALSE]), center = TRUE, scale. = FALSE)
pct  <- round(100 * pca$sdev^2 / sum(pca$sdev^2))

sc <- data.frame(PC1 = pca$x[, 1], PC2 = pca$x[, 2], meta)

pPCA <- ggplot(sc, aes(PC1, PC2, colour = condition, shape = timepoint)) +
  geom_hline(yintercept = 0, colour = "#EEEEEE", linewidth = .25) +
  geom_vline(xintercept = 0, colour = "#EEEEEE", linewidth = .25) +
  geom_point(size = 2.1) +
  scale_colour_manual(values = COL, labels = LAB, name = NULL) +
  # Shape encodes time here, not treatment: a PCA has to carry both factors,
  # and colour is reserved for treatment throughout the paper.
  scale_shape_manual(values = c(T1 = 16, T2 = 17, T3 = 15),
                     labels = sprintf("%s (day %d)", TPS, DAYS[TPS]),
                     name = NULL) +
  labs(x = sprintf("PC1: %d%% of variance", pct[1]),
       y = sprintf("PC2: %d%% of variance", pct[2]),
       title = "Sample ordination, variance-stabilised host counts",
       caption = sprintf(paste("Principal components of the %d most variable",
                               "genes across the %d juvenile libraries."),
                         length(sel), nrow(meta))) +
  theme_codakia() +
  theme(legend.position = "right", legend.text = element_text(size = 6.8),
        legend.key.height = unit(10, "pt"))

if (LABEL_PCA) {
  if (requireNamespace("ggrepel", quietly = TRUE)) {
    pPCA <- pPCA + ggrepel::geom_text_repel(
      aes(label = sample), size = 1.9, colour = "#555555",
      segment.colour = "#CCCCCC", segment.size = .2, max.overlaps = Inf,
      show.legend = FALSE)
  } else {
    message("ggrepel not installed - labels placed without repulsion.")
    pPCA <- pPCA + geom_text(aes(label = sample), size = 1.9, vjust = -0.9,
                             colour = "#555555", show.legend = FALSE)
  }
}
save_fig(pPCA, "FigS_PCA_host_vst", 6.4, 4.6)

# ===========================================================  S-HEAT
# Genes significant in any main contrast. Supply the list in SIG_FILE (one
# gene ID per line, or a CSV with a gene_id column); otherwise it is rebuilt
# as the union of padj < ALPHA over the contrast tables matched by DE_GLOB.
ALPHA    <- 0.05
SIG_FILE <- file.path(CSVD, "significant_genes_any_contrast.txt")

# The "main" contrasts are each treatment against untreated at the SAME time
# point. This deliberately excludes the XT_ tables (treatment at one time
# point against untreated at another) and the INT_ interaction tables, which
# would otherwise be swept up by a looser pattern.
MAIN_RX <- "^(CrudeSed|EnrichCod|Sedimenticola)_vs_Untreated_T[0-9]+(\\.annotated)?\\.csv$"

sig <- if (file.exists(SIG_FILE)) {
  x <- read.csv(SIG_FILE, header = TRUE, stringsAsFactors = FALSE)
  if (ncol(x) == 1 && !"gene_id" %in% names(x))
    x <- read.table(SIG_FILE, header = FALSE, stringsAsFactors = FALSE,
                    col.names = "gene_id")
  unique(x$gene_id)
} else {
  .roots <- Filter(dir.exists, unique(c(CSVD, dirname(CSVD), getwd(),
                                        file.path(getwd(), "analysis"))))
  fs <- unique(unlist(lapply(.roots, function(r)
    tryCatch(list.files(r, pattern = MAIN_RX, recursive = TRUE,
                        full.names = TRUE),
             error = function(e) character(0)))))
  # Prefer annotated copies where both exist, so one contrast is not counted twice.
  .key <- sub("\\.annotated\\.csv$", ".csv", basename(fs))
  fs   <- fs[!duplicated(.key) | grepl("\\.annotated\\.csv$", fs)]
  fs   <- fs[!duplicated(sub("\\.annotated\\.csv$", ".csv", basename(fs)))]
  if (!length(fs))
    stop("No significant-gene list, and no treatment-vs-untreated contrast ",
         "tables found.\n  Searched: ", paste(.roots, collapse = ", "),
         "\n  for file names matching ", MAIN_RX,
         "\n  Set SIG_FILE to a list of gene IDs, or adjust MAIN_RX.",
         call. = FALSE)
  message(sprintf("rebuilding the significant set from %d contrast tables:",
                  length(fs)))
  for (.f in sort(fs)) message("  ", basename(.f))
  unique(unlist(lapply(fs, function(f) {
    d <- read.csv(f, stringsAsFactors = FALSE)
    if (!all(c("gene_id", "padj") %in% names(d))) return(character(0))
    d$gene_id[!is.na(d$padj) & d$padj < ALPHA]
  })))
}
sig <- intersect(sig, rownames(vst))
if (!length(sig)) stop("None of the significant genes are in the VST matrix.",
                       call. = FALSE)
message(sprintf("heatmap: %d genes x %d samples", length(sig), nrow(meta)))

# Row z-scores. Genes with zero variance would divide by zero, so drop them.
m  <- vst[sig, , drop = FALSE]
sd0 <- apply(m, 1, sd)
m  <- m[sd0 > 0, , drop = FALSE]
z  <- t(scale(t(m)))
# pheatmap leaves cells outside the break range unpainted, so clip to the
# scale rather than losing them. This is the equivalent of oob = squish in
# Figure 4 and must be stated in the legend.
n_clip <- sum(abs(z) > Z_LIMIT)
z[z >  Z_LIMIT] <-  Z_LIMIT
z[z < -Z_LIMIT] <- -Z_LIMIT
if (n_clip)
  message(sprintf("  %d of %d cells (%.2f%%) clipped to +/-%g",
                  n_clip, length(z), 100 * n_clip / length(z), Z_LIMIT))

# Columns in the paper's order - treatment, then time - rather than clustered,
# so the panel reads the same way as every other figure.
ord <- order(meta$condition, meta$timepoint, meta$sample)
z   <- z[, ord, drop = FALSE]
# Treatments carry the same names as in every other figure, not the internal
# codes, so the annotation bar reads the same way as the Figure 1-5 legends.
ann <- data.frame(
  timepoint = factor(sprintf("%s (day %d)", meta$timepoint[ord],
                             DAYS[as.character(meta$timepoint[ord])]),
                     levels = sprintf("%s (day %d)", TPS, DAYS[TPS])),
  condition = factor(unname(LAB[as.character(meta$condition[ord])]),
                     levels = unname(LAB[ARMS])),
  row.names = meta$sample[ord])

# Condition colours are the paper's palette. Time is an ordinal variable and
# gets a neutral light-to-dark ramp, chosen so that it cannot be confused with
# any treatment colour.
ann_col <- list(
  condition = setNames(unname(COL[ARMS]), unname(LAB[ARMS])),
  timepoint = setNames(c("#E8E8E8", "#9E9E9E", "#4D4D4D"),
                       sprintf("%s (day %d)", TPS, DAYS[TPS])))

# Diverging scale matching Figure 4, symmetric about zero.
# --- pattern membership, as a row annotation ------------------------------
# Ties this figure to the pattern trajectories: the means are shown there,
# every gene behind them here. Optional - without the file the heatmap is
# drawn exactly as before.
# ROW_ORDER "pattern" groups the rows by pattern, so each block is contiguous
# and can be read against the trajectory panels. "cluster" restores the
# dendrogram, which instead shows whether the clustering agrees with the
# pattern assignment.
ROW_ORDER <- "pattern"          # "pattern" | "cluster"

PAT_FILE <- Filter(file.exists, c(
  file.path(CSVD, "pattern_membership.csv"),
  file.path(CSVD, "Patterns", "pattern_membership.csv")))[1]
if (is.na(PAT_FILE)) {
  .roots <- Filter(dir.exists, unique(c(CSVD, dirname(CSVD), getwd(),
                                        file.path(getwd(), "analysis"))))
  .f <- unique(unlist(lapply(.roots, function(r)
    tryCatch(list.files(r, pattern = "^pattern_membership\\.csv$",
                        recursive = TRUE, full.names = TRUE),
             error = function(e) character(0)))))
  if (length(.f)) PAT_FILE <- .f[1]
}

ann_row <- NULL
if (!is.na(PAT_FILE)) {
  message("pattern membership: ", PAT_FILE)
  pm <- read.csv(PAT_FILE, stringsAsFactors = FALSE)
  if (!all(c("gene_id", "pattern") %in% names(pm))) {
    message("  (no gene_id/pattern columns - skipping the pattern annotation)")
  } else {
    pat <- pm$pattern[match(rownames(z), pm$gene_id)]
    lev <- sort(unique(pat[!is.na(pat)]))
    message(sprintf("  %d of %d genes assigned to %d patterns",
                    sum(!is.na(pat)), length(pat), length(lev)))
    if (ROW_ORDER == "pattern") {
      # unassigned genes last, so the labelled blocks stay together
      o <- order(factor(pat, levels = lev), na.last = TRUE)
      z   <- z[o, , drop = FALSE]
      pat <- pat[o]
    }
    ann_row <- data.frame(pattern = factor(ifelse(is.na(pat), "unassigned", pat),
                                           levels = c(lev, "unassigned")),
                          row.names = rownames(z))
    # Ten distinguishable hues, none of them a treatment colour.
    .pp <- c("#4C72B0", "#DD8452", "#55A868", "#C44E52", "#8172B3",
             "#937860", "#DA8BC3", "#CCB974", "#64B5CD", "#B07AA1",
             "#9C755F", "#BAB0AC")
    ann_row_col <- setNames(c(.pp[seq_along(lev)], "#F0F0F0"),
                            c(lev, "unassigned"))
  }
}

brk <- seq(-Z_LIMIT, Z_LIMIT, length.out = 101)
pal <- colorRampPalette(c("#2166AC", "white", "#B2182B"))(length(brk) - 1)

if (!requireNamespace("pheatmap", quietly = TRUE))
  stop("pheatmap is required for the heatmap: install.packages('pheatmap')",
       call. = FALSE)

# On a headless node the default png device needs X11 and fails. Use cairo
# when R was built with it, and if no raster device is available write the PDF
# only rather than stopping - the PDF is the figure that goes in the paper.
open_dev <- function(f, ext) {
  if (ext == "pdf") {
    grDevices::pdf(f, width = 8.2, height = 9.6)
    return(TRUE)
  }
  type <- if (isTRUE(capabilities("cairo"))) "cairo" else
          if (isTRUE(capabilities("aqua"))) "quartz" else NA
  if (is.na(type)) {
    message("  no raster device available (headless, no cairo) - skipping PNG")
    return(FALSE)
  }
  ok <- tryCatch({
    grDevices::png(f, width = 8.2, height = 9.6, units = "in", res = 330,
                   type = type)
    TRUE
  }, error = function(e) {
    message("  PNG device failed (", conditionMessage(e), ") - skipping PNG")
    FALSE
  })
  ok
}

for (ext in c("pdf", "png")) {
  f <- file.path(FIGD, paste0("FigS_heatmap_all_contrasts.", ext))
  if (!open_dev(f, ext)) next
  pheatmap::pheatmap(
    z,
    color             = pal,
    breaks            = brk,
    cluster_rows      = is.null(ann_row) || ROW_ORDER != "pattern",
    cluster_cols      = FALSE,
    clustering_distance_rows = "correlation",
    clustering_method = "average",
    show_rownames     = FALSE,
    show_colnames     = TRUE,
    fontsize_col      = 6,
    treeheight_row    = if (is.null(ann_row) || ROW_ORDER != "pattern") 22 else 0,
    annotation_col    = ann,
    annotation_row    = ann_row,
    annotation_colors = if (is.null(ann_row)) ann_col
                        else c(ann_col, list(pattern = ann_row_col)),
    annotation_names_col = TRUE,
    border_color      = NA,
    main              = sprintf("Genes significant in any main contrast (n = %d)",
                                nrow(z)),
    fontsize          = 8,
    silent            = FALSE)
  grDevices::dev.off()
  message("  wrote FigS_heatmap_all_contrasts.", ext)
}
