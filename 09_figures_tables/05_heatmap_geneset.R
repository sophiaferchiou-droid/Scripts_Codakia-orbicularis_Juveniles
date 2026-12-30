# ===========================================================================
# Per-sample heatmap of a named gene set (default: the ubiquitin / autophagy
# genes), as row z-scores of the VST counts.
#
# Figure 4 shows the same kind of thing as group means; this shows every
# library, so replicate-level consistency is visible. Colours, treatment names
# and the gene labelling rule are the same as Figures 1-5.
#
#   CODAKIA_FIGDIR=analysis/30_figures Rscript scripts/05_heatmap_geneset.R
# ===========================================================================
if (!exists("COL")) {
  .a   <- commandArgs(trailingOnly = FALSE)
  .f   <- sub("^--file=", "", .a[grep("^--file=", .a)])
  .here <- if (length(.f)) dirname(normalizePath(.f, mustWork = FALSE)) else getwd()
  .try <- character(0)
  .env <- Sys.getenv("CODAKIA_SETUP", "")
  if (nzchar(.env)) .try <- c(.try, .env)
  .roots <- unique(c(.here, getwd()))
  for (.r in .roots) {
    .p <- .r
    for (.up in 0:4) {
      .try <- c(.try, file.path(.p, c("00_setup.R", "R/00_setup.R",
                                      "reproduce/R/00_setup.R")))
      .p <- dirname(.p); if (.p == dirname(.p)) break
    }
  }
  .setup <- Filter(file.exists, unique(.try))[1]
  if (is.na(.setup)) {
    .subs <- unlist(lapply(unique(c(.roots, dirname(.roots))), function(d)
      tryCatch(list.dirs(d, recursive = FALSE, full.names = TRUE),
               error = function(e) character(0))))
    .hit <- Filter(file.exists, file.path(.subs, "00_setup.R"))
    if (length(.hit)) .setup <- .hit[1]
  }
  if (is.na(.setup))
    stop("Could not find 00_setup.R. Point at it with\n",
         "    CODAKIA_SETUP=/path/to/00_setup.R Rscript ...", call. = FALSE)
  message("setup: ", .setup)
  source(.setup)
}
if (nzchar(Sys.getenv("CODAKIA_FIGDIR"))) FIGD <- Sys.getenv("CODAKIA_FIGDIR")
dir.create(FIGD, recursive = TRUE, showWarnings = FALSE)
FIGD <- normalizePath(FIGD)
message("figures -> ", FIGD)

# --- what to plot ----------------------------------------------------------
# Genes are selected by matching this against the InterProScan description,
# exactly as Figure 4's modules are defined. Edit it to draw a different set.
GENE_RX  <- paste0("E3 ubiquitin|RING finger E3|RBR family|",
                   "Ubiquitin-conjugating|Ubiquitin-like|",
                   "RING/FYVE/PHD|[Aa]utophagy")
SET_NAME <- "ubiquitin"            # used in the output file name
TITLE    <- "Ubiquitin pathway and autophagy genes"
EVAL_MAX <- 1e-10                  # Swiss-Prot name used only below this
Z_LIMIT  <- 3                      # colour scale saturates here

CODE <- c(U = "Untreated", CC = "CrudeSed", E = "EnrichCod", S = "Sedimenticola")
SAMPLE_RX <- sprintf("^(%s)[0-9]+T[0-9]+$", paste(names(CODE), collapse = "|"))

# --- VST matrix ------------------------------------------------------------
read_vst <- function(path) {
  if (grepl("\\.rds$", path, ignore.case = TRUE)) {
    x <- readRDS(path)
    if (!is.matrix(x) && !is.data.frame(x)) {
      if (!requireNamespace("SummarizedExperiment", quietly = TRUE))
        stop("Reading ", basename(path), " needs SummarizedExperiment.",
             call. = FALSE)
      x <- SummarizedExperiment::assay(x)
    }
    as.matrix(x)
  } else as.matrix(read.csv(path, row.names = 1, check.names = FALSE))
}
vst_colnames <- function(p) tryCatch({
  if (grepl("\\.rds$", p, ignore.case = TRUE)) colnames(read_vst(p))
  else names(read.csv(p, nrows = 1, check.names = FALSE))[-1]
}, error = function(e) character(0))
looks_like_vst <- function(p) {
  cols <- vst_colnames(p)
  length(cols) >= 4 && sum(grepl(SAMPLE_RX, cols)) >= max(4, 0.8 * length(cols))
}

if (!exists("VST_FILE") || !nzchar(VST_FILE) || !file.exists(VST_FILE)) {
  .cand <- file.path(CSVD, c("host_vsd_main.rds", "vst_matrix.csv", "vst_host.csv"))
  .hit  <- Filter(looks_like_vst, Filter(file.exists, .cand))[1]
  if (is.na(.hit)) {
    .roots <- Filter(dir.exists, unique(c(CSVD, dirname(CSVD), getwd(),
                                          file.path(getwd(), "analysis"))))
    .found <- unique(unlist(lapply(.roots, function(r)
      tryCatch(list.files(r, pattern = "(?i)(^|[._-])(vst|rlog|vsd)([._-]|$)",
                          recursive = TRUE, full.names = TRUE),
               error = function(e) character(0)))))
    .ok <- Filter(looks_like_vst, .found)
    if (length(.ok)) .hit <- .ok[1]
  }
  if (is.na(.hit))
    stop("No per-sample VST matrix found. Set VST_FILE near the top of this ",
         "script, e.g. analysis/09_deseq2_main/host_vsd_main.rds", call. = FALSE)
  VST_FILE <- .hit
}
message("VST matrix: ", VST_FILE)
vst <- read_vst(VST_FILE); storage.mode(vst) <- "double"

meta <- local({
  ids  <- colnames(vst)
  tp   <- toupper(sub("^.*?(T[0-9]+)$", "\\1", ids))
  cond <- unname(CODE[sub("^([A-Za-z]+).*$", "\\1", ids)])
  if (any(is.na(cond) | !tp %in% TPS))
    stop("Could not parse sample names: ",
         paste(ids[is.na(cond) | !tp %in% TPS], collapse = ", "), call. = FALSE)
  data.frame(sample = ids, condition = arm_factor(cond), timepoint = tp_factor(tp),
             stringsAsFactors = FALSE)
})

# --- annotation ------------------------------------------------------------
ANN_FILE <- file.path(CSVD, "gene_annotation_master.tsv")
if (!file.exists(ANN_FILE)) {
  .a <- Filter(file.exists, file.path(
    Filter(dir.exists, unique(c(CSVD, dirname(CSVD), getwd(),
                                file.path(getwd(), "analysis")))),
    "gene_annotation_master.tsv"))
  if (!length(.a))
    .a <- unlist(lapply(Filter(dir.exists, c(getwd(), file.path(getwd(), "analysis"))),
      function(r) tryCatch(list.files(r, pattern = "^gene_annotation_master\\.tsv$",
                                      recursive = TRUE, full.names = TRUE),
                           error = function(e) character(0))))
  if (length(.a)) ANN_FILE <- .a[1]
}
if (!file.exists(ANN_FILE))
  stop("gene_annotation_master.tsv not found - it carries both the InterPro ",
       "descriptions used to select genes and the Swiss-Prot names used to ",
       "label them.", call. = FALSE)
message("annotation: ", ANN_FILE)
ann <- read.delim(ANN_FILE, stringsAsFactors = FALSE, quote = "",
                  na.strings = c("", "NA"))

# --- select and label ------------------------------------------------------
sel <- ann[!is.na(ann$interpro_desc) & grepl(GENE_RX, ann$interpro_desc), ]
sel <- sel[sel$gene_id %in% rownames(vst), ]

# Restrict to genes that actually respond. Without this the set is every
# annotated ubiquitin gene in the genome - over a hundred rows, most of them
# flat - rather than the ones the experiment says something about.
RESTRICT_TO_DE <- TRUE
ALPHA          <- 0.05
MAIN_RX <- "^(CrudeSed|EnrichCod|Sedimenticola)_vs_Untreated_T[0-9]+(\\.annotated)?\\.csv$"

if (RESTRICT_TO_DE) {
  .roots <- Filter(dir.exists, unique(c(CSVD, dirname(CSVD), getwd(),
                                        file.path(getwd(), "analysis"))))
  fs <- unique(unlist(lapply(.roots, function(r)
    tryCatch(list.files(r, pattern = MAIN_RX, recursive = TRUE,
                        full.names = TRUE),
             error = function(e) character(0)))))
  fs <- fs[!duplicated(sub("\\.annotated\\.csv$", ".csv", basename(fs)))]
  if (!length(fs))
    stop("RESTRICT_TO_DE is TRUE but no treatment-vs-untreated contrast ",
         "tables were found under ", paste(.roots, collapse = ", "),
         ".\n  Set RESTRICT_TO_DE <- FALSE to plot every matching gene.",
         call. = FALSE)
  de <- unique(unlist(lapply(fs, function(f) {
    d <- read.csv(f, stringsAsFactors = FALSE)
    if (!all(c("gene_id", "padj") %in% names(d))) return(character(0))
    d$gene_id[!is.na(d$padj) & d$padj < ALPHA]
  })))
  message(sprintf("significant in any of %d main contrasts: %d genes",
                  length(fs), length(de)))
  sel <- sel[sel$gene_id %in% de, ]
}

if (!nrow(sel))
  stop("No genes matched GENE_RX", if (RESTRICT_TO_DE) " and were significant",
       " while also being present in the VST matrix.", call. = FALSE)

# Verbatim labels, never truncated: the Swiss-Prot description where the hit
# is strong, otherwise the InterProScan entry name.
ev  <- suppressWarnings(as.numeric(sel$sprot_evalue))
lab <- ifelse(!is.na(sel$sprot_desc) & nzchar(sel$sprot_desc) &
                !is.na(ev) & ev <= EVAL_MAX, sel$sprot_desc, sel$interpro_desc)
sel$row_label <- sprintf("%s  %s", sel$gene_id, lab)
message(sprintf("%d genes selected; %d labelled from Swiss-Prot",
                nrow(sel), sum(lab == sel$sprot_desc, na.rm = TRUE)))

m   <- vst[sel$gene_id, , drop = FALSE]
keep <- apply(m, 1, sd) > 0
m   <- m[keep, , drop = FALSE]
sel <- sel[keep, ]
rownames(m) <- sel$row_label

z <- t(scale(t(m)))
n_clip <- sum(abs(z) > Z_LIMIT)
z[z >  Z_LIMIT] <-  Z_LIMIT
z[z < -Z_LIMIT] <- -Z_LIMIT
if (n_clip) message(sprintf("  %d of %d cells (%.2f%%) clipped to +/-%g",
                            n_clip, length(z), 100 * n_clip / length(z), Z_LIMIT))

# --- columns, annotation, colours -----------------------------------------
ord <- order(meta$condition, meta$timepoint, meta$sample)
z   <- z[, ord, drop = FALSE]
ann_df <- data.frame(
  timepoint = factor(sprintf("%s (day %d)", meta$timepoint[ord],
                             DAYS[as.character(meta$timepoint[ord])]),
                     levels = sprintf("%s (day %d)", TPS, DAYS[TPS])),
  condition = factor(unname(LAB[as.character(meta$condition[ord])]),
                     levels = unname(LAB[ARMS])),
  row.names = meta$sample[ord])
ann_col <- list(
  condition = setNames(unname(COL[ARMS]), unname(LAB[ARMS])),
  timepoint = setNames(c("#E8E8E8", "#9E9E9E", "#4D4D4D"),
                       sprintf("%s (day %d)", TPS, DAYS[TPS])))

brk <- seq(-Z_LIMIT, Z_LIMIT, length.out = 101)
pal <- colorRampPalette(c("#2166AC", "white", "#B2182B"))(length(brk) - 1)

if (!requireNamespace("pheatmap", quietly = TRUE))
  stop("pheatmap is required: install.packages('pheatmap')", call. = FALSE)

# Width grows with the longest label so nothing is cut off.
W <- 5.2 + 0.055 * max(nchar(rownames(z)))
H <- max(3.2, 0.26 * nrow(z) + 1.6)

open_dev <- function(f, ext) {
  if (ext == "pdf") { grDevices::pdf(f, width = W, height = H); return(TRUE) }
  type <- if (isTRUE(capabilities("cairo"))) "cairo" else
          if (isTRUE(capabilities("aqua"))) "quartz" else NA
  if (is.na(type)) { message("  no raster device - skipping PNG"); return(FALSE) }
  tryCatch({ grDevices::png(f, width = W, height = H, units = "in",
                            res = 330, type = type); TRUE },
           error = function(e) { message("  PNG failed - skipping"); FALSE })
}

for (ext in c("pdf", "png")) {
  f <- file.path(FIGD, sprintf("FigS_heatmap_%s.%s", SET_NAME, ext))
  if (!open_dev(f, ext)) next
  pheatmap::pheatmap(
    z, color = pal, breaks = brk,
    cluster_rows = TRUE, cluster_cols = FALSE,
    clustering_distance_rows = "correlation", clustering_method = "average",
    show_rownames = TRUE, show_colnames = TRUE,
    fontsize_row = 7, fontsize_col = 6, treeheight_row = 24,
    annotation_col = ann_df, annotation_colors = ann_col,
    border_color = NA, main = sprintf("%s (n = %d)", TITLE, nrow(z)),
    fontsize = 8)
  grDevices::dev.off()
  message("  wrote FigS_heatmap_", SET_NAME, ".", ext)
}
