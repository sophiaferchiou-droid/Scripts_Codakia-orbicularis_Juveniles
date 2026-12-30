# ===========================================================================
# DESeq2 for the Codakia colonisation time course.
#
# DESIGN
#   Four main arms  x  three timepoints, n=3 (n=2 for CrudeSed T3):
#     CrudeSed  Crude Sediment Change
#     EnrichCod Enrichment Codakia
#     Sedimenticola
#     Untreated control
#   Plus, analysed SEPARATELY:
#     Infection  RRT1.1-1.3 (T1) + NRR1-3 (NA)   - different library chemistry
#     PosCtrl1/2 PLR, PRR                        - n=1 each, QC only
#
# WHY ~group AND NOT ~condition + timepoint
#   group = condition_timepoint, with each treatment contrasted against
#   Untreated WITHIN its timepoint. An additive model would assume parallel
#   time trends across arms - which is precisely the assumption the experiment
#   is testing, so it cannot be built into the model.
#
# WHY THE INFECTION ARM IS SEPARATE
#   Four independent metrics separate those samples from the main arms:
#     rRNA fraction   0.0-0.6%  vs 2.2-2.7%
#     unique mapping  73.9%     vs 58.9-61.8%
#     multi-mapping   6.6-9.5%  vs 3.3-6.2%
#     symbiont load   55k-201k  vs 8-6,956 reads
#   Library chemistry is confounded with experimental group, so any
#   main-arm-vs-Infection difference is uninterpretable.
#
# WHY THE SYMBIONT MATRIX IS NOT TESTED
#   endolucinida yields tens to hundreds of fragments per sample in the
#   treated arms - under one per gene. DESeq2 would estimate dispersions from
#   noise. It is reported as an abundance readout instead.
#
# WHY GROUP-SIZE PREFILTERING
#   A global rowSums filter structurally removes genes that are OFF in one
#   condition and ON in another - exactly the on/off responses this design
#   exists to find. We require >=10 counts in at least as many samples as the
#   smallest group.
# ===========================================================================

suppressPackageStartupMessages({
  library(DESeq2); library(ggplot2); library(pheatmap); library(ashr)
})

WORK   <- "/lisc/data/scratch/dome/petersen/ferchiou/Codakia_Transcriptomics"
COUNTS <- file.path(WORK, "analysis/07_counts")
OUTDIR <- file.path(WORK, "analysis/09_deseq2")
META   <- file.path(WORK, "metadata/samples.tsv")
dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)

ORGANISMS <- c("host", "endoluc")
TEST_ORG  <- "host"      # only this one gets differential expression
ALPHA <- 0.05
LFC   <- 1

meta <- read.delim(META, stringsAsFactors = FALSE)
rownames(meta) <- meta$sample_id
message("metadata: ", nrow(meta), " samples")

# ---------------------------------------------------------------------------
read_fc <- function(org) {
  f <- file.path(COUNTS, paste0(org, ".counts.txt"))
  if (!file.exists(f)) { message("  no counts for ", org); return(NULL) }
  x <- read.delim(f, comment.char = "#", check.names = FALSE)
  rownames(x) <- x$Geneid
  x <- as.matrix(x[, -(1:6), drop = FALSE])
  colnames(x) <- sub("\\..*$", "", basename(colnames(x)))
  x
}

# ---------------------------------------------------------------------------
# Abundance report - the right output for a matrix too shallow to test
# ---------------------------------------------------------------------------
report_abundance <- function(org, cts) {
  keep <- intersect(colnames(cts), rownames(meta))
  md <- meta[keep, ]
  tot <- colSums(cts[, keep, drop = FALSE])
  det <- colSums(cts[, keep, drop = FALSE] > 0)
  df <- data.frame(sample_id = keep, condition = md$condition,
                   timepoint = md$timepoint, assigned = tot[keep],
                   genes_detected = det[keep], row.names = NULL)
  df <- df[order(df$condition, df$timepoint), ]
  write.csv(df, file.path(OUTDIR, paste0(org, "_abundance.csv")), row.names = FALSE)

  message("\n=== ", org, ": abundance (not tested) ===")
  agg <- aggregate(assigned ~ condition + timepoint, df, function(v) round(mean(v)))
  print(agg[order(agg$condition, agg$timepoint), ], row.names = FALSE)
  invisible(df)
}

# ---------------------------------------------------------------------------
# Differential expression
# ---------------------------------------------------------------------------
run_de <- function(org, cts) {
  keep <- intersect(colnames(cts), rownames(meta))
  cts <- cts[, keep, drop = FALSE]
  md  <- meta[keep, ]
  message("\n=== ", org, ": ", nrow(cts), " features x ", ncol(cts), " samples ===")

  # QC-only and separately-analysed samples out of the main model
  is_ctrl <- md$condition %in% c("PosCtrl1", "PosCtrl2")
  is_inf  <- md$condition == "Infection"
  message("  excluded (n=1 controls): ", paste(md$sample_id[is_ctrl], collapse = ", "))
  message("  analysed separately (Infection): ", paste(md$sample_id[is_inf], collapse = ", "))

  main <- md[!is_ctrl & !is_inf, ]
  main$group <- factor(paste(main$condition, main$timepoint, sep = "_"))
  cm <- cts[, main$sample_id, drop = FALSE]

  message("  main model: ", nrow(main), " samples, ", nlevels(main$group), " groups")
  print(table(main$condition, main$timepoint))

  dds <- DESeqDataSetFromMatrix(cm, main, ~ group)

  smallest <- min(table(main$group))
  keepg <- rowSums(counts(dds) >= 10) >= smallest
  message("  prefilter: ", sum(keepg), "/", nrow(dds),
          " kept (>=10 counts in >= ", smallest, " samples)")
  dds <- dds[keepg, ]

  dds <- DESeq(dds)
  saveRDS(dds, file.path(OUTDIR, paste0(org, "_dds.rds")))

  # --- normalised counts, for anyone who wants the matrix ------------------
  write.csv(counts(dds, normalized = TRUE),
            file.path(OUTDIR, paste0(org, "_normalized_counts.csv")))

  # --- QC ------------------------------------------------------------------
  vsd <- vst(dds, blind = TRUE)
  p <- plotPCA(vsd, intgroup = c("condition", "timepoint")) +
       ggtitle(paste0(org, " - VST PCA")) + theme_bw()
  ggsave(file.path(OUTDIR, paste0(org, "_PCA.pdf")), p, width = 7.5, height = 5.5)

  d <- as.matrix(dist(t(assay(vsd))))
  ann <- main[, c("condition", "timepoint")]
  pdf(file.path(OUTDIR, paste0(org, "_sample_distances.pdf")), width = 10, height = 9)
  pheatmap(d, annotation_col = ann, annotation_row = ann,
           main = paste0(org, " - VST sample distances"))
  dev.off()

  pdf(file.path(OUTDIR, paste0(org, "_dispersion.pdf")), width = 7, height = 6)
  plotDispEsts(dds, main = paste0(org, " - dispersion"))
  dev.off()

  # --- contrasts: each treatment vs Untreated, within timepoint ------------
  summ <- list()
  for (tp in sort(unique(main$timepoint))) {
    ref <- paste0("Untreated_", tp)
    if (!(ref %in% levels(main$group))) next
    for (cond in setdiff(sort(unique(main$condition)), "Untreated")) {
      grp <- paste0(cond, "_", tp)
      if (!(grp %in% levels(main$group))) next
      r <- results(dds, contrast = c("group", grp, ref), alpha = ALPHA)
      r <- lfcShrink(dds, contrast = c("group", grp, ref), res = r, type = "ashr")
      nm <- paste0(cond, "_vs_Untreated_", tp)
      write.csv(as.data.frame(r[order(r$padj), ]),
                file.path(OUTDIR, paste0(org, "_", nm, ".csv")))
      up   <- sum(!is.na(r$padj) & r$padj < ALPHA & r$log2FoldChange >  LFC)
      down <- sum(!is.na(r$padj) & r$padj < ALPHA & r$log2FoldChange < -LFC)
      message(sprintf("  %-34s up %5d  down %5d", nm, up, down))
      summ[[nm]] <- c(up = up, down = down)
    }
  }

  # --- time within each arm: T3 vs T1 --------------------------------------
  for (cond in sort(unique(main$condition))) {
    a <- paste0(cond, "_T3"); b <- paste0(cond, "_T1")
    if (!all(c(a, b) %in% levels(main$group))) next
    r <- results(dds, contrast = c("group", a, b), alpha = ALPHA)
    r <- lfcShrink(dds, contrast = c("group", a, b), res = r, type = "ashr")
    nm <- paste0(cond, "_T3_vs_T1")
    write.csv(as.data.frame(r[order(r$padj), ]),
              file.path(OUTDIR, paste0(org, "_", nm, ".csv")))
    up   <- sum(!is.na(r$padj) & r$padj < ALPHA & r$log2FoldChange >  LFC)
    down <- sum(!is.na(r$padj) & r$padj < ALPHA & r$log2FoldChange < -LFC)
    message(sprintf("  %-34s up %5d  down %5d", nm, up, down))
    summ[[nm]] <- c(up = up, down = down)
  }

  s <- do.call(rbind, summ)
  write.csv(data.frame(contrast = rownames(s), s),
            file.path(OUTDIR, paste0(org, "_DE_summary.csv")), row.names = FALSE)

  # --- Infection arm, separate model ---------------------------------------
  # RRT1.x (T1) vs NRR (NA). Same library chemistry within the arm, so the
  # contrast is valid here even though it cannot be compared to the main arms.
  inf <- md[is_inf, ]
  if (nrow(inf) >= 4 && length(unique(inf$timepoint)) >= 2) {
    message("\n  --- Infection arm (separate model) ---")
    inf$grp <- factor(ifelse(is.na(inf$timepoint) | inf$timepoint == "NA",
                             "NRR", "RRT"))
    if (nlevels(inf$grp) == 2 && min(table(inf$grp)) >= 2) {
      ci <- cts[, inf$sample_id, drop = FALSE]
      di <- DESeqDataSetFromMatrix(ci, inf, ~ grp)
      di <- di[rowSums(counts(di) >= 10) >= min(table(inf$grp)), ]
      di <- DESeq(di)
      ri <- results(di, contrast = c("grp", "RRT", "NRR"), alpha = ALPHA)
      ri <- lfcShrink(di, contrast = c("grp", "RRT", "NRR"), res = ri, type = "ashr")
      write.csv(as.data.frame(ri[order(ri$padj), ]),
                file.path(OUTDIR, paste0(org, "_Infection_RRT_vs_NRR.csv")))
      message(sprintf("  %-34s sig %5d",  "Infection_RRT_vs_NRR",
              sum(!is.na(ri$padj) & ri$padj < ALPHA & abs(ri$log2FoldChange) > LFC)))
      saveRDS(di, file.path(OUTDIR, paste0(org, "_dds_infection.rds")))
    } else {
      message("  groups too small - skipped")
    }
  }
  invisible(dds)
}

# ===========================================================================
for (org in ORGANISMS) {
  cts <- read_fc(org)
  if (is.null(cts)) next
  if (org == TEST_ORG) {
    run_de(org, cts)
  } else {
    report_abundance(org, cts)
    message("  (", org, " not tested: too few fragments per gene for DE)")
  }
}

message("\nOutputs -> ", OUTDIR)
sink(file.path(OUTDIR, "sessionInfo.txt")); print(sessionInfo()); sink()
