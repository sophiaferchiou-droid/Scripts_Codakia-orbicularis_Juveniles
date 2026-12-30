# ===========================================================================
# Additional contrasts on an existing DESeq2 object, plus annotation.
#
# Run AFTER deseq2_main_arms.R - it reuses host_dds_main.rds rather than
# refitting.
#
#   module load R/4.5.2-gfbf-2025b
#   Rscript scripts/deseq2_contrasts_extra.R
#
# THREE KINDS OF CONTRAST, and they answer different questions:
#
# 1. WITHIN-TIMEPOINT (already in the main script)
#      CrudeSed_T3 vs Untreated_T3
#    Treatment effect at a matched timepoint. Time is held constant, so a
#    difference is attributable to treatment. This is the cleanest comparison.
#
# 2. CROSS-TIMEPOINT (requested)
#      CrudeSed_T3 vs Untreated_T1
#    CONFOUNDED: mixes treatment with 6 days of aquarium acclimation.
#    Untreated_T3_vs_T1 alone gives ~39 DE genes, so a hit here can be either
#    cause. Produced because it was asked for, but interpret with care.
#
# 3. INTERACTION / difference-in-differences (recommended instead of 2)
#      (CrudeSed_T3 - CrudeSed_T1) - (Untreated_T3 - Untreated_T1)
#    Genes whose CHANGE OVER TIME differs between treatment and control.
#    This is the statistically correct way to ask "did the treatment alter
#    the time course", because the acclimation component cancels.
# ===========================================================================

suppressPackageStartupMessages({ library(DESeq2) })

WORK   <- "/lisc/data/scratch/dome/petersen/ferchiou/Codakia_Transcriptomics"
INDIR  <- file.path(WORK, "analysis/09_deseq2_main")
OUTDIR <- file.path(WORK, "analysis/09_deseq2_extra")
ANNOT  <- file.path(WORK, "metadata/gene_best_annotation.tsv")
dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)

ALPHA <- 0.05
LFC   <- 1
SHRINK <- if (requireNamespace("ashr", quietly = TRUE)) "ashr" else "normal"

dds <- readRDS(file.path(INDIR, "host_dds_main.rds"))
lv  <- levels(colData(dds)$group)
message("groups: ", paste(lv, collapse = ", "))

ann <- NULL
if (file.exists(ANNOT)) {
  ann <- read.delim(ANNOT, stringsAsFactors = FALSE)
  message("annotation: ", nrow(ann), " genes")
}

annotate <- function(res) {
  d <- as.data.frame(res)
  d$gene_id <- rownames(d)
  if (!is.null(ann)) d <- merge(d, ann, by = "gene_id", all.x = TRUE)
  d[order(d$padj), ]
}

summ <- list()

# --- helper for a simple pairwise group contrast ----------------------------
pair <- function(a, b, nm) {
  if (!all(c(a, b) %in% lv)) { message("  skip ", nm); return(invisible(NULL)) }
  r <- results(dds, contrast = c("group", a, b), alpha = ALPHA)
  r <- lfcShrink(dds, contrast = c("group", a, b), res = r, type = SHRINK)
  write.csv(annotate(r), file.path(OUTDIR, paste0(nm, ".csv")), row.names = FALSE)
  up   <- sum(!is.na(r$padj) & r$padj < ALPHA & r$log2FoldChange >  LFC)
  down <- sum(!is.na(r$padj) & r$padj < ALPHA & r$log2FoldChange < -LFC)
  message(sprintf("  %-44s up %5d  down %5d", nm, up, down))
  summ[[nm]] <<- c(up = up, down = down)
}

# --- helper for a difference-in-differences contrast ------------------------
# Built as a numeric vector over resultsNames(dds): +1 for the two "treated"
# terms, -1 for the two reference terms. With ~group and no intercept term
# per level, this is equivalent to (a1-a0) - (b1-b0).
did <- function(a1, a0, b1, b0, nm) {
  if (!all(c(a1, a0, b1, b0) %in% lv)) { message("  skip ", nm); return(invisible(NULL)) }
  rn <- resultsNames(dds)
  v  <- numeric(length(rn)); names(v) <- rn
  # expanded model matrix: terms are named group<Level>, plus an Intercept
  add <- function(g, w) { k <- paste0("group", g); if (k %in% rn) v[k] <<- v[k] + w
                          else stop("term not found: ", k) }
  add(a1,  1); add(a0, -1); add(b1, -1); add(b0,  1)

  r <- results(dds, contrast = v, alpha = ALPHA)
  # no lfcShrink: shrinkage on an arbitrary numeric contrast is not supported
  # for this parameterisation, and the unshrunk LFC is what we test anyway
  write.csv(annotate(r), file.path(OUTDIR, paste0(nm, ".csv")), row.names = FALSE)
  sig <- sum(!is.na(r$padj) & r$padj < ALPHA & abs(r$log2FoldChange) > LFC)
  message(sprintf("  %-44s sig %5d", nm, sig))
  summ[[nm]] <<- c(up = NA, down = sig)
}

TREATS <- c("CrudeSed", "EnrichCod", "Sedimenticola")

message("\n--- cross-timepoint vs Untreated_T1 (CONFOUNDED with time) ---")
for (tr in TREATS) for (tp in c("T1","T2","T3"))
  pair(paste0(tr, "_", tp), "Untreated_T1",
       paste0("XT_", tr, "_", tp, "_vs_Untreated_T1"))

message("\n--- all treatment timepoints vs each Untreated timepoint ---")
for (tr in TREATS) for (a in c("T1","T2","T3")) for (b in c("T2","T3"))
  pair(paste0(tr, "_", a), paste0("Untreated_", b),
       paste0("XT_", tr, "_", a, "_vs_Untreated_", b))

message("\n--- interaction: treatment-specific time response ---")
for (tr in TREATS) {
  did(paste0(tr,"_T2"), paste0(tr,"_T1"), "Untreated_T2", "Untreated_T1",
      paste0("INT_", tr, "_T2vsT1_vs_Untreated"))
  did(paste0(tr,"_T3"), paste0(tr,"_T1"), "Untreated_T3", "Untreated_T1",
      paste0("INT_", tr, "_T3vsT1_vs_Untreated"))
}

s <- do.call(rbind, summ)
write.csv(data.frame(contrast = rownames(s), s),
          file.path(OUTDIR, "extra_DE_summary.csv"), row.names = FALSE)
message("\nOutputs -> ", OUTDIR)
message("\nNOTE: XT_* contrasts mix treatment with acclimation. Prefer the")
message("INT_* interaction contrasts, or the within-timepoint contrasts in")
message("09_deseq2_main, for anything you intend to interpret.")
