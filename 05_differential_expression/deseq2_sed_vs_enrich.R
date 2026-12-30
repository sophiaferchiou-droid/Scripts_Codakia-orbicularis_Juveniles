# ===========================================================================
# DIRECT PAIRWISE CONTRASTS:  Sedimenticola  vs  Codakia enrichment
#
# Run AFTER deseq2_main_arms.R - it reuses host_dds_main.rds, so the model,
# the prefiltering and the dispersion estimates are identical to everything
# else in the report. Nothing is refitted.
#
#   module load R/4.5.2-gfbf-2025b
#   Rscript scripts/deseq2_sed_vs_enrich.R
#
# WHAT THIS ADDS, AND WHY IT IS NOT THE SAME QUESTION
# ---------------------------------------------------------------------------
# Everything in the report so far asks "treatment vs Untreated". That answers
# "did this treatment do anything". The present contrast asks a different
# question: "do the two bacterial exposures do DIFFERENT things to the host".
#
# The two are not interchangeable. A gene induced 3-fold by BOTH treatments is
# strongly DE against Untreated and NOT DE here - it is a shared response. A
# gene induced only by Sedimenticola is DE in both analyses. And a gene
# induced modestly by one and repressed modestly by the other may be DE here
# while failing against Untreated in either arm, because the direct contrast
# spans the full difference instead of half of it.
#
# At T1 the two arms shared only 8 of their 103 and 35 DE genes, so the direct
# contrast is expected to recover most of both lists. The informative output
# is therefore not the raw count but the CLASSIFICATION written to
# sed_vs_enrich_T1_classified.csv - which side each gene comes from.
#
# THREE OUTPUT BLOCKS
#   1. DIR_*  direct pairwise, within timepoint   (the requested comparison)
#   2. INT_*  interaction: does the Sed-vs-Enrich difference change over time
#   3. the T1 classification table + LFC scatter
# ===========================================================================

suppressPackageStartupMessages({ library(DESeq2); library(ggplot2) })

WORK   <- "/lisc/data/scratch/dome/petersen/ferchiou/Codakia_Transcriptomics"
INDIR  <- file.path(WORK, "analysis/09_deseq2_main")
OUTDIR <- file.path(WORK, "analysis/09_deseq2_sed_vs_enrich")
ANNOT  <- file.path(WORK, "metadata/gene_best_annotation.tsv")
dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)

ALPHA  <- 0.05
LFC    <- 1
SHRINK <- if (requireNamespace("ashr", quietly = TRUE)) "ashr" else "normal"

dds <- readRDS(file.path(INDIR, "host_dds_main.rds"))
lv  <- levels(colData(dds)$group)
message("groups in dds: ", paste(lv, collapse = ", "))

# --- resolve the actual arm labels ------------------------------------------
# The enrichment arm has been written as both "EnrichCod" and "EnrichCodakia"
# at different points. Resolve from the object rather than hardcoding, so this
# script cannot silently contrast nothing.
find_arm <- function(pattern, what) {
  hit <- unique(sub("_T[0-9]+$", "", grep(pattern, lv, value = TRUE)))
  if (length(hit) != 1)
    stop("could not uniquely resolve the ", what, " arm; matched: ",
         paste(hit, collapse = ", "))
  hit
}
SED <- find_arm("^Sedimenticola", "Sedimenticola")
ENR <- find_arm("^Enrich",        "Codakia enrichment")
UNT <- find_arm("^Untreated",     "Untreated")
message("resolved arms: ", SED, " / ", ENR, "   (control: ", UNT, ")")

TPS <- sub("^.*_", "", grep(paste0("^", SED, "_"), lv, value = TRUE))
TPS <- sort(unique(TPS))
message("timepoints: ", paste(TPS, collapse = ", "))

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

sig_of <- function(r) !is.na(r$padj) & r$padj < ALPHA & abs(r$log2FoldChange) > LFC

summ <- list()

# ---------------------------------------------------------------------------
# 1. DIRECT PAIRWISE, WITHIN TIMEPOINT
#    Positive log2FoldChange = HIGHER IN SEDIMENTICOLA than in enrichment.
# ---------------------------------------------------------------------------
pair <- function(a, b, nm) {
  if (!all(c(a, b) %in% lv)) { message("  skip ", nm); return(NULL) }
  r <- results(dds, contrast = c("group", a, b), alpha = ALPHA)
  r <- lfcShrink(dds, contrast = c("group", a, b), res = r,
                 type = SHRINK, quiet = TRUE)
  write.csv(annotate(r), file.path(OUTDIR, paste0(nm, ".csv")), row.names = FALSE)
  up   <- sum(!is.na(r$padj) & r$padj < ALPHA & r$log2FoldChange >  LFC)
  down <- sum(!is.na(r$padj) & r$padj < ALPHA & r$log2FoldChange < -LFC)
  message(sprintf("  %-42s higher_in_Sed %4d   higher_in_Enrich %4d", nm, up, down))
  summ[[nm]] <<- c(higher_in_Sed = up, higher_in_Enrich = down)
  r
}

message("\n--- 1. direct: ", SED, " vs ", ENR, ", within timepoint ---")
message("    (positive log2FC = higher in ", SED, ")")
direct <- list()
for (tp in TPS)
  direct[[tp]] <- pair(paste0(SED, "_", tp), paste0(ENR, "_", tp),
                       paste0("DIR_Sed_vs_Enrich_", tp))

# ---------------------------------------------------------------------------
# 2. INTERACTION: does the gap between the two arms change over time?
#    (Sed_Tx - Sed_T1) - (Enrich_Tx - Enrich_T1)
#    Both arms start from the same T1 baseline in this formulation, so a hit
#    means the two treatments diverge (or converge) as the experiment runs.
# ---------------------------------------------------------------------------
did <- function(a1, a0, b1, b0, nm) {
  if (!all(c(a1, a0, b1, b0) %in% lv)) { message("  skip ", nm); return(NULL) }
  rn <- resultsNames(dds)
  v  <- numeric(length(rn)); names(v) <- rn
  gn  <- function(g) paste0("group_", g, "_vs_", lv[1])
  add <- function(g, w) { k <- gn(g); if (k %in% rn) v[k] <<- v[k] + w }
  # lv[1] is the model reference; its coefficient is implicitly 0 and drops out
  add(a1, 1); add(a0, -1); add(b1, -1); add(b0, 1)

  r <- results(dds, contrast = v, alpha = ALPHA)
  # Shrink with ashr only. type="normal" refits on an EXPANDED model matrix
  # whose resultsNames has one entry per level plus an Intercept, so a numeric
  # contrast built against the standard resultsNames is rejected. ashr shrinks
  # from the standard error instead, so it accepts any contrast vector.
  if (SHRINK == "ashr") {
    r <- lfcShrink(dds, contrast = v, res = r, type = "ashr", quiet = TRUE)
  } else {
    message("    (ashr unavailable - unshrunken log2FC for ", nm, ")")
  }
  write.csv(annotate(r), file.path(OUTDIR, paste0(nm, ".csv")), row.names = FALSE)
  message(sprintf("  %-42s sig %4d", nm, sum(sig_of(r))))
  summ[[nm]] <<- c(higher_in_Sed = NA, higher_in_Enrich = sum(sig_of(r)))
  r
}

message("\n--- 2. interaction: divergence of the two arms over time ---")
for (tp in setdiff(TPS, "T1"))
  tryCatch(
    did(paste0(SED, "_", tp), paste0(SED, "_T1"),
        paste0(ENR, "_", tp), paste0(ENR, "_T1"),
        paste0("INT_SedvsEnrich_", tp, "vsT1")),
    error = function(e)
      message("  INT_SedvsEnrich_", tp, "vsT1 FAILED: ", conditionMessage(e),
              "\n  (continuing - the direct contrasts and the classification",
              " below are unaffected)"))

s <- do.call(rbind, summ)
write.csv(data.frame(contrast = rownames(s), s),
          file.path(OUTDIR, "sed_vs_enrich_summary.csv"), row.names = FALSE)

# ---------------------------------------------------------------------------
# 3. T1 CLASSIFICATION
#    The direct contrast says the arms differ. It does NOT say which arm moved.
#    Cross it with each arm's own contrast against Untreated to find out.
# ---------------------------------------------------------------------------
message("\n--- 3. classifying the T1 difference against Untreated ---")

get_vs_unt <- function(arm, tp) {
  a <- paste0(arm, "_", tp); b <- paste0(UNT, "_", tp)
  r <- results(dds, contrast = c("group", a, b), alpha = ALPHA)
  lfcShrink(dds, contrast = c("group", a, b), res = r, type = SHRINK, quiet = TRUE)
}

rd <- direct[["T1"]]
if (!is.null(rd)) {
  rs <- get_vs_unt(SED, "T1")
  re <- get_vs_unt(ENR, "T1")
  g  <- rownames(rd)

  cls <- data.frame(
    gene_id          = g,
    lfc_sed_vs_enr   = rd$log2FoldChange[match(g, rownames(rd))],
    padj_sed_vs_enr  = rd$padj         [match(g, rownames(rd))],
    lfc_sed_vs_unt   = rs$log2FoldChange[match(g, rownames(rs))],
    padj_sed_vs_unt  = rs$padj         [match(g, rownames(rs))],
    lfc_enr_vs_unt   = re$log2FoldChange[match(g, rownames(re))],
    padj_enr_vs_unt  = re$padj         [match(g, rownames(re))],
    stringsAsFactors = FALSE)

  sig <- function(p, l) !is.na(p) & p < ALPHA & abs(l) > LFC
  S <- sig(cls$padj_sed_vs_unt, cls$lfc_sed_vs_unt)
  E <- sig(cls$padj_enr_vs_unt, cls$lfc_enr_vs_unt)
  D <- sig(cls$padj_sed_vs_enr, cls$lfc_sed_vs_enr)

  cls$class <- ifelse( S & !E, "Sedimenticola-specific",
               ifelse(!S &  E, "enrichment-specific",
               ifelse( S &  E & sign(cls$lfc_sed_vs_unt) == sign(cls$lfc_enr_vs_unt),
                      "shared, same direction",
               ifelse( S &  E, "shared, opposite direction", "neither arm vs Untreated"))))
  cls$sig_direct <- D

  write.csv(cls[order(cls$padj_sed_vs_enr), ],
            file.path(OUTDIR, "sed_vs_enrich_T1_classified.csv"), row.names = FALSE)

  message("\n  all genes tested, by class (rows) x direct contrast significant (cols):")
  print(table(cls$class, ifelse(cls$sig_direct, "direct_sig", "direct_ns")))

  sub <- cls[D, ]
  message("\n  of the ", nrow(sub), " genes significant in the direct contrast:")
  print(table(sub$class))
  message("\n  'neither arm vs Untreated' = only the direct contrast finds it.")
  message("  These are genes the vs-Untreated analysis missed because each arm")
  message("  moved too little on its own, in opposite directions.")

  # --- scatter: each arm's effect against Untreated, at T1 ------------------
  pl <- cls[!is.na(cls$lfc_sed_vs_unt) & !is.na(cls$lfc_enr_vs_unt), ]
  pl$highlight <- ifelse(pl$sig_direct, pl$class, "not significant (direct)")
  lim <- max(abs(c(pl$lfc_sed_vs_unt, pl$lfc_enr_vs_unt)), na.rm = TRUE)
  p <- ggplot(pl, aes(lfc_enr_vs_unt, lfc_sed_vs_unt, colour = highlight)) +
       geom_hline(yintercept = 0, linewidth = .3, colour = "grey60") +
       geom_vline(xintercept = 0, linewidth = .3, colour = "grey60") +
       geom_abline(slope = 1, intercept = 0, linetype = 2,
                   linewidth = .3, colour = "grey40") +
       geom_point(data = subset(pl, !sig_direct), size = .7, alpha = .25,
                  colour = "grey75") +
       geom_point(data = subset(pl,  sig_direct), size = 1.6, alpha = .9) +
       scale_colour_manual(values = c(
         "Sedimenticola-specific"     = "#6A3D9A",
         "enrichment-specific"        = "#E68A2E",
         "shared, same direction"     = "#1F78B4",
         "shared, opposite direction" = "#E31A1C",
         "neither arm vs Untreated"   = "#33A02C",
         "not significant (direct)"   = "grey75"), name = NULL) +
       coord_equal(xlim = c(-lim, lim), ylim = c(-lim, lim)) +
       labs(x = paste0("log2FC  ", ENR, " vs Untreated  (T1)"),
            y = paste0("log2FC  ", SED, " vs Untreated  (T1)"),
            title = "T1: where the two bacterial exposures differ",
            subtitle = paste0("coloured = significant in the direct ", SED,
                              " vs ", ENR, " contrast; dashed line = equal response")) +
       theme_bw() + theme(legend.position = "bottom")
  ggsave(file.path(OUTDIR, "sed_vs_enrich_T1_scatter.pdf"), p,
         width = 8, height = 8.8)
}

message("\nOutputs -> ", OUTDIR)
message("\nREADING THIS: a gene that is NOT significant here is not a gene")
message("without a response - it is a gene the two treatments affected the")
message("SAME way. Use the classification table, not the raw count, to say")
message("which arm is responsible for a difference.")
sink(file.path(OUTDIR, "sessionInfo.txt")); print(sessionInfo()); sink()
