# ============================================================================
# export_pattern_tables.R
#
# Writes the numbers behind patterns.pdf and pattern_heatmap.pdf, which only
# contain drawings.
#
#   pattern_trajectories.csv    patterns.pdf: one row per pattern x group,
#                               mean z across the pattern's genes, SD, n
#   pattern_trajectories_wide.csv   same, one row per pattern, 12 columns
#   pattern_heatmap_matrix.csv  pattern_heatmap.pdf: one row per gene, the 12
#                               z-scored group means, in heatmap order, with
#                               pattern, annotation and DE contrasts
#   pattern_group_means_vst.csv same genes, UNscaled VST group means, so
#                               expression level is visible (z hides it)
#   pattern_tables.xlsx         all of the above as sheets, if writexl or
#                               openxlsx is installed
#
# Z-SCORES: each gene's 12 group means are centred and scaled, so a value of
# 2 means "2 SD above that gene's own average across groups". It says nothing
# about absolute expression - use the _vst table for that.
#
#   Rscript scripts/export_pattern_tables.R
#   Rscript scripts/export_pattern_tables.R P05    # also print one pattern's genes
# ============================================================================
suppressPackageStartupMessages(library(DESeq2))
options(stringsAsFactors = FALSE)

W   <- "/lisc/data/scratch/dome/petersen/ferchiou/Codakia_Transcriptomics"
IN  <- file.path(W, "analysis/09_deseq2_main")
PD  <- file.path(W, "analysis/20_de_patterns")
args <- commandArgs(trailingOnly = TRUE)

COND <- c("Untreated","CrudeSed","EnrichCod","Sedimenticola")
TPS  <- c("T1","T2","T3")

memb <- read.csv(file.path(PD, "pattern_membership.csv"))
vsd  <- readRDS(file.path(IN, "host_vsd_main.rds"))
md   <- as.data.frame(colData(vsd))
grp  <- paste(md$condition, md$timepoint, sep = "_")

# column order matches the heatmap: all T1, then T2, then T3
lev <- as.vector(outer(COND, TPS, paste, sep = "_"))
lev <- lev[lev %in% grp]

g   <- intersect(memb$gene_id, rownames(vsd))
gm  <- t(apply(assay(vsd)[g, , drop = FALSE], 1, function(v) tapply(v, grp, mean)[lev]))
z   <- t(scale(t(gm)))

# ---- trajectories (patterns.pdf) -------------------------------------------
pat <- setNames(memb$pattern, memb$gene_id)[rownames(z)]
traj <- do.call(rbind, lapply(sort(unique(pat)), function(p) {
  zz <- z[names(pat)[pat == p], , drop = FALSE]
  data.frame(pattern = p, n_genes = nrow(zz), group = lev,
             condition = sub("_T[123]$", "", lev), timepoint = sub("^.*_", "", lev),
             mean_z = round(colMeans(zz), 3), sd_z = round(apply(zz, 2, sd), 3))
}))
write.csv(traj, file.path(PD, "pattern_trajectories.csv"), row.names = FALSE)

wide <- reshape(traj[, c("pattern","n_genes","group","mean_z")],
                idvar = c("pattern","n_genes"), timevar = "group", direction = "wide")
names(wide) <- sub("^mean_z\\.", "", names(wide))
write.csv(wide, file.path(PD, "pattern_trajectories_wide.csv"), row.names = FALSE)

# ---- heatmap matrix (pattern_heatmap.pdf) -----------------------------------
o  <- order(pat, -rowMeans(z))
hm <- data.frame(gene_id = rownames(z)[o], pattern = pat[o], round(z[o, ], 3),
                 check.names = FALSE)
info <- memb[, intersect(c("gene_id","interpro_desc","db","de_in"), names(memb))]
hm <- merge(hm, info, by = "gene_id", all.x = TRUE, sort = FALSE)
hm <- hm[order(hm$pattern, -rowMeans(hm[, lev])), ]
write.csv(hm, file.path(PD, "pattern_heatmap_matrix.csv"), row.names = FALSE)

vst <- data.frame(gene_id = rownames(gm), pattern = pat[rownames(gm)],
                  round(gm, 3), check.names = FALSE)
vst <- vst[match(hm$gene_id, vst$gene_id), ]
write.csv(vst, file.path(PD, "pattern_group_means_vst.csv"), row.names = FALSE)

cat("written to", PD, "\n")
cat("  pattern_trajectories.csv       ", nrow(traj), "rows\n")
cat("  pattern_trajectories_wide.csv  ", nrow(wide), "rows\n")
cat("  pattern_heatmap_matrix.csv     ", nrow(hm), "genes\n")
cat("  pattern_group_means_vst.csv    ", nrow(vst), "genes\n")

# ---- optional Excel workbook -------------------------------------------------
sheets <- list(summary = read.csv(file.path(PD, "pattern_summary.csv")),
               trajectories = wide, trajectories_long = traj,
               heatmap_z = hm, group_means_vst = vst)
xl <- file.path(PD, "pattern_tables.xlsx")
if (requireNamespace("writexl", quietly = TRUE)) {
  writexl::write_xlsx(sheets, xl); cat("  pattern_tables.xlsx (writexl)\n")
} else if (requireNamespace("openxlsx", quietly = TRUE)) {
  openxlsx::write.xlsx(sheets, xl); cat("  pattern_tables.xlsx (openxlsx)\n")
} else cat("  no xlsx package available - CSVs only\n")

# ---- optional: print one pattern's genes ------------------------------------
if (length(args)) {
  p <- args[1]
  d <- hm[hm$pattern == p, ]
  cat(sprintf("\n== %s: %d genes, sorted by z at its peak group ==\n", p, nrow(d)))
  pk <- names(which.max(colMeans(d[, lev])))
  d  <- d[order(-d[[pk]]), ]
  show <- c("gene_id", "EnrichCod_T1", "Sedimenticola_T1", "Untreated_T1",
            "CrudeSed_T1", "interpro_desc")
  print(d[, intersect(show, names(d))], row.names = FALSE)
}
