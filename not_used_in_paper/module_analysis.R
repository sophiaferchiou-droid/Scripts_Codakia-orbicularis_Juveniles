# ============================================================================
# module_analysis.R  —  Codakia host
#
# WHY MODULES, NOT SINGLE GENES.
# Per-sample depth here is ~700k assigned fragments, so individual genes
# rarely clear padj<0.05: whole immune families showed 0-2 DE genes even where
# the family response was real. A module eigengene is ONE number per sample,
# so testing 20 modules costs 20 tests instead of 10,733. That is the point.
#
# WHY NOT WGCNA (which was run first, analysis/14_wgcna):
#   - soft-threshold fitting never reached R^2 >= 0.8 until power 20, where
#     mean connectivity fell to 4.7 - the network was barely connected
#   - the modules it found tracked TIME (brown r=0.87 with T1) and
#     SEQUENCING DEPTH (grey r=0.74, turquoise r=0.67), not treatment
#   - no module correlated with cond_Sedimenticola (best r=0.25, p=0.16)
# Correlation clustering with an explicit r threshold has no power parameter
# to go unstable at n=34, and the cut is interpretable: genes in a module
# correlate at r >= MIN_R.
#
# DEPTH IS TESTED AS A TRAIT, not assumed away. Any module correlating with
# library size is reported as such - see the WGCNA result above for why that
# matters in this dataset.
#
# Outputs -> analysis/19_modules/
#   modules_membership.csv   gene_id, module, annotation
#   module_summary.csv       one row per module: size, best trait, GO
#   module_eigengenes.csv
#   module_trait.csv         eigengene vs every condition x timepoint cell
#   module_report.txt
#
#   module purge && module load R/4.5.2-gfbf-2025b
#   Rscript scripts/module_analysis.R
# ============================================================================
suppressPackageStartupMessages({ library(DESeq2) })
options(stringsAsFactors = FALSE)

W    <- "/lisc/data/scratch/dome/petersen/ferchiou/Codakia_Transcriptomics"
IN   <- file.path(W, "analysis/09_deseq2_main")
EXTR <- file.path(W, "analysis/09_deseq2_extra")
OUT  <- file.path(W, "analysis/19_modules")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

MIN_R     <- 0.80    # module membership: average-linkage cut at 1 - MIN_R
MIN_SIZE  <- 8       # smaller modules are not interpretable at n=34
N_TOP     <- 3000    # most variable genes
ALPHA     <- 0.05; LFC <- 1

lines <- c(); say <- function(...) { m <- paste0(...); cat(m, "\n"); lines <<- c(lines, m) }

vsd <- readRDS(file.path(IN, "host_vsd_main.rds"))
mat <- assay(vsd)
md  <- as.data.frame(colData(vsd))
md$group <- paste(md$condition, md$timepoint, sep = "_")
ann <- read.delim(file.path(W, "metadata/gene_best_annotation.tsv"))
g2go <- read.delim(file.path(W, "metadata/gene2go.tsv"), header = FALSE,
                   col.names = c("gene_id","go"))
sets <- readRDS(file.path(W, "analysis/17_function_sets/codakia_sets.rds"))

say("samples: ", ncol(mat), "   genes: ", nrow(mat))

# --- module detection -------------------------------------------------------
v <- apply(mat, 1, sd)
keep <- names(sort(v, decreasing = TRUE))[seq_len(min(N_TOP, sum(v > 0)))]
x  <- mat[keep, ]
cc <- cor(t(x))
hc <- hclust(as.dist(1 - cc), method = "average")
cl <- cutree(hc, h = 1 - MIN_R)
tb <- table(cl)
cl <- cl[cl %in% as.integer(names(tb)[tb >= MIN_SIZE])]
mods <- split(names(cl), cl)
names(mods) <- sprintf("M%02d", seq_along(mods))
mods <- mods[order(-lengths(mods))]
names(mods) <- sprintf("M%02d", seq_along(mods))

say("\nmodules at r >= ", MIN_R, ", size >= ", MIN_SIZE, ": ", length(mods),
    "  (", sum(lengths(mods)), " of ", length(keep), " genes assigned)")

# --- eigengenes: PC1 of each module, sign-matched to mean expression --------
eig <- sapply(mods, function(g) {
  m <- t(scale(t(mat[g, , drop = FALSE])))
  p <- prcomp(t(m), center = FALSE)
  e <- p$x[,1]
  if (cor(e, colMeans(m)) < 0) e <- -e
  e
})
rownames(eig) <- colnames(mat)
write.csv(eig, file.path(OUT, "module_eigengenes.csv"))

# --- traits: each condition x timepoint cell, plus depth --------------------
ls_df <- read.csv(file.path(IN, "library_sizes.csv"))
depth <- ls_df$assigned[match(rownames(eig), ls_df$sample_id)]
tr <- sapply(sort(unique(md$group)), function(g) as.integer(md$group == g))
tr <- cbind(tr, library_size = depth)
rownames(tr) <- rownames(eig)

r  <- cor(eig, tr, use = "p")
p  <- 2 * pt(-abs(r * sqrt((nrow(eig)-2)/(1-r^2))), nrow(eig)-2)
write.csv(r, file.path(OUT, "module_trait.csv"))

# --- per-module summary -----------------------------------------------------
de_files <- c(list.files(IN,   pattern="_vs_Untreated_T[123]\\.csv$", full.names=TRUE),
              list.files(EXTR, pattern="^INT_.*\\.csv$",              full.names=TRUE))
de_sig <- unique(unlist(lapply(de_files, function(f) {
  d <- read.csv(f, row.names=1)
  rownames(d)[!is.na(d$padj) & d$padj<ALPHA & abs(d$log2FoldChange)>LFC]
})))

bg <- unique(g2go$gene_id[g2go$gene_id %in% rownames(mat)]); N <- length(bg)
bc <- table(g2go$go[g2go$gene_id %in% bg])

summ <- list()
say("\n== modules ==")
for (nm in names(mods)) {
  g <- mods[[nm]]
  # strongest non-depth trait
  rr <- r[nm, setdiff(colnames(r), "library_size")]
  pp <- p[nm, setdiff(colnames(p), "library_size")]
  j  <- which.max(abs(rr))
  # GO
  hits <- intersect(g, bg); top_go <- NA; top_p <- NA; top_fold <- NA
  if (length(hits) >= 5) {
    sc <- table(g2go$go[g2go$gene_id %in% hits]); tt <- names(sc)
    pv <- phyper(as.integer(sc[tt])-1, as.integer(bc[tt]), N-as.integer(bc[tt]),
                 length(hits), lower.tail=FALSE)
    padj <- p.adjust(pv, "BH")
    ok <- which(as.integer(sc[tt]) >= 3)
    if (length(ok)) { k <- ok[which.min(pv[ok])]
      top_go <- tt[k]; top_p <- padj[k]
      top_fold <- (as.integer(sc[tt])[k]/length(hits)) / (as.integer(bc[tt])[k]/N) }
  }
  # function sets over-represented in this module
  fs <- sapply(names(sets), function(s) length(intersect(g, sets[[s]])))
  fs <- sort(fs[fs >= 3], decreasing = TRUE)
  summ[[nm]] <- data.frame(module=nm, n_genes=length(g),
    n_DE=length(intersect(g, de_sig)),
    best_trait=names(rr)[j], trait_r=round(rr[j],2), trait_p=signif(pp[j],2),
    depth_r=round(r[nm,"library_size"],2), depth_p=signif(p[nm,"library_size"],2),
    top_GO=top_go, GO_fold=round(top_fold,1), GO_padj=signif(top_p,2),
    sets=paste(names(fs), fs, sep="=", collapse=" "))
  say(sprintf("  %-5s n=%-4d DE=%-3d  %-22s r=%+.2f p=%.1e | depth r=%+.2f | %s %s",
      nm, length(g), length(intersect(g,de_sig)), names(rr)[j], rr[j], pp[j],
      r[nm,"library_size"],
      ifelse(is.na(top_go),"", sprintf("%s fold %.1f padj %.1e", top_go, top_fold, top_p)),
      ifelse(length(fs), paste0("[", paste(names(fs), fs, sep="=", collapse=" "), "]"), "")))
}
s <- do.call(rbind, summ)
write.csv(s, file.path(OUT, "module_summary.csv"), row.names = FALSE)

memb <- do.call(rbind, lapply(names(mods), function(nm)
  data.frame(module=nm, gene_id=mods[[nm]])))
memb <- merge(memb, ann, by="gene_id", all.x=TRUE)
memb$is_DE <- memb$gene_id %in% de_sig
write.csv(memb[order(memb$module), ], file.path(OUT,"modules_membership.csv"), row.names=FALSE)

say("\nDEPTH CHECK: any module with |depth_r| > 0.5 is tracking sequencing")
say("depth, not biology. Treat its trait correlation with suspicion.")
writeLines(lines, file.path(OUT, "module_report.txt"))
say("\n-> ", OUT)
