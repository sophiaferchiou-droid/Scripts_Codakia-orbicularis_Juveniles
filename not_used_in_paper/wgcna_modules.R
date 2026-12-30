# ===========================================================================
# WGCNA co-expression modules for the Codakia host time course.
#
# SAMPLE SIZE CAVEAT: n=34. WGCNA's own guidance is ~20 minimum, ideally
# >30 for stable topology fitting, so this is workable but at the low end.
# Soft-threshold selection can be unstable here - the script reports the
# fit table so you can judge, and falls back to WGCNA's recommended default
# for signed networks if no power reaches R^2 >= 0.8.
#
# SIGNED network, not unsigned: an unsigned network puts positively and
# negatively correlated genes in the same module, which is wrong when the
# biology is "up at T1, down by T3". Signed keeps direction.
#
# INPUT is the VST matrix from DESeq2 (not raw or log counts) - WGCNA needs
# homoscedastic data, which is exactly what VST provides.
#
# DEPTH AS A TRAIT: library size correlates with PC1 (r = -0.52, p = 0.002)
# in this dataset. It is included among the traits deliberately, so any
# module that is really tracking sequencing depth rather than biology shows
# up as such instead of being mistaken for a treatment effect. Check that
# correlation before interpreting any module.
#
#   Rscript scripts/wgcna_modules.R
# ===========================================================================

suppressPackageStartupMessages({
  library(DESeq2); library(WGCNA); library(pheatmap); library(RColorBrewer)
})
options(stringsAsFactors = FALSE)
enableWGCNAThreads(4)

W      <- "/lisc/data/scratch/dome/petersen/ferchiou/Codakia_Transcriptomics"
INDIR  <- file.path(W, "analysis/09_deseq2_main")
OUTDIR <- file.path(W, "analysis/14_wgcna")
ANN    <- file.path(W, "metadata/gene_best_annotation.tsv")
G2GO   <- file.path(W, "metadata/gene2go.tsv")
dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)

MIN_MODULE   <- 30      # smaller modules at n=34 are not trustworthy
MERGE_HEIGHT <- 0.25    # merge modules whose eigengenes correlate > 0.75
N_TOP        <- 5000    # most variable genes; full set adds noise at this n

# ---------------------------------------------------------------------------
vsd <- readRDS(file.path(INDIR, "host_vsd_main.rds"))
md  <- as.data.frame(colData(vsd))
mat <- assay(vsd)

v   <- apply(mat, 1, var)
sel <- names(sort(v, decreasing = TRUE))[seq_len(min(N_TOP, sum(v > 0)))]
datExpr <- t(mat[sel, ])
message("samples: ", nrow(datExpr), "   genes: ", ncol(datExpr))

gsg <- goodSamplesGenes(datExpr, verbose = 0)
if (!gsg$allOK) {
  message("  dropping ", sum(!gsg$goodGenes), " genes, ",
          sum(!gsg$goodSamples), " samples failing QC")
  datExpr <- datExpr[gsg$goodSamples, gsg$goodGenes]
  md <- md[rownames(datExpr), ]
}

# --- soft threshold ---------------------------------------------------------
powers <- c(1:10, seq(12, 30, 2))
sft <- pickSoftThreshold(datExpr, powerVector = powers,
                         networkType = "signed", verbose = 0)
fit <- -sign(sft$fitIndices[,3]) * sft$fitIndices[,2]
tab <- data.frame(power = sft$fitIndices[,1], scale_free_R2 = round(fit,3),
                  mean_k = round(sft$fitIndices[,5],1))
write.csv(tab, file.path(OUTDIR, "soft_threshold.csv"), row.names = FALSE)
message("\nsoft-threshold fit:"); print(tab, row.names = FALSE)

POWER <- if (!is.na(sft$powerEstimate)) sft$powerEstimate else 12
if (is.na(sft$powerEstimate))
  message("\n  no power reached R^2>=0.8 - using WGCNA's signed-network default (12).",
          "\n  Modules remain usable but topology fitting was weak at this n.")
message("\nusing power = ", POWER)

pdf(file.path(OUTDIR, "soft_threshold.pdf"), width = 10, height = 5)
par(mfrow = c(1,2))
plot(tab$power, tab$scale_free_R2, type="n", xlab="power", ylab="scale-free R^2")
text(tab$power, tab$scale_free_R2, tab$power, col="red"); abline(h=0.8, col="blue", lty=2)
plot(tab$power, tab$mean_k, type="n", xlab="power", ylab="mean connectivity")
text(tab$power, tab$mean_k, tab$power, col="red")
dev.off()

# --- modules ----------------------------------------------------------------
net <- blockwiseModules(datExpr, power = POWER, networkType = "signed",
                        TOMType = "signed", minModuleSize = MIN_MODULE,
                        mergeCutHeight = MERGE_HEIGHT, numericLabels = TRUE,
                        maxBlockSize = ncol(datExpr), saveTOMs = FALSE,
                        verbose = 0, randomSeed = 42)
modcol <- labels2colors(net$colors)
names(modcol) <- colnames(datExpr)
message("\nmodules: ", length(unique(modcol[modcol != "grey"])),
        " (+ grey = unassigned)")
print(sort(table(modcol), decreasing = TRUE))

ann <- read.delim(ANN)
gm <- data.frame(gene_id = names(modcol), module = modcol)
gm <- merge(gm, ann, by = "gene_id", all.x = TRUE)
write.csv(gm[order(gm$module), ], file.path(OUTDIR, "gene_modules.csv"), row.names = FALSE)

# --- eigengenes and traits ---------------------------------------------------
MEs <- orderMEs(moduleEigengenes(datExpr, modcol)$eigengenes)
write.csv(MEs, file.path(OUTDIR, "module_eigengenes.csv"))

traits <- data.frame(row.names = rownames(datExpr))
for (cn in setdiff(unique(md$condition), NA))
  traits[[paste0("cond_", cn)]] <- as.integer(md$condition == cn)
traits$time_numeric <- c(T1=1,T2=2,T3=3)[as.character(md$timepoint)]
for (tp in c("T1","T2","T3"))
  traits[[paste0("time_", tp)]] <- as.integer(md$timepoint == tp)
# depth, deliberately: see header note
traits$library_size <- colSums(counts(readRDS(file.path(INDIR,"host_dds_main.rds")))[, rownames(datExpr)])

cor_mt <- cor(MEs, traits, use = "p")
p_mt   <- corPvalueStudent(cor_mt, nrow(datExpr))
write.csv(cor_mt, file.path(OUTDIR, "module_trait_correlation.csv"))
write.csv(p_mt,   file.path(OUTDIR, "module_trait_pvalue.csv"))

txt <- matrix(sprintf("%.2f\n(%.1e)", cor_mt, p_mt), nrow = nrow(cor_mt))
pdf(file.path(OUTDIR, "module_trait_heatmap.pdf"),
    width = 2 + 0.75*ncol(cor_mt), height = 2 + 0.4*nrow(cor_mt))
pheatmap(cor_mt, cluster_rows = FALSE, cluster_cols = FALSE,
         display_numbers = txt, number_color = "black", fontsize_number = 6,
         color = colorRampPalette(rev(brewer.pal(11,"RdBu")))(60),
         breaks = seq(-1,1,length.out=61), border_color = "grey80",
         main = "Module-trait correlation (Pearson, p in brackets)")
dev.off()

message("\n-- strongest module-trait associations (|r|>0.5, p<0.01) --")
for (i in seq_len(nrow(cor_mt))) for (j in seq_len(ncol(cor_mt)))
  if (abs(cor_mt[i,j]) > 0.5 && p_mt[i,j] < 0.01)
    message(sprintf("  %-16s %-18s r=%+.2f  p=%.1e  (n=%d genes)",
            rownames(cor_mt)[i], colnames(cor_mt)[j], cor_mt[i,j], p_mt[i,j],
            sum(modcol == sub("^ME","",rownames(cor_mt)[i]))))

# --- eigengene profile per module across samples -----------------------------
ord <- order(factor(md$condition,
                    levels=c("Untreated","CrudeSed","EnrichCod","Sedimenticola")),
             md$timepoint)
anncol <- data.frame(condition = md$condition, timepoint = md$timepoint,
                     row.names = rownames(md))
pdf(file.path(OUTDIR, "eigengene_heatmap.pdf"), width = 11,
    height = 2 + 0.3*ncol(MEs))
pheatmap(t(MEs)[, ord], cluster_cols = FALSE, annotation_col = anncol,
         color = colorRampPalette(rev(brewer.pal(11,"RdBu")))(60),
         border_color = NA, fontsize_col = 7,
         main = "Module eigengenes across samples")
dev.off()

# --- GO enrichment per module ------------------------------------------------
g2go <- read.delim(G2GO, header = FALSE, col.names = c("gene_id","go"))
g2go <- g2go[g2go$gene_id %in% colnames(datExpr), ]
bg <- unique(g2go$gene_id); N <- length(bg)
res_all <- list()
for (m in setdiff(unique(modcol), "grey")) {
  gs <- intersect(names(modcol)[modcol == m], bg)
  if (length(gs) < 5) next
  bc <- table(g2go$go); sc <- table(g2go$go[g2go$gene_id %in% gs])
  tt <- names(sc)
  r <- data.frame(module=m, go=tt, n_mod=as.integer(sc[tt]), n_bg=as.integer(bc[tt]),
                  mod_size=length(gs))
  r$fold   <- (r$n_mod/length(gs)) / (r$n_bg/N)
  r$pvalue <- phyper(r$n_mod-1, r$n_bg, N-r$n_bg, length(gs), lower.tail=FALSE)
  r$padj   <- p.adjust(r$pvalue, "BH")
  res_all[[m]] <- r[order(r$pvalue), ]
}
go_tab <- do.call(rbind, res_all)
write.csv(go_tab, file.path(OUTDIR, "module_GO.csv"), row.names = FALSE)

message("\n-- top GO term per module --")
for (m in names(res_all)) {
  t1 <- res_all[[m]][res_all[[m]]$n_mod >= 3, ][1, ]
  if (!is.na(t1$go)) message(sprintf("  %-14s (%4d genes)  %-12s fold %4.1f  padj %.1e",
      m, t1$mod_size, t1$go, t1$fold, t1$padj))
}

message("\n-> ", OUTDIR)
