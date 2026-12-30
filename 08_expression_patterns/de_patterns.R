# ============================================================================
# de_patterns.R  —  response patterns among significant genes only
#
# WHAT THIS IS, AND WHAT IT IS NOT
# Genes enter only if they are DE in at least one contrast (treatment vs
# Untreated at a matched timepoint, T2/T3 vs T1 within an arm, or an
# interaction). They are then clustered by their MEAN expression across the
# 12 condition x timepoint groups, so each cluster is a trajectory you can
# read directly ("up at Sedimenticola T1, back down by T2").
#
# Unlike module_analysis.R this is NOT an independent test: genes were chosen
# because they differ between groups, so clustering them will separate by
# group by construction. Use it to DESCRIBE response shapes, not as evidence
# that a response exists. Non-DE module members (e.g. the cGAS-like receptor
# and IKK in M02) are excluded by design.
#
# Group means are z-scored per gene, so clusters reflect the SHAPE of the
# response, not expression level.
#
# Outputs -> analysis/20_de_patterns/
#   pattern_membership.csv   gene, pattern, which contrasts it is DE in, annotation
#   pattern_summary.csv      size, peak group, function sets, top GO
#   patterns.pdf             one panel per pattern: 4 conditions x 3 timepoints
#   pattern_heatmap.pdf
#
#   module purge && module load R/4.5.2-gfbf-2025b
#   Rscript scripts/de_patterns.R
# ============================================================================
suppressPackageStartupMessages({
  library(DESeq2); library(pheatmap); library(RColorBrewer); library(dynamicTreeCut)
})
options(stringsAsFactors = FALSE)

W    <- "/lisc/data/scratch/dome/petersen/ferchiou/Codakia_Transcriptomics"
IN   <- file.path(W, "analysis/09_deseq2_main")
EXTR <- file.path(W, "analysis/09_deseq2_extra")
OUT  <- file.path(W, "analysis/20_de_patterns")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

ALPHA <- 0.05; LFC <- 1
MIN_CLUSTER <- 10

COND <- c("Untreated","CrudeSed","EnrichCod","Sedimenticola")
COLS <- c(Untreated="grey45", CrudeSed="#1b9e77", EnrichCod="#d95f02", Sedimenticola="#7570b3")
TPS  <- c("T1","T2","T3")

# --- which genes, and why ----------------------------------------------------
files <- c(list.files(IN,   pattern="_vs_Untreated_T[123]\\.csv$", full.names=TRUE),
           list.files(IN,   pattern="_T[23]_vs_T1\\.csv$",         full.names=TRUE),
           list.files(EXTR, pattern="^INT_.*\\.csv$",              full.names=TRUE))
files <- files[!grepl("annotated|summary|Untreated_T[23]_vs_T1", files)]  # control time = acclimation

hits <- do.call(rbind, lapply(files, function(f) {
  d <- read.csv(f, row.names = 1)
  s <- rownames(d)[!is.na(d$padj) & d$padj < ALPHA & abs(d$log2FoldChange) > LFC]
  if (!length(s)) return(NULL)
  data.frame(gene_id = s, contrast = sub("\\.csv$","",basename(f)),
             lfc = d[s, "log2FoldChange"])
}))
genes <- unique(hits$gene_id)
cat(sprintf("DE genes (union of %d contrasts, excluding Untreated time): %d\n",
            length(files), length(genes)))

# --- group-mean expression, z-scored per gene --------------------------------
vsd <- readRDS(file.path(IN, "host_vsd_main.rds"))
md  <- as.data.frame(colData(vsd))
md$group <- paste(md$condition, md$timepoint, sep="_")
lev <- as.vector(outer(COND, TPS, paste, sep="_"))
lev <- lev[lev %in% md$group]
m   <- assay(vsd)[intersect(genes, rownames(vsd)), ]
gm  <- t(apply(m, 1, function(v) tapply(v, md$group, mean)[lev]))
z   <- t(scale(t(gm)))
z   <- z[complete.cases(z), ]

# --- cluster -----------------------------------------------------------------
dd <- as.dist(1 - cor(t(z)))
hc <- hclust(dd, method = "average")
cl <- cutreeDynamic(hc, distM = as.matrix(dd), minClusterSize = MIN_CLUSTER,
                    deepSplit = 2, verbose = 0)
names(cl) <- rownames(z)
cl <- cl[cl != 0]                       # 0 = unassigned
lab <- sprintf("P%02d", rank(-table(cl)[as.character(sort(unique(cl)))], ties.method="first"))
names(lab) <- sort(unique(cl))
pat <- setNames(lab[as.character(cl)], names(cl))
cat(sprintf("patterns: %d  (%d genes assigned, %d unassigned)\n",
            length(unique(pat)), length(pat), nrow(z) - length(pat)))

# --- annotation + summary ----------------------------------------------------
ann  <- read.delim(file.path(W, "metadata/gene_best_annotation.tsv"))
sets <- readRDS(file.path(W, "analysis/17_function_sets/codakia_sets.rds"))
g2go <- read.delim(file.path(W, "metadata/gene2go.tsv"), header=FALSE, col.names=c("gene_id","go"))
bg   <- unique(g2go$gene_id[g2go$gene_id %in% rownames(vsd)]); N <- length(bg)
bc   <- table(g2go$go[g2go$gene_id %in% bg])

why <- tapply(hits$contrast, hits$gene_id, function(x) paste(sort(unique(x)), collapse=";"))
memb <- data.frame(gene_id = names(pat), pattern = pat, de_in = why[names(pat)])
memb <- merge(memb, ann[,c("gene_id","interpro_desc","db")], by="gene_id", all.x=TRUE)
memb <- memb[order(memb$pattern), ]
write.csv(memb, file.path(OUT, "pattern_membership.csv"), row.names = FALSE)

summ <- list()
cat("\n== patterns ==\n")
for (p in sort(unique(pat))) {
  g  <- names(pat)[pat == p]
  mz <- colMeans(z[g, , drop=FALSE])
  pk <- names(which.max(mz)); tr <- names(which.min(mz))
  fs <- sapply(names(sets), function(s) length(intersect(g, sets[[s]])))
  fs <- sort(fs[fs >= 2], decreasing = TRUE)
  hitsgo <- intersect(g, bg); tg <- NA; tp <- NA
  if (length(hitsgo) >= 5) {
    sc <- table(g2go$go[g2go$gene_id %in% hitsgo]); tt <- names(sc)
    pv <- phyper(as.integer(sc[tt])-1, as.integer(bc[tt]), N-as.integer(bc[tt]),
                 length(hitsgo), lower.tail=FALSE)
    ok <- which(as.integer(sc[tt]) >= 3)
    if (length(ok)) { k <- ok[which.min(pv[ok])]; tg <- tt[k]; tp <- p.adjust(pv,"BH")[k] }
  }
  top <- memb$interpro_desc[memb$pattern==p & !is.na(memb$interpro_desc)]
  top <- head(names(sort(table(top), decreasing=TRUE)), 3)
  summ[[p]] <- data.frame(pattern=p, n=length(g), peak=pk, trough=tr,
                          sets=paste(names(fs), fs, sep="=", collapse=" "),
                          top_GO=tg, GO_padj=signif(tp,2),
                          frequent_domains=paste(top, collapse=" | "))
  cat(sprintf("  %s  n=%-4d peak %-17s trough %-17s %s\n", p, length(g), pk, tr,
              ifelse(length(fs), paste0("[", paste(names(fs), fs, sep="=", collapse=" "), "]"), "")))
}
write.csv(do.call(rbind, summ), file.path(OUT, "pattern_summary.csv"), row.names = FALSE)

# --- trajectory plot ---------------------------------------------------------
ps <- sort(unique(pat)); nc <- min(4, length(ps)); nr <- ceiling(length(ps)/nc)
pdf(file.path(OUT, "patterns.pdf"), width = 3.2*nc, height = 2.9*nr)
par(mfrow = c(nr, nc), mar = c(3, 3.2, 2.4, 0.6), mgp = c(1.9, 0.6, 0))
for (p in ps) {
  g <- names(pat)[pat == p]; mz <- colMeans(z[g, , drop=FALSE])
  plot(NA, xlim=c(1,3), ylim=range(c(-1.8,1.8,mz)), xaxt="n",
       xlab="", ylab="mean z-score", main=sprintf("%s  (n=%d)", p, length(g)))
  axis(1, at=1:3, labels=c("T1 (2 d)","T2 (4 d)","T3 (8 d)"))
  abline(h=0, col="grey85")
  for (cn in COND) {
    y <- mz[paste(cn, TPS, sep="_")]
    lines(1:3, y, col=COLS[cn], lwd=2.2, type="b", pch=19)
  }
  if (p == ps[1]) legend("topright", COND, col=COLS, lwd=2, bty="n", cex=0.7)
}
dev.off()

# --- heatmap of all DE genes by pattern --------------------------------------
o <- order(pat, -rowMeans(z[names(pat),]))
anr <- data.frame(pattern = pat[o], row.names = names(pat)[o])
pdf(file.path(OUT, "pattern_heatmap.pdf"), width = 7, height = 10)
pheatmap(z[names(pat)[o], ], cluster_rows = FALSE, cluster_cols = FALSE,
         annotation_row = anr, show_rownames = FALSE,
         color = colorRampPalette(rev(brewer.pal(11,"RdBu")))(60),
         breaks = seq(-2.5, 2.5, length.out = 61), border_color = NA,
         main = "DE genes, grouped by response pattern (z-scored group means)")
dev.off()

cat("\n-> ", OUT, "\n")
