# ===========================================================================
# Innate immunity gene panel across treatments and timepoints.
#
# APPROACH: bivalves have no adaptive immunity, and their innate repertoire is
# both expanded and divergent from model organisms, so GO terms miss much of
# it. This builds the panel from InterPro DOMAIN names instead - domain
# annotation covers 17,883 genes here versus 10,001 with GO, and immune gene
# families are defined by their domains (TIR, LRR, C-type lectin, fibrinogen,
# thioester, PGRP...).
#
# CAVEAT: keyword matching on domain names is a screen, not a curation. A
# "Death domain" hit may be apoptotic rather than immune; ankyrin repeats
# occur in hundreds of unrelated proteins. Treat each category as a candidate
# set and check the genes before claiming a pathway. Categories are kept
# separate rather than pooled into "immunity" for this reason.
#
# Uses gene2interpro.tsv (ALL domains per gene), not the best-hit table, so a
# gene with a TIR domain is found even if its best e-value hit is something
# else.
#
#   Rscript scripts/immune_panel.R
# ===========================================================================
suppressPackageStartupMessages({
  library(DESeq2); library(pheatmap); library(RColorBrewer)
})

W   <- "/lisc/data/scratch/dome/petersen/ferchiou/Codakia_Transcriptomics"
IN  <- file.path(W, "analysis/09_deseq2_main")
OUT <- file.path(W, "analysis/16_immune")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

# --- immune gene families, by domain keyword -------------------------------
CAT <- list(
  "TLR_TIR"            = "Toll/interleukin|TIR domain|Toll-like",
  "LRR"                = "Leucine-rich repeat",
  "NFkB_Rel_IkB"       = "Rel homology|NF-kappa|I-kappa|Dorsal",
  "TRAF_MyD88_IRAK"    = "TNF receptor-associated|MyD88|Death domain|Interleukin-1 receptor-associated",
  "C_type_lectin"      = "C-type lectin|Lectin C-type",
  "Galectin"           = "Galectin|Galactoside-binding",
  "Fibrinogen_FREP"    = "Fibrinogen",
  "PGRP_GNBP"          = "Peptidoglycan recognition|Glucan-binding|Beta-1,3-glucan",
  "Scavenger_SRCR"     = "Scavenger receptor cysteine-rich|SRCR",
  "TEP_complement"     = "Thioester|Alpha-2-macroglobulin|Complement",
  "Lysozyme"           = "Lysozyme",
  "Defensin_AMP"       = "Defensin|Antimicrobial|Mytilin|Bactericidal",
  "Cathepsin_papain"   = "Papain|Peptidase C1A|Cathepsin",
  "ROS_peroxidase"     = "Haem peroxidase|Superoxide dismutase|Dual oxidase|Peroxiredoxin|NADPH oxidase",
  "Caspase_apoptosis"  = "Caspase|Apoptosis|Inhibitor of apoptosis|BIR",
  "Ubiquitin_E3"       = "E3 ubiquitin|RING finger|RBR|Ubiquitin-conjugating|Ubiquitin-protein ligase",
  "DUB_OTU"            = "ovarian tumor|OTU domain|Deubiquitinase|Ubiquitin carboxyl-terminal",
  "Autophagy"          = "Autophagy|ATG",
  "HSP"                = "Heat shock protein|Chaperone",
  "bZIP_AP1"           = "Basic-leucine zipper|AP-1 |Ets domain",
  "Small_GTPase"       = "Small GTPase|Rab |Rho |Ras-type"
)

g2i <- read.delim(file.path(W,"metadata/gene2interpro.tsv"))
ann <- read.delim(file.path(W,"metadata/gene_best_annotation.tsv"))

cts <- read.csv(file.path(IN,"host_normalized_counts.csv"), row.names=1)
md  <- read.csv(file.path(IN,"library_sizes.csv"))
md  <- md[match(colnames(cts), md$sample_id), ]
grp <- factor(paste(md$condition, md$timepoint, sep="_"))
glev <- c(outer(c("Untreated","CrudeSed","EnrichCod","Sedimenticola"),
                c("T1","T2","T3"), paste, sep="_"))
glev <- glev[glev %in% levels(grp)]

# --- DE status per contrast -------------------------------------------------
cfiles <- list.files(IN, pattern="_vs_Untreated_T[123]\\.csv$", full.names=TRUE)
de <- lapply(cfiles, function(f){
  d <- read.csv(f, row.names=1)
  data.frame(gene_id=rownames(d), contrast=sub("\\.csv$","",basename(f)),
             lfc=d$log2FoldChange, padj=d$padj)
})
de <- do.call(rbind, de)
de_sig <- subset(de, !is.na(padj) & padj<0.05 & abs(lfc)>1)

# --- assemble panel ---------------------------------------------------------
res <- list(); summ <- list()
for (nm in names(CAT)) {
  g <- unique(g2i$gene_id[grepl(CAT[[nm]], g2i$interpro_desc, ignore.case=TRUE) |
                          grepl(CAT[[nm]], g2i$description,   ignore.case=TRUE)])
  g <- intersect(g, rownames(cts))
  if (!length(g)) { summ[[nm]] <- c(n=0, n_DE=0); next }
  sig <- unique(de_sig$gene_id[de_sig$gene_id %in% g])
  summ[[nm]] <- c(n=length(g), n_DE=length(sig))
  res[[nm]] <- data.frame(category=nm, gene_id=g,
                          is_DE = g %in% sig,
                          interpro_desc = ann$interpro_desc[match(g, ann$gene_id)])
}
tab <- do.call(rbind, res)
tab <- merge(tab, reshape(de_sig[,c("gene_id","contrast","lfc")],
                          idvar="gene_id", timevar="contrast", direction="wide"),
             by="gene_id", all.x=TRUE)
write.csv(tab, file.path(OUT,"immune_panel_genes.csv"), row.names=FALSE)

s <- do.call(rbind, summ)
s <- data.frame(category=rownames(s), s, pct_DE=round(100*s[,"n_DE"]/pmax(s[,"n"],1),1))
s <- s[order(-s$n_DE), ]
write.csv(s, file.path(OUT,"immune_panel_summary.csv"), row.names=FALSE)
cat("== immune families: genes detected and DE in any treatment-vs-Untreated ==\n")
print(s, row.names=FALSE)

# --- mean expression per group, per category --------------------------------
zrow <- function(m) { m <- m - rowMeans(m); s <- apply(m,1,sd); m[s>0,,drop=FALSE] / s[s>0] }
grpmean <- function(g) {
  m <- as.matrix(log2(cts[g,,drop=FALSE]+1))
  t(apply(m, 1, function(v) tapply(v, grp, mean)[glev]))
}

for (nm in names(res)) {
  g <- res[[nm]]$gene_id
  gm <- grpmean(g); gm <- zrow(gm)
  if (nrow(gm) < 3) next
  lab <- ifelse(res[[nm]]$gene_id[match(rownames(gm), res[[nm]]$gene_id)] %in%
                de_sig$gene_id,
                paste0(rownames(gm), " *"), rownames(gm))
  pdf(file.path(OUT, paste0("cat_", nm, ".pdf")),
      width=7, height=max(3, min(20, 0.14*nrow(gm)+2)))
  pheatmap(gm, cluster_cols=FALSE, labels_row=lab,
           fontsize_row=min(7, max(3, 400/nrow(gm))),
           color=colorRampPalette(rev(brewer.pal(11,"RdBu")))(60),
           breaks=seq(-2,2,length.out=61), border_color=NA,
           main=paste0(nm, "  (", nrow(gm), " genes, * = DE)"))
  dev.off()
}

# --- one summary heatmap: category-level mean z per group -------------------
catz <- t(sapply(names(res), function(nm) colMeans(zrow(grpmean(res[[nm]]$gene_id)))))
pdf(file.path(OUT,"immune_categories_overview.pdf"), width=8, height=7)
pheatmap(catz, cluster_cols=FALSE,
         color=colorRampPalette(rev(brewer.pal(11,"RdBu")))(60),
         breaks=seq(-1,1,length.out=61), border_color="grey85",
         main="Immune gene families: mean z-score per group")
dev.off()

cat("\n-> ", OUT, "\n")
