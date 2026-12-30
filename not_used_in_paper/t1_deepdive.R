# ===========================================================================
# Dissect the T1 response: shared vs treatment-specific.
#
# At T1 the three treatments give 103 (Sedimenticola), 35 (EnrichCod) and
# 3 (CrudeSed) DE genes vs matched Untreated. The question this answers is
# whether those are the SAME genes - a generic disturbance response - or
# DIFFERENT ones, i.e. treatment-specific recognition.
#
# Everything is restricted to genes UP at T1, since the responses are almost
# entirely upward (98/103 and 33/35).
#
#   Rscript scripts/t1_deepdive.R
# ===========================================================================
suppressPackageStartupMessages({ library(DESeq2) })

W   <- "/lisc/data/scratch/dome/petersen/ferchiou/Codakia_Transcriptomics"
IN  <- file.path(W, "analysis/09_deseq2_main")
OUT <- file.path(W, "analysis/15_T1_response")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

ann  <- read.delim(file.path(W,"metadata/gene_best_annotation.tsv"))
g2go <- read.delim(file.path(W,"metadata/gene2go.tsv"), header=FALSE,
                   col.names=c("gene_id","go"))
mods <- read.csv(file.path(W,"analysis/14_wgcna/gene_modules.csv"))

get <- function(f) {
  d <- read.csv(file.path(IN,f), row.names=1); d$gene_id <- rownames(d); d
}
S <- get("Sedimenticola_vs_Untreated_T1.csv")
E <- get("EnrichCod_vs_Untreated_T1.csv")
C <- get("CrudeSed_vs_Untreated_T1.csv")
up <- function(d) d$gene_id[!is.na(d$padj) & d$padj<0.05 & d$log2FoldChange>1]
Su <- up(S); Eu <- up(E); Cu <- up(C)

cat("== genes UP at T1 vs matched Untreated ==\n")
cat(sprintf("  Sedimenticola %3d\n  EnrichCod     %3d\n  CrudeSed      %3d\n",
            length(Su), length(Eu), length(Cu)))
cat(sprintf("\n  Sed & Enrich       %3d\n  Sed & Crude        %3d\n  Enrich & Crude     %3d\n  all three          %3d\n",
  length(intersect(Su,Eu)), length(intersect(Su,Cu)),
  length(intersect(Eu,Cu)), length(Reduce(intersect,list(Su,Eu,Cu)))))

allup <- unique(c(Su,Eu,Cu))
tab <- data.frame(gene_id = allup,
                  in_Sed    = allup %in% Su,
                  in_Enrich = allup %in% Eu,
                  in_Crude  = allup %in% Cu)
tab$n_treatments <- rowSums(tab[,2:4])
tab$lfc_Sed    <- S$log2FoldChange[match(allup, S$gene_id)]
tab$lfc_Enrich <- E$log2FoldChange[match(allup, E$gene_id)]
tab$lfc_Crude  <- C$log2FoldChange[match(allup, C$gene_id)]
tab$padj_Sed   <- S$padj[match(allup, S$gene_id)]
tab <- merge(tab, ann, by="gene_id", all.x=TRUE)
tab <- merge(tab, mods[,c("gene_id","module")], by="gene_id", all.x=TRUE)
tab <- tab[order(-tab$n_treatments, tab$padj_Sed), ]
write.csv(tab, file.path(OUT,"T1_up_genes.csv"), row.names=FALSE)

cat("\n== shared by >=2 treatments ==\n")
sh <- tab[tab$n_treatments>=2, ]
if (nrow(sh)) for (i in seq_len(nrow(sh)))
  cat(sprintf("  %-9s Sed%+5.1f Enr%+5.1f Cru%+5.1f  %-10s %s\n",
      sh$gene_id[i], sh$lfc_Sed[i], sh$lfc_Enrich[i], sh$lfc_Crude[i],
      ifelse(is.na(sh$module[i]),"-",sh$module[i]),
      substr(ifelse(is.na(sh$interpro_desc[i]),"(no annotation)",sh$interpro_desc[i]),1,52)))
if (!nrow(sh)) cat("  none\n")

# --- enrichment on a gene set, background = tested genes -------------------
enr <- function(gs, universe, label) {
  gg <- g2go[g2go$gene_id %in% universe, ]
  bg <- unique(gg$gene_id); N <- length(bg)
  hits <- intersect(gs, bg); n <- length(hits)
  if (n < 4) { cat("\n-- ",label,": ",n," annotated, skipped\n",sep=""); return(NULL) }
  bc <- table(gg$go); sc <- table(gg$go[gg$gene_id %in% hits]); tt <- names(sc)
  r <- data.frame(go=tt, n_sig=as.integer(sc[tt]), n_bg=as.integer(bc[tt]))
  r$fold <- (r$n_sig/n)/(r$n_bg/N)
  r$p    <- phyper(r$n_sig-1, r$n_bg, N-r$n_bg, n, lower.tail=FALSE)
  r$padj <- p.adjust(r$p,"BH")
  r <- r[order(r$p),]
  r$genes <- sapply(r$go, function(g)
    paste(sort(intersect(hits, gg$gene_id[gg$go==g])), collapse=";"))
  write.csv(r, file.path(OUT, paste0(label,"_GO.csv")), row.names=FALSE)
  cat("\n-- ",label," (",n," annotated of ",length(gs),") --\n",sep="")
  top <- head(r[r$n_sig>=2,],8)
  if (nrow(top)) for (i in seq_len(nrow(top)))
    cat(sprintf("  %-12s %2d/%-4d fold %5.1f  padj %8.2e\n",
        top$go[i],top$n_sig[i],top$n_bg[i],top$fold[i],top$padj[i]))
  else cat("  nothing with >=2 genes\n")
  invisible(r)
}

univ <- unique(c(S$gene_id, E$gene_id, C$gene_id))
enr(Su, univ, "Sedimenticola_T1_up")
enr(Eu, univ, "EnrichCod_T1_up")
enr(setdiff(Su, union(Eu,Cu)), univ, "Sedimenticola_specific")
enr(setdiff(Eu, union(Su,Cu)), univ, "EnrichCod_specific")

# --- module composition of each response ------------------------------------
cat("\n== WGCNA module membership of T1-up genes ==\n")
for (nm in c("Sedimenticola","EnrichCod")) {
  gs <- if (nm=="Sedimenticola") Su else Eu
  m <- mods$module[match(gs, mods$gene_id)]
  cat("  ",nm,": ",paste(names(sort(table(m),decreasing=TRUE)),
      sort(table(m),decreasing=TRUE), sep="=", collapse="  "),"\n",sep="")
}

cat("\n-> ", OUT, "\n")
