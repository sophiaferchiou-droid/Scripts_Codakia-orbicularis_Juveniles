# ===========================================================================
# Table for Figure 4: the genes in each module, in the order they appear along
# the x axis, with both annotations.
#
# Add this directly after the Figure 4 block in 03_figures.R. It reuses REJECT,
# ACCEPT and lfc, and repeats mod_plot()'s selection and ordering exactly, so
# row i of the table is column i of the heatmap.
#
# Set ANN to the merged annotation written by 12_merge_annotation.py. If the
# file is absent the table is still written, with the InterPro columns only.
# ===========================================================================

ANN <- file.path(CSVD, "gene_annotation_master.tsv")

ann <- if (file.exists(ANN)) {
  read.delim(ANN, stringsAsFactors = FALSE, quote = "", na.strings = c("", "NA"))
} else {
  message("NOTE: ", ANN, " not found - writing InterPro columns only.")
  data.frame(gene_id = character(), sprot_acc = character(),
             sprot_gene = character(), sprot_desc = character(),
             sprot_evalue = character(), best_label = character(),
             stringsAsFactors = FALSE)
}

# `desc` is created in the Figure 4 block; rebuild it here so that this
# block also runs on its own. Without it grepl() is handed NULL, returns
# logical(0), and selects zero rows without raising an error.
if (!"desc" %in% names(lfc)) {
  stopifnot("lfc has no interpro_desc column" =
              "interpro_desc" %in% names(lfc))
  lfc$desc <- ifelse(is.na(lfc$interpro_desc), "", lfc$interpro_desc)
}
if (!exists("ROWS")) {
  ROWS <- unlist(lapply(TPS, function(t) paste(ARMS, t, sep = "_")))
}

mod_table <- function(rx, sort_by, module) {
  sub <- lfc[grepl(rx, lfc$desc), , drop = FALSE]
  if (nrow(sub) == 0L) {
    stop(sprintf("no genes matched the %s module. Check that lfc$interpro_desc
     is populated (%d of %d rows are non-empty) and that the pattern still
     matches the annotation text.", module,
                 sum(nzchar(lfc$desc)), nrow(lfc)), call. = FALSE)
  }
  if (!sort_by %in% names(sub)) {
    stop(sprintf("column '%s' not found in lfc; available group columns: %s",
                 sort_by, paste(intersect(ROWS, names(lfc)), collapse = ", ")),
         call. = FALSE)
  }
  sub <- sub[order(-sub[[sort_by]]), ]          # same ordering as mod_plot()
  out <- data.frame(
    module      = module,
    axis_order  = seq_len(nrow(sub)),           # left-to-right position in panel
    gene_id     = sub$gene_id,
    interpro_desc = sub$desc,
    stringsAsFactors = FALSE)
  out <- merge(out,
               ann[, intersect(c("gene_id", "sprot_acc", "sprot_gene",
                                 "sprot_desc", "sprot_evalue", "best_label"),
                               names(ann))],
               by = "gene_id", all.x = TRUE, sort = FALSE)
  out <- out[order(out$axis_order), ]
  # the twelve group means, in the same order as the heatmap rows
  cbind(out, sub[match(out$gene_id, sub$gene_id), ROWS, drop = FALSE])
}

fig4_tab <- rbind(
  mod_table(REJECT, "Sedimenticola_T1", "Rejection (ubiquitin / autophagy / TIR)"),
  mod_table(ACCEPT, "EnrichCod_T1",     "Symbiosis metabolism (N, sulfide, glycan, DUOX)"))

# Round the expression columns for presentation; keep full precision elsewhere.
num <- intersect(ROWS, names(fig4_tab))
fig4_tab[num] <- lapply(fig4_tab[num], function(x) round(as.numeric(x), 3))

OUTF <- file.path(FIGD, "TableS_Fig4_module_genes.tsv")
write.table(fig4_tab, OUTF, sep = "\t", row.names = FALSE, quote = FALSE,
            na = "")
message(sprintf("Fig 4 table: %d genes (%d rejection, %d symbiosis) -> %s",
                nrow(fig4_tab),
                sum(fig4_tab$module ==
                      "Rejection (ubiquitin / autophagy / TIR)"),
                sum(fig4_tab$module !=
                      "Rejection (ubiquitin / autophagy / TIR)"), OUTF))

# How many genes gained a usable name from Swiss-Prot:
if ("sprot_desc" %in% names(fig4_tab)) {
  named <- sum(!is.na(fig4_tab$sprot_desc) & nzchar(fig4_tab$sprot_desc))
  message(sprintf("  with a Swiss-Prot name: %d/%d", named, nrow(fig4_tab)))
}
