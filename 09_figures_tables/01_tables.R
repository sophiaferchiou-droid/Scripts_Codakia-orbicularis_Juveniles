# ===========================================================================
# Tables S1-S5 and the supplementary workbook.
#   S1  DE summary across all contrasts
#   S2  union of DE genes x contrasts
#   S3  pattern characterisation with VERIFIED gene sets
#   S4  gene set x pattern grid
#   S5  gene-level set membership, so every count is traceable
# ===========================================================================
if (!exists("COL")) {
  .a <- commandArgs(trailingOnly = FALSE)
  .f <- sub("^--file=", "", .a[grep("^--file=", .a)])
  source(file.path(if (length(.f)) dirname(.f) else ".", "00_setup.R"))
}

# ---------------------------------------------------------------- S1, S2
files <- list.files(CSVD, pattern = "\\.csv$", full.names = TRUE)
files <- files[!grepl("sed_vs_enrich_(summary|T1_classified)", files)]

res <- list()
for (f in files) {
  nm <- sub("\\.annotated\\.csv$|\\.csv$", "", basename(f))
  d  <- read.csv(f, stringsAsFactors = FALSE)
  if (!"log2FoldChange" %in% names(d)) next
  res[[nm]] <- d
}
if (!length(res))
  stop("No DESeq2 contrast CSVs found in:\n  ", CSVD, "\n\n",
       "That directory should hold ~20 files such as ",
       "Sedimenticola_vs_Untreated_T1.annotated.csv.\n",
       "If the path above looks wrong, set CODAKIA_BASE to the 'reproduce' ",
       "folder; if it looks right,\nthe bundled data/ folder is incomplete.",
       call. = FALSE)
message("loaded ", length(res), " contrasts")

block_of <- function(n) {
  if (grepl("^Sed_vs_Enrich", n))     return("1_direct_Sed_vs_Enrich")
  if (grepl("_vs_Untreated_", n))     return("2_treatment_vs_Untreated")
  if (grepl("_T[23]_vs_T1$", n))      return("3_time_within_arm")
  "4_other"
}

summ <- do.call(rbind, lapply(names(res), function(nm) {
  d <- res[[nm]]; s <- d[is_sig(d), ]
  data.frame(contrast = nm, tested = nrow(d), sig = nrow(s),
             up   = sum(s$log2FoldChange > 0),
             down = sum(s$log2FoldChange < 0),
             sig_padj_only = sum(!is.na(d$padj) & d$padj < ALPHA),
             median_abs_lfc = if (nrow(s)) round(median(abs(s$log2FoldChange)), 2) else NA,
             max_abs_lfc    = if (nrow(s)) round(max(abs(s$log2FoldChange)), 2) else NA,
             block = block_of(nm), stringsAsFactors = FALSE)
}))
summ <- summ[order(summ$block, summ$contrast), ]
write.csv(summ, file.path(OUTD, "TableS1_DE_summary_all_contrasts.csv"),
          row.names = FALSE)
message("\n== DE summary ==")
print(summ[, c("block", "contrast", "tested", "sig", "up", "down",
               "sig_padj_only")], row.names = FALSE)

# union matrix
long <- do.call(rbind, lapply(names(res), function(nm) {
  d <- res[[nm]]; s <- d[is_sig(d), ]
  if (!nrow(s)) return(NULL)
  data.frame(gene_id = s$gene_id, contrast = nm,
             lfc = round(s$log2FoldChange, 3), stringsAsFactors = FALSE)
}))
U <- tidyr::pivot_wider(long, names_from = contrast, values_from = lfc)
ann_src <- res[["Sedimenticola_vs_Untreated_T1"]]
ann <- ann_src[!duplicated(ann_src$gene_id),
               c("gene_id", "db", "accession", "description",
                 "interpro", "interpro_desc")]
U <- merge(U, ann, by = "gene_id", all.x = TRUE)
ctr <- intersect(names(U), names(res))
U$n_contrasts <- rowSums(!is.na(U[, ctr, drop = FALSE]))
front <- c("gene_id", "n_contrasts", "interpro_desc", "description",
           "interpro", "db", "accession")
U <- U[order(-U$n_contrasts), c(front, setdiff(names(U), front))]
write.csv(U, file.path(OUTD, "TableS2_DE_gene_union_matrix.csv"),
          row.names = FALSE)
message("\nunion of DE genes across all contrasts: ", nrow(U))

# ---------------------------------------------------------------- S3-S5
# VERIFIED gene sets. The original pattern_summary.csv used the regex 'Pelle',
# which matches 'pro-PELLE-r': every beta-propeller in the genome was counted
# as an IRAK/Pelle kinase. These patterns are anchored and word-safe.
SETS <- c(
  E3_ubiquitin_ligase = "E3 ubiquitin|RING finger E3|RBR family|U-box|HECT",
  E2_conjugating      = "Ubiquitin-conjugating enzyme",
  Deubiquitinase_OTU  = "ovarian tumor|Vertnin|[Dd]eubiquit",
  Autophagy           = "[Aa]utophagy",
  TRAF_strict         = "TNF receptor-associated factor",
  MyD88_IRAK_strict   = "MyD88|Interleukin-1 receptor-associated kinase",
  TIR_Toll            = "Toll/interleukin-1 receptor|Toll-like receptor",
  NFkB_module         = "NF-kappa",
  bZIP_AP1_CREB       = "[Bb]asic-leucine zipper|AP-1|CREB|C/EBP|cAMP-responsive",
  Ets_TF              = "Ets domain",
  Nitrogen_metabolism = paste0("Ammonium|urea transporter|Nitrate transporter|",
                               "Glutamine [Ss]ynthetase|Glutamate dehydrogenase|",
                               "Asparagine [Ss]ynthetase"),
  Sulfide_alt_oxidase = "Alternative oxidase",
  Hexosamine_glycan   = "Glucosamine-fructose-6-phosphate|chitin-binding|Cellulose/chitin",
  Epithelial_ROS      = "Dual oxidase|[Hh]aem peroxidase|peroxidase",
  Glutathione_ROS_def = "Glutathione|FAD/NAD\\(P\\)-binding",
  Aminoacyl_tRNA      = "aminoacyl|tRNA ligase|tRNA synthetase",
  HSP_chaperone       = "Heat shock|[Cc]haperone|J-domain",
  Papain_cathepsin    = "Papain|Peptidase C1A|Cathepsin",
  Translation_factors = paste0("translation initiation|[Ee]longation factor|eIF|",
                               "[Rr]ibosomal protein|RLI1"),
  Complement_TEP      = "[Cc]omplement|thioester",
  Netrin_UNC5         = "Netrin|UNC5")

m   <- read.csv(file.path(CSVD, "Patterns/pattern_membership.csv"),
                stringsAsFactors = FALSE)
lfc <- read.csv(file.path(CSVD, "Patterns/pattern_lfc_matrix_vs_UntrT1.csv"),
                stringsAsFactors = FALSE)
GRP <- grep("_T[123]$", names(lfc), value = TRUE)
desc <- ifelse(is.na(m$interpro_desc), "", m$interpro_desc)

hits <- lapply(SETS, function(rx) m$gene_id[grepl(rx, desc)])

pats <- sort(unique(m$pattern))
P <- do.call(rbind, lapply(pats, function(p) {
  sub <- m[m$pattern == p, ]
  L   <- lfc[lfc$pattern == p, GRP, drop = FALSE]
  mu  <- colMeans(L, na.rm = TRUE)
  t1  <- function(a) round(unname(mu[paste0(a, "_T1")]), 2)
  sets <- vapply(names(hits), function(k)
            length(intersect(hits[[k]], sub$gene_id)), integer(1))
  sets <- sets[sets > 0]
  dd <- sort(table(sub$interpro_desc[!is.na(sub$interpro_desc)]),
             decreasing = TRUE)
  data.frame(
    pattern = p, n = nrow(sub),
    peak_group = names(which.max(mu)),   peak_lfc = round(max(mu), 2),
    trough_group = names(which.min(mu)), trough_lfc = round(min(mu), 2),
    T1_Untreated = t1("Untreated"), T1_CrudeSed = t1("CrudeSed"),
    T1_EnrichCod = t1("EnrichCod"), T1_Sedimenticola = t1("Sedimenticola"),
    verified_sets = if (length(sets))
      paste(sprintf("%s=%d", names(sets), sets), collapse = "; ") else "-",
    top_domains = paste(utils::head(names(dd), 4), collapse = "; "),
    stringsAsFactors = FALSE)
}))
write.csv(P, file.path(OUTD, "TableS3_pattern_characterisation_corrected.csv"),
          row.names = FALSE)
message("\n== corrected pattern characterisation ==")
print(P[, c("pattern", "n", "peak_group", "peak_lfc", "T1_Untreated",
            "T1_CrudeSed", "T1_EnrichCod", "T1_Sedimenticola")],
      row.names = FALSE)
message("\n== verified set membership ==")
for (i in seq_len(nrow(P)))
  message(sprintf("  %s (n=%3d)  %s", P$pattern[i], P$n[i], P$verified_sets[i]))

grid <- t(sapply(hits, function(gl)
  sapply(pats, function(p) length(intersect(gl, m$gene_id[m$pattern == p])))))
colnames(grid) <- pats
grid <- as.data.frame(grid)
grid$total <- rowSums(grid)
grid <- grid[grid$total > 0, ][order(-grid$total[grid$total > 0]), ]
write.csv(grid, file.path(OUTD, "TableS4_geneset_by_pattern_grid.csv"))
message("\n== gene set x pattern grid ==")
print(grid)

S5 <- do.call(rbind, lapply(names(hits), function(k) {
  g <- hits[[k]]
  if (!length(g)) return(NULL)
  i <- match(g, m$gene_id)
  data.frame(gene_set = k, gene_id = g, pattern = m$pattern[i],
             interpro_desc = m$interpro_desc[i], stringsAsFactors = FALSE)
}))
S5 <- S5[order(S5$gene_set, S5$pattern), ]
write.csv(S5, file.path(OUTD, "TableS5_geneset_membership_verified.csv"),
          row.names = FALSE)

# the contamination, quantified
message("\n== what the original 'TRAF_MyD88_IRAK' set actually contained ==")
bad  <- m[grepl("propeller|Death-like", desc), ]
good <- m[grepl(paste(SETS["TRAF_strict"], SETS["MyD88_IRAK_strict"],
                      sep = "|"), desc), ]
message("  beta-propeller / death-like genes wrongly matched: ", nrow(bad))
message("  genuine TRAF / MyD88 / IRAK genes in any pattern:  ", nrow(good))
for (i in seq_len(nrow(good)))
  message(sprintf("    %s  %s  %s", good$gene_id[i], good$pattern[i],
                  good$interpro_desc[i]))

# ---------------------------------------------------------------- workbook
if (requireNamespace("openxlsx", quietly = TRUE)) {
  wb <- openxlsx::createWorkbook()
  add <- function(nm, df) {
    nm <- substr(nm, 1, 31)
    openxlsx::addWorksheet(wb, nm); openxlsx::writeData(wb, nm, df)
  }
  add("S1_DE_summary", summ); add("S2_DE_union", U)
  for (nm in sort(names(res))) {
    d <- res[[nm]]; s <- d[is_sig(d), ]
    if (!nrow(s)) next
    s <- s[order(s$padj), ]
    sheet <- gsub("_vs_Untreated_", "_vU_", nm)
    sheet <- gsub("Sedimenticola", "Sed", gsub("EnrichCod", "Enr", sheet))
    add(sheet, s)
  }
  add("S_pattern_membership", m); add("S_pattern_lfc_matrix", lfc)
  add("S_SedvsEnr_T1_classified",
      read.csv(file.path(CSVD, "sed_vs_enrich_T1_classified.csv")))
  for (f in list.files(file.path(CSVD, "GO"), "\\.csv$", full.names = TRUE)) {
    nm <- sub("_GO\\.csv$", "", basename(f))
    nm <- gsub("_vs_Untreated", "_vU", nm)
    nm <- gsub("Sedimenticola", "Sed", gsub("EnrichCod", "Enr", nm))
    add(paste0("GO_", nm), read.csv(f))
  }
  openxlsx::saveWorkbook(wb, file.path(OUTD, "Supplementary_Tables.xlsx"),
                         overwrite = TRUE)
  message("\nworkbook -> ", file.path(OUTD, "Supplementary_Tables.xlsx"))
} else {
  message("\nopenxlsx not installed - CSVs written, workbook skipped.")
}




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

mod_table <- function(rx, sort_by, module) {
  sub <- lfc[grepl(rx, lfc$desc), ]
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


