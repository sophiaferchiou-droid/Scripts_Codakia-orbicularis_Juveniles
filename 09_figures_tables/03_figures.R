# ===========================================================================
# Figures 2-5
#   2  size of the host response per arm and time point
#   3  the expression patterns, as log2FC (treatment-responsive ones only)
#   4  the two opposing modules across all twelve groups
#   5  the 68 genes separating the two bacterial exposures at T1
# Requires TableS1 from 01_tables.R, and - for the Figure 4 labels and the
# Figure 4 gene table - gene_annotation_master.tsv from 12_merge_annotation.py.
# ===========================================================================
if (!exists("COL")) {
  .a <- commandArgs(trailingOnly = FALSE)
  .f <- sub("^--file=", "", .a[grep("^--file=", .a)])
  source(file.path(if (length(.f)) dirname(.f) else ".", "00_setup.R"))
}

# --- merged InterProScan + Swiss-Prot annotation ---------------------------
# Used for the Figure 4 axis labels and for the Figure 4 supplementary table.
# Everything still runs without it; labels then fall back to InterPro.
ANN_FILE <- file.path(CSVD, "gene_annotation_master.tsv")
ann <- if (file.exists(ANN_FILE)) {
  read.delim(ANN_FILE, stringsAsFactors = FALSE, quote = "",
             na.strings = c("", "NA"))
} else {
  message("NOTE: ", ANN_FILE, " not found - Figure 4 will use InterPro labels.")
  data.frame(gene_id = character(), sprot_acc = character(),
             sprot_gene = character(), sprot_desc = character(),
             sprot_evalue = character(), best_label = character(),
             stringsAsFactors = FALSE)
}

# A Swiss-Prot name replaces the InterPro domain only when the hit is strong.
# Weak hits are folds, not orthologues: the five OTU-domain genes match vertnin
# at ~31% identity and E ~ 2e-07, which is shared domain architecture and not a
# vertnin orthologue, so they keep a domain-based label.
EVAL_MAX <- 1e-10

# Labels are taken verbatim from one source or the other: a strong Swiss-Prot
# description, otherwise the InterProScan entry name. Nothing is paraphrased or
# inferred. "Vertnin-like, ovarian tumor domain" is the name of InterPro entry
# IPR047273 (CDD cd22791, OTU_VRTN); that entry records that vertnin and some
# subfamily members lack the conserved catalytic residues and may not be active
# deubiquitinases, so no functional label is assigned to those genes here.

# ===========================================================  FIGURE 2
# Fig 2A needs the DE summary, which 01_tables.R writes. Build it if missing
# so this script also works when run on its own.
.s1 <- file.path(OUTD, "TableS1_DE_summary_all_contrasts.csv")
if (!file.exists(.s1)) {
  message("TableS1 not found - running 01_tables.R first")
  .a <- commandArgs(trailingOnly = FALSE)
  .f <- sub("^--file=", "", .a[grep("^--file=", .a)])
  source(file.path(if (length(.f)) dirname(.f) else ".", "01_tables.R"))
}
summ <- read.csv(.s1, stringsAsFactors = FALSE)
vU <- summ[grepl("_vs_Untreated_", summ$contrast), ]
vU$arm <- sub("_vs_Untreated_.*$", "", vU$contrast)
vU$tp  <- sub("^.*_vs_Untreated_", "", vU$contrast)
vU <- vU[vU$arm != "Untreated", ]
vU$arm <- factor(vU$arm, levels = c("CrudeSed", "EnrichCod", "Sedimenticola"))
vU$tp  <- tp_factor(vU$tp)

p2a <- ggplot(vU, aes(tp, up, fill = arm)) +
  geom_col(position = position_dodge(width = .8), width = .72) +
  geom_text(aes(label = ifelse(up > 0, up, ""), colour = arm),
            position = position_dodge(width = .8), vjust = -.35,
            size = 2.1, fontface = "bold", show.legend = FALSE) +
  scale_fill_manual(values = COL, labels = LAB, name = NULL) +
  scale_colour_manual(values = COL, guide = "none") +
  scale_x_discrete(labels = sprintf("%s (day %d)", TPS, DAYS[TPS])) +
  scale_y_continuous(expand = expansion(c(0, .10))) +
  labs(x = NULL,
       y = "genes up vs Untreated\n(padj < 0.05, |log2FC| > 1)",
       title = paste("A   The host response is confined to day 2",
                     "\n     and is largest for Sedimenticola")) +
  theme_codakia() +
  theme(legend.position = "bottom",
        legend.text = element_text(size = 6.8),
        legend.key.height = unit(9, "pt"),
        legend.margin = margin(t = -2),
        legend.box.spacing = unit(4, "pt"))

# counts recomputed from the direct contrast, not hardcoded
.dir1 <- read.csv(file.path(CSVD, "Sed_vs_EnrichCodakia_T1.csv"),
                  stringsAsFactors = FALSE)
.sig  <- .dir1[is_sig(.dir1), ]
d2b <- data.frame(
  lab = factor(c("Sedimenticola\nhigher", "Codakia enrichment\nhigher"),
               levels = c("Codakia enrichment\nhigher", "Sedimenticola\nhigher")),
  n   = c(sum(.sig$log2FoldChange > 0), sum(.sig$log2FoldChange < 0)),
  arm = c("Sedimenticola", "EnrichCod"))
p2b <- ggplot(d2b, aes(n, lab, fill = arm)) +
  geom_col(width = .42) +
  geom_text(aes(label = n, colour = arm), hjust = -.35, size = 2.6,
            fontface = "bold") +
  scale_fill_manual(values = COL, guide = "none") +
  scale_colour_manual(values = COL, guide = "none") +
  scale_x_continuous(limits = c(0, 70), expand = expansion(c(0, .02))) +
  labs(y = NULL, x = "genes, direct contrast at T1",
       title = paste("B   Sedimenticola vs enrichment,",
                     "\n     day 2 only (0 genes at T2/T3)")) +
  theme_codakia() +
  theme(panel.grid.major.y = element_blank(),
        panel.grid.major.x = element_line(colour = "#EFEFEF", linewidth = .25),
        axis.text.y = element_text(size = 6.8))

save_fig((p2a | p2b) + plot_layout(widths = c(1.25, 1)),
         "Fig2_DE_counts", 8.4, 3.4)

# --- the same two panels as standalone files ------------------------------
CAP_2A <- paste0(
  "Genes up-regulated relative to Untreated at the matched time point\n",
  "(padj < 0.05 and |log2FC| > 1).")
CAP_2B <- paste0(
  "Direct contrast between the two bacterial exposures at T1. The same\n",
  "contrast returns no significant genes at T2 or T3.")
save_fig(p2a + labs(caption = CAP_2A), "Fig2A_DE_counts_vs_Untreated", 4.8, 3.6)
save_fig(p2b + labs(caption = CAP_2B), "Fig2B_Sed_vs_Enrich_counts", 4.4, 2.8)

# ===========================================================  FIGURE 3
lfc <- read.csv(file.path(CSVD, "Patterns/pattern_lfc_matrix_vs_UntrT1.csv"),
                stringsAsFactors = FALSE)
GRP <- grep("_T[123]$", names(lfc), value = TRUE)

NAMES <- c(
  P01 = "ubiquitin ligases, DUBs,\nautophagy receptor",
  P02 = "papain peptidases,\ncaveolins (time)",
  P03 = "TIR / NF-kB, E2s,\nbZIP",
  P04 = "Ets & bZIP TFs,\nalt. oxidase",
  P05 = "N transport, alt. oxidase,\nDUOX, hexosamine",
  P06 = "aminoacyl-tRNA ligases,\nHSP chaperones",
  P07 = "BTG, glutamate DH,\noxidoreductases",
  P08 = "glutathione transferases,\nFAD/NAD(P)",
  P09 = "mixed (trough at Sed T1)",
  P10 = "glutathione transferases")

long <- lfc %>%
  select(gene_id, pattern, all_of(GRP)) %>%
  pivot_longer(all_of(GRP), names_to = "group", values_to = "lfc") %>%
  mutate(condition = sub("_T[123]$", "", group),
         timepoint = sub("^.*_", "", group)) %>%
  group_by(pattern, condition, timepoint) %>%
  summarise(lfc = mean(lfc, na.rm = TRUE), .groups = "drop")
long$condition <- arm_factor(long$condition)
long$timepoint <- tp_factor(long$timepoint)

# --- which patterns to show ------------------------------------------------
# Every gene here is differentially expressed somewhere, so patterns cannot be
# filtered on significance. What separates them is whether the trajectory is a
# response to a treatment or something the animals do regardless of exposure:
# some patterns move as far in the untreated arm as in the exposed arms, and
# those describe the time course of the experiment rather than the bacteria.
#
# A pattern is kept when, at some time point, at least one exposed arm departs
# from Untreated T1 by MIN_LFC more than the untreated arm does at that time
# point. KEEP <- "all" restores every pattern; an explicit vector, e.g.
# c("P01","P03","P05"), selects by hand.
KEEP    <- "treatment"
MIN_LFC <- 0.5

if (identical(KEEP, "treatment")) {
  .sel <- long %>%
    tidyr::pivot_wider(id_cols = c(pattern, timepoint),
                       names_from = condition, values_from = lfc) %>%
    mutate(untr = abs(Untreated),
           trt  = pmax(abs(CrudeSed), abs(EnrichCod), abs(Sedimenticola),
                       na.rm = TRUE)) %>%
    group_by(pattern) %>%
    summarise(margin = max(trt - untr, na.rm = TRUE), .groups = "drop")
  keep_ids <- .sel$pattern[.sel$margin >= MIN_LFC]
  message(sprintf("Fig3: %d/%d patterns kept (margin >= %.2f): %s",
                  length(keep_ids), nrow(.sel), MIN_LFC,
                  paste(keep_ids, collapse = ", ")))
  message(sprintf("      dropped: %s",
                  paste(setdiff(.sel$pattern, keep_ids), collapse = ", ")))
} else if (identical(KEEP, "all")) {
  keep_ids <- sort(unique(long$pattern))
} else {
  keep_ids <- KEEP
}
long <- long[long$pattern %in% keep_ids, ]

# Facet strips. A pattern with no entry in NAMES would otherwise produce an
# NA label and a blank strip, so fall back to the bare pattern ID.
nper <- lfc %>% count(pattern) %>% filter(pattern %in% keep_ids)
.miss <- setdiff(nper$pattern, names(NAMES))
if (length(.miss)) {
  message("Fig3: no NAMES entry for ", paste(.miss, collapse = ", "),
          " - using the pattern ID alone.")
}
.strip <- function(p, n) {
  nm <- NAMES[p]
  ifelse(is.na(nm), sprintf("%s  (n=%d)", p, n),
         sprintf("%s  (n=%d)\n%s", p, n, nm))
}
long <- left_join(long, nper, by = "pattern")
long$facet <- factor(.strip(long$pattern, long$n),
                     levels = .strip(nper$pattern, nper$n))

# Layout follows the number of panels retained.
NR3 <- if (length(keep_ids) <= 4) 1 else 2
W3  <- max(5.2, 2.6 * ceiling(length(keep_ids) / NR3) + 0.9)
H3  <- if (NR3 == 1) 3.6 else 4.8

p3 <- ggplot(long, aes(as.integer(timepoint), lfc, colour = condition,
                       shape = condition)) +
  geom_hline(yintercept = 0, colour = "#BBBBBB", linewidth = .25) +
  geom_line(linewidth = .62) + geom_point(size = 1.25) +
  facet_wrap(~ facet, nrow = NR3) +
  scale_colour_manual(values = COL, labels = LAB, name = NULL) +
  scale_shape_manual(values = SHP, labels = LAB, name = NULL) +
  scale_x_continuous(breaks = 1:3, labels = TPS) +
  labs(x = NULL, y = "mean log2FC vs Untreated T1",
       title = paste("Expression patterns across treatments and time",
                     "(log2 fold change relative to Untreated at day 2)")) +
  theme_codakia() +
  theme(legend.position = "bottom", legend.text = element_text(size = 7),
        panel.spacing = unit(7, "pt"),
        strip.text = element_text(face = "bold", hjust = 0, size = 6.6),
        strip.background = element_blank())
save_fig(p3, "Fig3_pattern_trajectories_log2FC", W3, H3)

# ===========================================================  FIGURE 4
# Module membership is defined on the InterProScan text and is unchanged by
# the Swiss-Prot annotation; only the printed labels differ.
REJECT <- paste0("E3 ubiquitin|RING finger E3|RBR family|Ubiquitin-conjugating|",
                 "ovarian tumor|Vertnin|[Aa]utophagy|Toll/interleukin-1|NF-kappa")
ACCEPT <- paste0("Alternative oxidase|Ammonium|urea transporter|",
                 "Nitrate transporter|Glutamine [Ss]ynthetase|Dual oxidase|",
                 "Glucosamine-fructose|Netrin|UNC5|[Hh]aem peroxidase")

lfc$desc <- ifelse(is.na(lfc$interpro_desc), "", lfc$interpro_desc)
ROWS <- unlist(lapply(TPS, function(t) paste(ARMS, t, sep = "_")))

# Genes of a module, in heatmap order, with the display label resolved.
mod_genes <- function(rx, sort_by, module) {
  d <- lfc[grepl(rx, lfc$desc), , drop = FALSE]
  if (nrow(d) == 0L)
    stop(sprintf("no genes matched the %s module (%d of %d rows have a ",
                 module, sum(nzchar(lfc$desc)), nrow(lfc)),
         "non-empty interpro_desc)", call. = FALSE)
  if (!sort_by %in% names(d))
    stop(sprintf("column '%s' not in lfc; group columns present: %s",
                 sort_by, paste(intersect(ROWS, names(lfc)), collapse = ", ")),
         call. = FALSE)
  d <- d[order(-d[[sort_by]]), ]

  # sprot_desc, not best_label: best_label appends the gene symbol, and a
  # description that itself contains brackets - "E3 ubiquitin-protein ligase
  # Su(dx)" - cannot be stripped back reliably. Taking sprot_desc keeps the
  # label exactly as Swiss-Prot or InterProScan wrote it.
  i   <- match(d$gene_id, ann$gene_id)
  ev  <- suppressWarnings(as.numeric(ann$sprot_evalue[i]))
  nm  <- ann$sprot_desc[i]
  lab <- ifelse(!is.na(nm) & nzchar(nm) & !is.na(ev) & ev <= EVAL_MAX,
                nm, d$desc)

  d$module    <- module
  d$sprot_acc <- ann$sprot_acc[i]
  d$sprot_gene<- ann$sprot_gene[i]
  d$sprot_desc<- ann$sprot_desc[i]
  d$sprot_evalue <- ann$sprot_evalue[i]
  d$label     <- lab
  d$lab       <- factor(make.unique(lab), levels = make.unique(lab))
  d
}

mod_plot <- function(d, title) {
  L <- d %>% select(lab, all_of(ROWS)) %>%
    pivot_longer(all_of(ROWS), names_to = "group", values_to = "lfc")
  L$group <- factor(L$group, levels = rev(ROWS))
  ggplot(L, aes(lab, group, fill = lfc)) +
    geom_tile() +
    scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                         midpoint = 0, limits = c(-3.5, 3.5),
                         oob = scales::squish,
                         name = "log2FC vs\nUntreated T1") +
    scale_x_discrete(labels = function(x) sub("\\.[0-9]+$", "", x)) +
    scale_y_discrete(labels = function(x)
      paste0(LAB[sub("_T[123]$", "", x)], "  ", sub("^.*_", "", x))) +
    labs(x = NULL, y = NULL, title = title) +
    theme_codakia() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 5.2),
          axis.text.y = element_text(size = 6,
                                     colour = rev(unname(COL[sub("_T[123]$", "", ROWS)]))),
          panel.grid = element_blank(), axis.line = element_blank(),
          axis.ticks = element_blank(),
          legend.key.width = unit(7, "pt"),
          legend.title = element_text(size = 6),
          legend.text = element_text(size = 5.6))
}

d4a <- mod_genes(REJECT, "Sedimenticola_T1",
                 "Rejection (ubiquitin / autophagy / TIR)")
d4b <- mod_genes(ACCEPT, "EnrichCod_T1",
                 "Symbiosis metabolism (N, sulfide, glycan, DUOX)")

p4a <- mod_plot(d4a, "Rejection module\n(ubiquitin / autophagy / TIR)")
p4b <- mod_plot(d4b,
                "Symbiosis-metabolism module\n(N transport, sulfide, glycan, DUOX)")
save_fig((p4a | p4b) + plot_layout(widths = c(nrow(d4a), nrow(d4b)),
                                   guides = "collect"),
         "Fig4_opposing_modules", 12.6, 6.4)

# --- supplementary table: the module genes, in heatmap column order --------
fig4_tab <- rbind(d4a, d4b) %>%
  mutate(axis_order = ave(seq_along(module), module, FUN = seq_along)) %>%
  select(module, axis_order, gene_id, label, interpro_desc = desc,
         sprot_acc, sprot_gene, sprot_desc, sprot_evalue, all_of(ROWS))
fig4_tab[ROWS] <- lapply(fig4_tab[ROWS], function(x) round(as.numeric(x), 3))
write.table(fig4_tab, file.path(FIGD, "TableS_Fig4_module_genes.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE, na = "")
message(sprintf("Fig4 table: %d genes (%d rejection, %d symbiosis); %d labelled from Swiss-Prot",
                nrow(fig4_tab), nrow(d4a), nrow(d4b),
                sum(rbind(d4a, d4b)$label != rbind(d4a, d4b)$desc)))

# ===========================================================  FIGURE 5
cls  <- read.csv(file.path(CSVD, "sed_vs_enrich_T1_classified.csv"),
                 stringsAsFactors = FALSE)
CLSL <- c("Sedimenticola-specific" = "Sedimenticola-specific",
          "EnrichmentCodakia" = "Codakia enrichment-specific",
          "neither treatment vs Untreated" = "neither arm alone")
CLSC <- c("Sedimenticola-specific" = unname(COL["Sedimenticola"]),
          "EnrichmentCodakia" = unname(COL["EnrichCod"]),
          "neither treatment vs Untreated" = "#BBBBBB")
cls$Treatment <- factor(cls$Treatment, levels = names(CLSL))

LABELME <- data.frame(
  gene_id = c("g18062", "g14459", "g2946", "g10643", "g95", "g14205",
              "g7357", "g18742"),
  # Callouts use the same verbatim annotation as Figure 4: Swiss-Prot where the
  # hit is strong, otherwise the InterProScan entry name.
  text = c("RBR E3 ligase", "NEDD8-conjugating enzyme Ubc12", "RING E3 ligase",
           "Vertnin-like, ovarian tumor domain", "Toll-like receptor Tollo",
           "sequestosome-1", "alternative oxidase", "ammonium transporter"),
  nx = c(1.6, 1.6, 1.6, 1.6, 1.6, 1.6, 2.6, 1.1),
  ny = c(3.9, 3.0, 2.45, 2.1, 2.7, 1.0, -0.5, -0.8),
  stringsAsFactors = FALSE)
LABELME <- merge(LABELME, cls[, c("gene_id", "lfc_enr_vs_unt",
                                  "lfc_sed_vs_unt")], by = "gene_id")

p5 <- ggplot(cls, aes(lfc_enr_vs_unt, lfc_sed_vs_unt)) +
  geom_hline(yintercept = 0, colour = "#DDDDDD", linewidth = .25) +
  geom_vline(xintercept = 0, colour = "#DDDDDD", linewidth = .25) +
  geom_abline(slope = 1, intercept = 0, linetype = "22",
              colour = "#CCCCCC", linewidth = .3) +
  geom_segment(data = LABELME,
               aes(x = lfc_enr_vs_unt, y = lfc_sed_vs_unt, xend = nx, yend = ny),
               colour = "#AAAAAA", linewidth = .22) +
  geom_point(aes(colour = Treatment), size = 1.5) +
  geom_text(data = LABELME, aes(nx, ny, label = text), size = 1.95,
            hjust = 0, nudge_x = .06, colour = "#333333") +
  scale_colour_manual(values = CLSC, labels = CLSL, name = NULL) +
  coord_equal(xlim = c(-4.2, 4.2), ylim = c(-4.2, 4.2)) +
  labs(x = "log2FC  Codakia enrichment vs Untreated  (day 2)",
       y = "log2FC  Sedimenticola vs Untreated  (day 2)",
       title = paste("Genes separating the two bacterial exposures at day 2",
                     "\n(68 genes, padj < 0.05 and |log2FC| > 1 in the",
                     "direct contrast)")) +
  theme_codakia() + legend_inside(.98, .02, c(1, 0)) +
  theme(legend.text = element_text(size = 6.6),
        panel.grid.major.x = element_line(colour = "#F5F5F5", linewidth = .25))
save_fig(p5, "Fig5_Sed_vs_Enrich_T1", 5.9, 5.6)
