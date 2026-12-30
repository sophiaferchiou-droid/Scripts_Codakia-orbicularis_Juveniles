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

# --------------------------------------------------------------------------
# Pattern selection.
#
# Every gene in this matrix is differentially expressed somewhere, so the
# patterns cannot be filtered on significance as such. What separates them is
# whether the trajectory is a response to a treatment or a change the animals
# undergo regardless of exposure: some patterns move just as far in the
# untreated arm as in the exposed arms, and those describe the time course of
# the experiment rather than the bacteria.
#
# A pattern is retained when, at some time point, at least one exposed arm
# departs from Untreated T1 by MIN_LFC more than the untreated arm does at the
# same time point. Set KEEP <- "all" to restore the original ten-panel figure,
# or give an explicit vector, e.g. KEEP <- c("P01", "P03", "P05").
KEEP    <- "treatment"   # "treatment" | "all" | c("P01","P03",...)
MIN_LFC <- 0.5

if (identical(KEEP, "treatment")) {
  sel <- long %>%
    tidyr::pivot_wider(id_cols = c(pattern, timepoint),
                       names_from = condition, values_from = lfc) %>%
    mutate(untr = abs(Untreated),
           trt  = pmax(abs(CrudeSed), abs(EnrichCod), abs(Sedimenticola),
                       na.rm = TRUE)) %>%
    group_by(pattern) %>%
    summarise(margin = max(trt - untr, na.rm = TRUE), .groups = "drop")
  keep_ids <- sel$pattern[sel$margin >= MIN_LFC]
  message(sprintf("Fig3: keeping %d/%d patterns (margin >= %.2f): %s",
                  length(keep_ids), nrow(sel), MIN_LFC,
                  paste(keep_ids, collapse = ", ")))
  message(sprintf("      dropped: %s",
                  paste(setdiff(sel$pattern, keep_ids), collapse = ", ")))
} else if (identical(KEEP, "all")) {
  keep_ids <- sort(unique(long$pattern))
} else {
  keep_ids <- KEEP
}
long <- long[long$pattern %in% keep_ids, ]
# --------------------------------------------------------------------------

nper <- lfc %>% count(pattern) %>% filter(pattern %in% keep_ids)
long <- left_join(long, nper, by = "pattern")
long$facet <- factor(sprintf("%s  (n=%d)\n%s", long$pattern, long$n,
                             NAMES[long$pattern]),
                     levels = sprintf("%s  (n=%d)\n%s", nper$pattern, nper$n,
                                      NAMES[nper$pattern]))

# Panels are laid out on one row up to four patterns, two rows beyond that,
# and the figure width follows the number retained.
NR <- if (length(keep_ids) <= 4) 1 else 2
W  <- max(5.2, 2.5 * ceiling(length(keep_ids) / NR) + 0.9)
H  <- if (NR == 1) 3.4 else 4.8

p3 <- ggplot(long, aes(as.integer(timepoint), lfc, colour = condition,
                       shape = condition)) +
  geom_hline(yintercept = 0, colour = "#BBBBBB", linewidth = .25) +
  geom_line(linewidth = .62) + geom_point(size = 1.25) +
  facet_wrap(~ facet, nrow = NR, scales = "free_y") +
  scale_colour_manual(values = COL, labels = LAB, name = NULL) +
  scale_shape_manual(values = SHP, labels = LAB, name = NULL) +
  scale_x_continuous(breaks = 1:3, labels = TPS) +
  labs(x = NULL, y = "mean log2FC vs Untreated T1",
       title = paste("Expression patterns across treatments and time",
                     "(log2 fold change relative to Untreated at day 2)"),
       caption = paste0(
         "Patterns whose trajectory is no larger in any exposed arm than in ",
         "the untreated arm are not shown; these describe\nchange over the ",
         "course of the experiment rather than a response to bacterial ",
         "exposure.")) +
  theme_codakia() +
  theme(legend.position = "bottom", legend.text = element_text(size = 7),
        panel.spacing = unit(7, "pt"))
save_fig(p3, "Fig3_pattern_trajectories_log2FC", W, H)
