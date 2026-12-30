# ===========================================================================
# Figure 1  -  symbiont establishment
#   A  endolucinida genome coverage, with the adult samples as a reference
#      ladder showing what a fully established population looks like
#   B  focused mapping against the Sedimenticola genome (the rejected inoculum)
# Also FigS1: the same story expressed as read counts.
# ===========================================================================
if (!exists("COL")) {
  .a <- commandArgs(trailingOnly = FALSE)
  .f <- sub("^--file=", "", .a[grep("^--file=", .a)])
  source(file.path(if (length(.f)) dirname(.f) else ".", "00_setup.R"))
}

aud <- read.delim(file.path(AUD, "symbiont_mapping_audit_v2.tsv"),
                  stringsAsFactors = FALSE)
aud <- aud[!is.na(aud$sample) & aud$sample != "", ]
mrg <- read.csv(file.path(AUD, "merged_audit.csv"), stringsAsFactors = FALSE)

juv <- mrg[mrg$condition %in% ARMS, ]
juv$condition <- arm_factor(juv$condition)
juv$timepoint <- tp_factor(juv$timepoint)

# Panel A now reports deduplicated READ COUNTS rather than genome coverage.
# The positive-control reference is therefore also a read count.
pc  <- mean(aud$dedup_primary[grepl("^PosCtrl", aud$condition)])

means <- juv %>% group_by(condition, timepoint) %>%
  summarise(reads   = mean(dedup_primary),
            breadth = mean(breadth_pct),
            perM    = mean(dedup_per_M_host), .groups = "drop")

# Replicates sit exactly on their time point (no horizontal dodge), so the
# points line up with the axis ticks. Slight transparency keeps overlapping
# replicates readable.
juv$xj <- as.integer(juv$timepoint)

# The adult positive controls are plotted as individual points at a fourth x
# position rather than as a reference line, so that they sit on the same axis
# as the juveniles and the full range of the assay is visible.
PCS <- aud[grepl("^PosCtrl", aud$condition), ]
PCS$xj <- 4

pA <- ggplot() +
  geom_line(data = means, aes(as.integer(timepoint), reads,
                              colour = condition), linewidth = .65) +
  geom_point(data = juv, aes(xj, dedup_primary, colour = condition,
                             shape = condition), size = 1.4, alpha = .85) +
  geom_point(data = PCS, aes(xj, dedup_primary), colour = "#000000",
             shape = 8, size = 1.8, stroke = .5) +
  annotate("segment", x = 3.5, xend = 3.5, y = 1, yend = 6e6,
           colour = "#DDDDDD", linewidth = .3) +
  scale_colour_manual(values = COL, labels = LAB, name = NULL) +
  scale_shape_manual(values = SHP, labels = LAB, name = NULL) +
  # Ticks are placed at the decades and labelled with the exponent alone, so
  # the axis reads 0-6 for 10^0 to 10^6. The data are not transformed; only the
  # tick labels change. For superscript labels (10^0, 10^1, ...) instead,
  # replace the labels argument with: labels = scales::label_log()
  scale_y_log10(limits = c(1, 6e6), breaks = 10^(0:6),
                labels = as.character(0:6)) +
  scale_x_continuous(breaks = 1:4, limits = c(.7, 4.35),
                     labels = c(TP_LAB, "Adult gill\n(positive control)")) +
  labs(x = NULL,
       y = expression(atop("Ca. Thiodiazotropha endolucinida",
                           "deduplicated reads (" * log[10] * ")"))) +
  theme_codakia() +
  theme(legend.position = "bottom",
        legend.text = element_text(size = 6.8),
        legend.key.height = unit(9, "pt"),
        legend.margin = margin(t = -2),
        legend.box.spacing = unit(4, "pt"))

SED <- read.delim(file.path(AUD, "sedimenticola_focused_mapping.tsv"),
                  stringsAsFactors = FALSE)
SED$timepoint <- tp_factor(SED$timepoint)
SED$value <- SED$breadth_pct
SED$reads <- ifelse(SED$arm == "Sedimenticola arm", SED$mapped_reads, NA)

# Panel B now shows MAPPED READS rather than % genome covered: the breadth
# values are so small that the bars were uninformative. Both arms are labelled
# directly on the bars, so no legend is needed.
SED$lab <- format(SED$mapped_reads, big.mark = ",", trim = TRUE)

pB <- ggplot(SED, aes(timepoint, mapped_reads, fill = arm)) +
  geom_col(position = position_dodge(width = .78), width = .72) +
  geom_text(aes(label = lab, colour = arm),
            position = position_dodge(width = .78), vjust = -0.45,
            size = 2.1, fontface = "bold", show.legend = FALSE) +
  # arm identification as direct coloured text, not a legend box
  annotate("text", x = 3.42, y = 1860, label = "Sedimenticola arm",
           colour = unname(COL["Sedimenticola"]), size = 2.1,
           fontface = "bold", hjust = 1) +
  annotate("text", x = 3.42, y = 1720, label = "Untreated arm",
           colour = unname(COL["Untreated"]), size = 2.1, hjust = 1) +
  scale_fill_manual(values = c("Sedimenticola arm" = unname(COL["Sedimenticola"]),
                               "Untreated arm" = unname(COL["Untreated"])),
                    guide = "none") +
  scale_colour_manual(values = c("Sedimenticola arm" = unname(COL["Sedimenticola"]),
                                 "Untreated arm" = unname(COL["Untreated"])),
                      guide = "none") +
  scale_x_discrete(labels = TP_LAB) +
  scale_y_continuous(limits = c(0, 1950), expand = expansion(c(0, .02)),
                     labels = comma) +
  labs(x = NULL, y = "reads mapped to the Sedimenticola genome",
       title = paste("B   The inoculated Sedimenticola is detected at",
                     "\n     day 2 and cleared thereafter")) +
  theme_codakia()

CAP1 <- paste0(
  "A: deduplicated reads assigned to the Ca. Thiodiazotropha endolucinida ",
  "genome; points are biological replicates, lines group means.\n",
  "Black asterisks are the two adult gill positive controls, assayed and ",
  "processed identically.\n",
  "B: reads mapped against the Sedimenticola genome alone (bowtie2 ",
  "end-to-end, MAPQ>=20), mean of three replicates per group.")

fig1 <- (pA | pB) + plot_layout(widths = c(1.45, 1)) +
  plot_annotation(caption = CAP1,
                  theme = theme(plot.caption = element_text(
                    colour = "#666666", hjust = 0, size = 6.4),
                    plot.caption.position = "plot"))
save_fig(fig1, "Fig1_symbiont_establishment", 9.4, 4.4)

pA
pB

# --- the same two panels as standalone files ------------------------------
CAP_A <- paste0(
  "Deduplicated reads assigned to the Ca. Thiodiazotropha endolucinida ",
  "genome; points are biological\nreplicates, lines group means. Black ",
  "asterisks are the two adult gill positive controls (1,532,852 and\n",
  "4,400,124 reads), which establish what an established symbiosis returns ",
  "on the same assay. Library depth is\ncomparable across samples (mean 13.1 ",
  "million read pairs, SD 1.4).")
CAP_B <- paste0(
  "Reads mapped against the Sedimenticola genome alone (bowtie2 end-to-end, ",
  "MAPQ>=20),\nmean of three biological replicates per group.")

save_fig(pA + labs(caption = CAP_A), "Fig1A_symbiont_load", 5.8, 4.6)
save_fig(pB + labs(caption = CAP_B), "Fig1B_sedimenticola_clearance", 4.6, 4.2)

# ------------------------------------------------------------------ FigS1
# FigS1 now shows coverage breadth, the view panel A used to carry.
pS <- ggplot() +
  geom_line(data = means, aes(as.integer(timepoint), breadth, colour = condition),
            linewidth = .65) +
  geom_point(data = juv, aes(xj, breadth_pct, colour = condition,
                             shape = condition), size = 1.3) +
  scale_colour_manual(values = COL, labels = LAB, name = NULL) +
  scale_shape_manual(values = SHP, labels = LAB, name = NULL) +
  scale_y_log10(labels = comma) +
  scale_x_continuous(breaks = 1:3, labels = TP_LAB, limits = c(.8, 3.2)) +
  labs(x = NULL,
       y = "Ca. Thiodiazotropha endolucinida\ngenome covered (%, log scale)",
       title = "Native symbiont load, expressed as genome coverage",
       caption = paste("Alternative view of Fig. 1A. Percentage of the 4.49 Mb",
                       "endolucinida genome covered at >=1x by reads with\n",
                       "MAPQ >= 20. Coverage is independent of library size;",
                       "the two-tier separation is the same as for read counts.")) +
  theme_codakia() + theme(legend.position = "bottom",
                          legend.text = element_text(size = 6.6))
save_fig(pS, "FigS1_symbiont_coverage", 5.2, 4.2)

pS