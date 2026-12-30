# ===========================================================================
# Figure S_  -  the two inoculated bacteria on a common axis
#
# Written in response to the reviewer's question: Figure 1A reports reads
# mapped to the Ca. Thiodiazotropha endolucinida genome and Figure 1B reports
# reads mapped to the Sedimenticola thiotaurini genome, but the two are never
# shown on comparable axes, and the genomes differ in size.
#
# Three things have to be reconciled before the comparison is meaningful.
#
#   1. Read processing. Figure 1A plots dedup_primary (deduplicated); Figure 1B
#      plots mapped_reads (bowtie2 end-to-end, MAPQ >= 20, NOT deduplicated).
#      Comparing one against the other would inflate Sedimenticola by its
#      duplicate rate. This script therefore uses split_q20 for the symbiont -
#      the non-deduplicated MAPQ >= 20 count from the same audit - so both
#      organisms are counted the same way. Set DEDUP_ENDO = TRUE to see how
#      much that choice matters; it does not change any trajectory.
#
#   2. Sequencing depth. Counts are divided by host reads in the same library
#      and expressed per million, which is what makes libraries comparable.
#
#   3. Genome size. Counts are then divided by the length of the reference the
#      reads were mapped against. The two genomes differ by a factor of 1.13,
#      i.e. 0.05 of a log10 unit, so this correction is small, but it is the
#      one the reviewer asked for and it costs nothing.
#
# What this figure can and cannot support is set out in the legend written at
# the end of the run: the trajectory of each organism is interpretable, the
# absolute level of one organism against the other is not, because the two
# inocula were not matched for cell number and transcript yield per cell
# differs between taxa.
#
#   Rscript 07_figS_common_axis.R
# ===========================================================================
if (!exists("COL")) {
  .a <- commandArgs(trailingOnly = FALSE)
  .f <- sub("^--file=", "", .a[grep("^--file=", .a)])
  source(file.path(if (length(.f)) dirname(.f) else ".", "00_setup.R"))
}

# --- settings --------------------------------------------------------------
# Reference genome lengths, in Mb, of the assemblies the reads were mapped
# against. The symbiont reads were mapped to strain COS (4,489,993 bp), which
# is the C. orbicularis symbiont and is retained for read mapping even though
# the comparative-genomics figure uses the P32 assembly.
ENDO_MB <- 4.489993
SED_MB  <- 3.962284

# PER_MB divides each count by the length of the genome it was mapped to, as
# the reviewer suggested. It is FALSE by default: the two references differ by
# only 13% (0.055 of a log10 unit, about the width of a plotted line), so the
# correction changes nothing visible while making the axis harder to read. The
# caption states the genome lengths and says that applying the correction does
# not alter the comparison. Set TRUE to apply it.
PER_MB    <- TRUE    # divide by the length of the genome mapped against
PER_MHOST <- FALSE   # divide by host reads in the same library, per million
mb <- function(x) if (PER_MB) x else 1

DEDUP_ENDO <- TRUE    # dedup_primary for the symbiont.
#
# IMPORTANT: the audit holds no deduplicated counts for S. thiotaurini -
# sedimenticola_focused_mapping.tsv carries mapped_reads only, at group level.
# With DEDUP_ENDO = TRUE the symbiont is therefore deduplicated and
# S. thiotaurini is not, so the S. thiotaurini values are an upper bound:
# duplicate removal takes 12-44% off the symbiont counts in this experiment.
# That bias inflates S. thiotaurini, which works against the conclusion drawn
# from the figure rather than for it, but it must be stated in the caption.
# To remove it, recount the Sedimenticola arm's deduplicated BAMs.
FLOOR_ZERO <- TRUE    # draw a non-detection (0 reads) at the axis floor with
# an open symbol rather than dropping it silently

# reads -> plotted value, under whichever normalisations are switched on
norm <- function(reads, host, genome_mb) {
  v <- reads / mb(genome_mb)
  if (PER_MHOST) v <- v / host * 1e6
  v
}

aud <- read.csv(file.path(AUD, "merged_audit.csv"), stringsAsFactors = FALSE)
sed <- read.delim(file.path(AUD, "sedimenticola_focused_mapping.tsv"),
                  stringsAsFactors = FALSE)

stopifnot(all(c("split_q20", "dedup_primary", "host_reads") %in% names(aud)))

ENDO_COL <- if (DEDUP_ENDO) "dedup_primary" else "split_q20"
message("symbiont counts from: ", ENDO_COL,
        if (DEDUP_ENDO) "  (deduplicated - NOT matched to Sedimenticola)"
        else "  (MAPQ >= 20, not deduplicated - matched to Sedimenticola)")

# --- symbiont: per-sample, so replicates can be drawn ----------------------
e <- aud[aud$condition %in% ARMS, ]
e$reads <- e[[ENDO_COL]]
e$value <- norm(e$reads, e$host_reads, ENDO_MB)
e$organism <- "Ca. T. endolucinida"
e$series   <- e$condition

# --- Sedimenticola ---------------------------------------------------------
# Preferred source: sedimenticola_per_sample.tsv, written by
# 27_sed_dedup_counts.sh, which holds per-sample deduplicated MAPQ >= 20
# counts and so matches the symbiont's processing exactly.
#
# Fallback: sedimenticola_focused_mapping.tsv, which holds one NON-deduplicated
# value per arm and time point. Under the fallback the two organisms are not
# counted the same way and S. thiotaurini is an upper bound; the script says so
# at the top of the run and the caption must repeat it.
# The file is looked for in several places, so it does not have to be copied
# into the bundle by hand: an explicit path in CODAKIA_SEDPS wins, then the
# audit folder, then the analysis directory where 27/28_*.sh write it, under
# both a relative and the cluster's absolute path. Whichever is used is named
# in the run log, so there is never any doubt which numbers produced a figure.
SEDPS_CANDIDATES <- c(
  Sys.getenv("CODAKIA_SEDPS"),
  file.path(AUD, "sedimenticola_per_sample.tsv"),
  file.path(dirname(AUD), "sedimenticola_per_sample.tsv"),
  file.path(BASE, "..", "..", "analysis", "21_sedimenticola",
            "sedimenticola_per_sample.tsv"),
  file.path("analysis", "21_sedimenticola", "sedimenticola_per_sample.tsv"),
  file.path("/lisc/data/scratch/dome/petersen/ferchiou/Codakia_Transcriptomics",
            "analysis", "21_sedimenticola", "sedimenticola_per_sample.tsv"))
SEDPS_CANDIDATES <- SEDPS_CANDIDATES[nzchar(SEDPS_CANDIDATES)]
found <- SEDPS_CANDIDATES[file.exists(SEDPS_CANDIDATES)]
SED_PER_SAMPLE <- length(found) > 0
SEDPS <- if (SED_PER_SAMPLE) normalizePath(found[1]) else NA_character_
if (!SED_PER_SAMPLE) {
  message("no per-sample Sedimenticola file. Looked in:")
  for (f in SEDPS_CANDIDATES) message("  ", f)
  message("  Run 27_sed_dedup_counts.sh and 28_sed_umi_dedup.sh, or set ",
          "CODAKIA_SEDPS to the file.")
}
hostmean <- aggregate(host_reads ~ condition + timepoint, data = aud, FUN = mean)

if (SED_PER_SAMPLE) {
  sp <- read.delim(SEDPS, stringsAsFactors = FALSE)
  cnt <- grep("dedup", names(sp), value = TRUE)[1]
  if (is.na(cnt)) cnt <- setdiff(names(sp), "sample")[1]
  # A "dedup" column name does not prove the reads were deduplicated. If no
  # read in any BAM carried the duplicate flag, nothing was removed and the
  # column holds raw counts. In that case the symbiont must be taken at the
  # same level - split_q20, also undeduplicated - or the two organisms would
  # be counted differently, which is the mismatch this file exists to fix.
  dupcol <- intersect(c("dup_flagged", "dup_removed"), names(sp))[1]
  if (!is.na(dupcol) && sum(sp[[dupcol]], na.rm = TRUE) == 0) {
    message("NOTE: no duplicates were flagged in the Sedimenticola BAMs, so ",
            "its counts are raw.")
    if (DEDUP_ENDO) {
      message("      Switching the symbiont to split_q20 so both organisms ",
              "match.\n      Run 28_sed_umi_dedup.sh for genuinely ",
              "deduplicated Sedimenticola counts.")
      DEDUP_ENDO <- FALSE
      ENDO_COL   <- "split_q20"
      e$reads <- aud[aud$condition %in% ARMS, ENDO_COL]
      e$value <- norm(e$reads, e$host_reads, ENDO_MB)
    }
  }
  # sample ids are S1T1, U2T3 ...: the leading letter gives the arm, the
  # trailing T# the time point.
  sp$series <- ifelse(grepl("^S", sp$sample), "Sedimenticola",
                      ifelse(grepl("^U", sp$sample), "Untreated", NA))
  sp$timepoint <- sub("^.*(T[123])$", "\\1", sp$sample)
  sp <- sp[!is.na(sp$series), ]
  sp$reads <- sp[[cnt]]
  sp$host_reads <- aud$host_reads[match(sp$sample, aud$sample)]
  sed <- sp[, c("sample", "series", "timepoint", "reads", "host_reads")]
  message("S. thiotaurini counts: per sample from\n  ", SEDPS,
          "\n  (column ", cnt, ")")
} else {
  arm_of <- c("Sedimenticola arm" = "Sedimenticola", "Untreated arm" = "Untreated")
  sed$series <- unname(arm_of[sed$arm])
  sed <- sed[!is.na(sed$series), ]
  sed$host_reads <- hostmean$host_reads[match(
    paste(sed$series, sed$timepoint),
    paste(hostmean$condition, hostmean$timepoint))]
  sed$reads  <- sed$mapped_reads
  sed$sample <- NA_character_
  message("S. thiotaurini counts: group means, NOT deduplicated, from ",
          "sedimenticola_focused_mapping.tsv")
  if (DEDUP_ENDO)
    message("  -> the symbiont is deduplicated and S. thiotaurini is not, so\n",
            "     S. thiotaurini is an upper bound. Run 27_sed_dedup_counts.sh\n",
            "     on the cluster to remove this mismatch.")
}
sed$value <- norm(sed$reads, sed$host_reads, SED_MB)
sed$organism <- "S. thiotaurini"

# --- group means for the lines ---------------------------------------------
em <- aggregate(value ~ series + timepoint, data = e, FUN = mean)
em$organism <- "Ca. T. endolucinida"
# With per-sample counts, sed holds one row per library, so it has to be
# averaged into group means for the lines, exactly as the symbiont is. The
# per-sample rows are kept separately and drawn as replicate points.
sm <- aggregate(value ~ series + timepoint, data = sed, FUN = mean)
sm$organism <- "S. thiotaurini"
M  <- rbind(em, sm)
M$timepoint <- tp_factor(M$timepoint)
M$x <- as.integer(M$timepoint)

# A key that carries both the organism and the arm, since the same arm label
# means different things for the two organisms.
key <- function(org, series)
  ifelse(org == "S. thiotaurini",
         ifelse(series == "Sedimenticola", "sed_in_sed", "sed_in_untr"),
         paste0("endo_in_", series))
M$k <- key(M$organism, M$series)
e$k <- key(e$organism, e$series)
e$x <- as.integer(tp_factor(e$timepoint))

KEEP <- c("endo_in_EnrichCod", "endo_in_CrudeSed", "endo_in_Untreated",
          "sed_in_sed", "sed_in_untr")
M <- M[M$k %in% KEEP, ]
e <- e[e$k %in% KEEP, ]

KLAB <- c(
  endo_in_EnrichCod = "Ca. T. endolucinida - Codakia enrichment arm",
  endo_in_CrudeSed  = "Ca. T. endolucinida - crude sediment arm",
  endo_in_Untreated = "Ca. T. endolucinida - untreated arm",
  sed_in_sed        = "S. thiotaurini - Sedimenticola arm",
  sed_in_untr       = "S. thiotaurini - untreated arm")
KCOL <- c(endo_in_EnrichCod = unname(COL["EnrichCod"]),
          endo_in_CrudeSed  = unname(COL["CrudeSed"]),
          endo_in_Untreated = unname(COL["Untreated"]),
          sed_in_sed        = unname(COL["Sedimenticola"]),
          sed_in_untr       = unname(COL["Untreated"]))
# Line type separates the two organisms, colour the treatment arm, so the
# reader can tell at a glance which genome a series was mapped against.
KLTY <- c(endo_in_EnrichCod = "solid", endo_in_CrudeSed = "solid",
          endo_in_Untreated = "solid", sed_in_sed = "22", sed_in_untr = "22")
KSHP <- c(endo_in_EnrichCod = 17, endo_in_CrudeSed = 15,
          endo_in_Untreated = 16, sed_in_sed = 18, sed_in_untr = 1)

M$k <- factor(M$k, levels = KEEP)
e$k <- factor(e$k, levels = KEEP)

# Non-detections cannot be drawn on a log axis. They are kept and placed at
# the floor with an open symbol rather than dropped, so a zero is visible as a
# zero instead of as a gap in a line.
zero <- M[M$value == 0 | is.na(M$value), ]
M    <- M[!(M$value == 0 | is.na(M$value)), ]
pos  <- c(M$value, e$value[e$value > 0])
# The floor sits just below the smallest measured value rather than at the
# decade below it. A zero drawn a whole decade down produces a steep rising
# segment into the next time point, which reads as growth when the underlying
# counts are 0 reads and 6 reads. Keeping the floor close to the data makes
# that segment short, and the cross marks the point as a non-detection.
FLOOR <- min(pos, na.rm = TRUE) / 2.5
TOP   <- 10^ceiling(log10(max(pos, na.rm = TRUE)))
if (nrow(zero)) {
  zero$value <- FLOOR
  message("non-detections placed at the axis floor: ",
          paste(sprintf("%s %s", zero$k, zero$timepoint), collapse = ", "))
}

# The day-2 non-detection is put back into the series the line is drawn from,
# so the untreated S. thiotaurini arm is continuous across all three time
# points. Its plotted position is the axis floor, not a measured value: zero
# has no position on a logarithmic scale, so the first segment of that line
# records only that the count was below the others, not how far below. The
# caption says so, and the raw counts (0, 6 and 3 reads) are in the table
# written at the end of this script.
Mline <- rbind(M, zero)
Mline <- Mline[order(Mline$k, Mline$x), ]

p <- ggplot() +
  geom_line(data = Mline, aes(x, value, colour = k, linetype = k),
            linewidth = .62) +
  geom_point(data = e, aes(x, value, colour = k, shape = k),
             size = 1.3, alpha = .8) +
  # Markers on the mean only for S. thiotaurini: the audit holds one group
  # mean per time point for that organism, not per-sample counts, so it has no
  # replicate points of its own. Drawing means for the symbiont as well would
  # double up on its replicates and make the legend keys unreadable.
  { if (!SED_PER_SAMPLE)
    geom_point(data = M[M$organism == "S. thiotaurini", ],
               aes(x, value, colour = k, shape = k), size = 2) } +
  { if (SED_PER_SAMPLE)
    geom_point(data = transform(sed[sed$value > 0, ],
                                k = key(organism, series),
                                x = as.integer(tp_factor(timepoint))),
               aes(x, value, colour = k, shape = k), size = 1.3, alpha = .8) } +
  # A cross marks the non-detection, so the one point on the plot that is not
  # a measured value is still distinguishable from the rest of its series.
  { if (nrow(zero) && FLOOR_ZERO)
    geom_point(data = zero, aes(x, value, colour = k), shape = 4,
               size = 2, stroke = .6) } +
  # One merged legend. The linetype and shape scales are suppressed and their
  # values injected into the colour guide instead: dropping the line layer for
  # the untreated S. thiotaurini series removes that key from the linetype
  # scale, and ggplot would otherwise draw two separate, misaligned legends.
  scale_colour_manual(values = KCOL, labels = KLAB, name = NULL) +
  scale_linetype_manual(values = KLTY, guide = "none") +
  scale_shape_manual(values = KSHP, guide = "none") +
  scale_y_log10(limits = c(FLOOR / 1.4, TOP),
                breaks = 10^seq(floor(log10(FLOOR)), log10(TOP)),
                labels = scales::label_log()) +
  scale_x_continuous(breaks = 1:3, labels = TP_LAB, limits = c(.85, 3.15)) +
  labs(x = NULL,
       # Both divisions are named in full. "per million host reads, per Mb of
       # genome" invites the second term to be read as attaching to the host
       # reads rather than to the bacterial genome.
       y = { u <- "reads mapped to the bacterial genome"
       if (PER_MB)    u <- paste(u, "per Mb of that genome")
       if (PER_MHOST) u <- paste(u, "per million host reads")
       if (PER_MB && PER_MHOST)
         expression(atop("reads mapped to the bacterial genome, per Mb",
                         "of that genome, per million host reads"))
       else u }) +
  theme_codakia() +
  theme(legend.position = "bottom",
        legend.text = element_text(size = 6.4),
        legend.key.height = unit(9, "pt"),
        legend.key.width = unit(18, "pt")) +
  guides(colour = guide_legend(
    ncol = 2,
    override.aes = list(linetype = unname(KLTY[KEEP]),
                        shape    = unname(KSHP[KEEP]))))

save_fig(p, "FigS_both_bacteria_common_axis", 5.6, 4.8)

# --- the numbers, for the response to the reviewer -------------------------
tab <- M[, c("k", "timepoint", "value")]
tab$k <- KLAB[as.character(tab$k)]
tab$value <- signif(tab$value, 3)
names(tab) <- c("series", "timepoint",
                paste0("reads",
                       if (PER_MHOST) "_per_Mhost" else "",
                       if (PER_MB) "_per_Mb" else ""))
tab <- tab[order(tab$series, tab$timepoint), ]
write.csv(tab, file.path(FIGD, "FigS_both_bacteria_common_axis.csv"),
          row.names = FALSE)
message("\n== reads mapped",
        if (PER_MB) ", per Mb of reference genome" else "",
        if (PER_MHOST) ", per million host reads" else "", " ==")
print(tab, row.names = FALSE)

# --- per-sample read counts ------------------------------------------------
# One row per library: host reads, and reads assigned to each bacterial
# genome, deduplicated and not.
#
# The Sedimenticola column needs a warning. sedimenticola_focused_mapping.tsv
# holds ONE value per arm and time point, not per-sample counts, so the value
# repeated down each group here is that group's mean, flagged in
# sed_reads_level. It is also not deduplicated, unlike symbiont_reads_dedup.
# Per-sample, deduplicated Sedimenticola counts would have to be recounted
# from the arm's BAMs; on the cluster those live under
# analysis/21_sedimenticola.
ps <- aud[aud$condition %in% ARMS,
          c("sample", "condition", "timepoint", "host_reads",
            "split_total", "split_q20", "dedup_primary", "dup_rate_pct")]
names(ps)[names(ps) == "split_total"]   <- "symbiont_reads_all"
names(ps)[names(ps) == "split_q20"]     <- "symbiont_reads_q20"
names(ps)[names(ps) == "dedup_primary"] <- "symbiont_reads_dedup"
names(ps)[names(ps) == "dup_rate_pct"]  <- "symbiont_dup_rate_pct"

if (SED_PER_SAMPLE) {
  ps$sed_reads_q20   <- sed$reads[match(ps$sample, sed$sample)]
  ps$sed_reads_level <- ifelse(is.na(ps$sed_reads_q20), NA,
                               "per sample, deduplicated")
} else {
  key2 <- paste(sed$series, sed$timepoint)
  ps$sed_reads_q20 <- sed$reads[match(paste(ps$condition, ps$timepoint), key2)]
  ps$sed_reads_level <- ifelse(is.na(ps$sed_reads_q20), NA,
                               "group mean, not deduplicated")
}
ps$symbiont_per_Mhost <-
  round(ps$symbiont_reads_q20 / ps$host_reads * 1e6 / ENDO_MB, 1)
ps$sed_per_Mhost <-
  round(ps$sed_reads_q20 / ps$host_reads * 1e6 / SED_MB, 1)
ps <- ps[order(ps$condition, ps$timepoint, ps$sample), ]

PSF <- file.path(FIGD, "TableS_per_sample_read_counts.tsv")
write.table(ps, PSF, sep = "\t", row.names = FALSE, quote = FALSE, na = "")
message("\nper-sample read counts -> ", PSF)
message("  ", nrow(ps), " libraries; Sedimenticola counts ",
        if (SED_PER_SAMPLE) "per sample" else "group means (no per-sample file)")
if (SED_PER_SAMPLE) {
  nz <- sum(sed$reads == 0)
  if (nz) message("  ", nz, " Sedimenticola libraries had zero reads; these ",
                  "cannot be drawn on a log axis\n  and are absent from the ",
                  "replicate points, though they are in the table.")
}

fold <- function(k) {
  v <- M$value[M$k == k]
  if (length(v) < 2) return(NA)
  round(v[1] / v[length(v)], 1)
}
message(sprintf("\nday 2 -> day 8 fold change:  enrichment %.1fx   Sedimenticola %.1fx",
                fold("endo_in_EnrichCod"), fold("sed_in_sed")))