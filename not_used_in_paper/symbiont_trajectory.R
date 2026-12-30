# ===========================================================================
# Per-sample Ca. Thiodiazotropha endolucinida load across treatments and time.
#
# Figure 1A of the results report currently uses the group means tabulated in
# the pipeline strategy document (T1 and T3 only). This script rebuilds it
# from per-sample data so that replicates are shown and the increase over time
# can be TESTED rather than described.
#
#   module load R/4.5.2-gfbf-2025b
#   Rscript scripts/symbiont_trajectory.R
#
# It writes:
#   analysis/22_symbiont_load/symbiont_load_per_sample.csv
#   analysis/22_symbiont_load/symbiont_load_stats.txt
#   analysis/22_symbiont_load/Fig1A_symbiont_load.pdf
# ===========================================================================
suppressPackageStartupMessages({ library(ggplot2) })

WORK   <- "/lisc/data/scratch/dome/petersen/ferchiou/Codakia_Transcriptomics"
COUNTS <- file.path(WORK, "analysis/07_counts")
OUTDIR <- file.path(WORK, "analysis/22_symbiont_load")
META   <- file.path(WORK, "metadata/samples.tsv")
dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)

ARMS <- c("Untreated", "CrudeSed", "EnrichCod", "Sedimenticola")
COL  <- c(Untreated = "#8C8C8C", CrudeSed = "#0072B2",
          EnrichCod = "#E69F00", Sedimenticola = "#6A3D9A")
LAB  <- c(Untreated = "Untreated", CrudeSed = "Crude sediment",
          EnrichCod = "Codakia enrichment", Sedimenticola = "Sedimenticola")

meta <- read.delim(META, stringsAsFactors = FALSE)

# --- symbiont counts --------------------------------------------------------
f <- file.path(COUNTS, "endoluc.counts.txt")
if (!file.exists(f)) stop("not found: ", f,
                          "\nAdjust COUNTS/filename to your featureCounts output.")
cts <- read.delim(f, comment.char = "#", check.names = FALSE)
rownames(cts) <- cts[[1]]
cts <- as.matrix(cts[, -(1:6), drop = FALSE])
colnames(cts) <- sub("\\..*$", "", basename(colnames(cts)))
sym <- colSums(cts)

# --- host library size, for a normalised view ------------------------------
fh <- file.path(COUNTS, "host.counts.txt")
host <- NULL
if (file.exists(fh)) {
  h <- read.delim(fh, comment.char = "#", check.names = FALSE)
  h <- as.matrix(h[, -(1:6), drop = FALSE])
  colnames(h) <- sub("\\..*$", "", basename(colnames(h)))
  host <- colSums(h)
}

keep <- intersect(names(sym), meta$sample_id)
d <- data.frame(
  sample_id = keep,
  condition = meta$condition[match(keep, meta$sample_id)],
  timepoint = meta$timepoint[match(keep, meta$sample_id)],
  symbiont_reads = as.numeric(sym[keep]),
  stringsAsFactors = FALSE)
if (!is.null(host)) {
  d$host_reads <- as.numeric(host[keep])
  d$symbiont_per_million_host <- 1e6 * d$symbiont_reads / d$host_reads
}
d <- d[d$condition %in% ARMS, ]
d$condition <- factor(d$condition, levels = ARMS)
d$timepoint <- factor(d$timepoint, levels = c("T1", "T2", "T3"))
d <- d[order(d$condition, d$timepoint), ]
write.csv(d, file.path(OUTDIR, "symbiont_load_per_sample.csv"), row.names = FALSE)

cat("\n== symbiont reads per sample ==\n"); print(d, row.names = FALSE)
cat("\n== group means ==\n")
print(round(tapply(d$symbiont_reads, list(d$condition, d$timepoint), mean), 1))

# --- test the time trend within each arm -----------------------------------
# Negative binomial on counts, offset by host library size when available.
# A Poisson/NB regression of count on numeric day is the right test here:
# the question is whether load GROWS, not whether two means differ.
sink(file.path(OUTDIR, "symbiont_load_stats.txt"))
d$day <- c(T1 = 2, T2 = 4, T3 = 8)[as.character(d$timepoint)]
has_mass <- requireNamespace("MASS", quietly = TRUE)
for (a in ARMS) {
  s <- d[d$condition == a, ]
  if (nrow(s) < 4 || sum(s$symbiont_reads) == 0) next
  cat("\n=== ", a, " ===\n", sep = "")
  form <- symbiont_reads ~ log(day)
  if (!is.null(host)) form <- update(form, . ~ . + offset(log(host_reads)))
  fit <- if (has_mass) try(MASS::glm.nb(form, data = s), silent = TRUE) else NULL
  if (is.null(fit) || inherits(fit, "try-error"))
    fit <- glm(form, data = s, family = quasipoisson())
  print(summary(fit)$coefficients)
  cat("  fold change T1 -> T3: ",
      round(mean(s$symbiont_reads[s$timepoint == "T3"]) /
            max(mean(s$symbiont_reads[s$timepoint == "T1"]), 1e-9), 2), "\n")
}
cat("\n--- each treatment vs Untreated, pooled over time ---\n")
for (a in setdiff(ARMS, "Untreated")) {
  s <- d[d$condition %in% c(a, "Untreated"), ]
  s$arm <- factor(as.character(s$condition), levels = c("Untreated", a))
  form <- symbiont_reads ~ arm
  if (!is.null(host)) form <- update(form, . ~ . + offset(log(host_reads)))
  fit <- if (has_mass) try(MASS::glm.nb(form, data = s), silent = TRUE) else NULL
  if (is.null(fit) || inherits(fit, "try-error"))
    fit <- glm(form, data = s, family = quasipoisson())
  cat("\n", a, " vs Untreated:\n", sep = ""); print(summary(fit)$coefficients)
}
sink()
cat("\nstats -> ", file.path(OUTDIR, "symbiont_load_stats.txt"), "\n")

# --- figure -----------------------------------------------------------------
yv  <- if (!is.null(host)) "symbiont_per_million_host" else "symbiont_reads"
ylb <- if (!is.null(host))
  "Ca. Thiodiazotropha endolucinida\nreads per million host reads" else
  "Ca. Thiodiazotropha endolucinida\nreads per sample"

p <- ggplot(d, aes(timepoint, .data[[yv]], colour = condition,
                   group = condition, shape = condition)) +
  stat_summary(fun = mean, geom = "line", linewidth = 1) +
  
  # Filter the data ONLY for the points layer to hide values < 1
  geom_point(data = function(df) subset(df, df[[yv]] >= 1),
             size = 2.4, alpha = .85,
             position = position_dodge(width = .25)) +
  
  # Remove limits from here so expansion padding can work naturally
scale_y_log10(expand = expansion(mult = c(0, 0.1))) +
  # Use this to securely zoom your axis to the 1-2000 range without clipping points
  coord_cartesian(ylim = c(1, 2000)) +
  scale_colour_manual(values = COL, labels = LAB, name = NULL) +
  scale_shape_manual(values = c(16, 15, 17, 18), labels = LAB, name = NULL) +
  labs(x = NULL, y = ylb,
       title = "Native symbiont load in juvenile Codakia orbicularis",
       subtitle = "points = biological replicates; line = group mean") +
  theme_bw(base_size = 10) +
  theme(panel.grid.minor = element_blank(), legend.position = "bottom") 

ggsave(file.path(OUTDIR, "Fig1A_symbiont_load.pdf"), p, width = 5.6, height = 4.6)
cat("figure -> ", file.path(OUTDIR, "Fig1A_symbiont_load.pdf"), "\n") 
