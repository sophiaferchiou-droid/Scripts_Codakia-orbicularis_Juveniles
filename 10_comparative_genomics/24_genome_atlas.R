# ===========================================================================
# Genome atlas: one genome as the reference ring, with the other shown as a
# per-gene identity track.
#
# This is the conventional figure for comparing a symbiont with a free-living
# relative, and it suits this pair better than a synteny plot. Gene order is
# weakly conserved and nowhere collinear (weighted mean |rho| = 0.286 within
# contigs on the P32 assembly, no contig above 0.7 even with 897 orthologues
# on the largest), so ribbons between the two genomes carry little signal.
# What does carry signal is which stretches
# of the reference genome have no counterpart at all: the gaps in the identity
# ring are the genome-specific regions, and they are the result.
#
# Two honesty constraints, both handled below rather than left to the caption.
#
#   Coverage. T. endolucinida is a 55-contig draft, and contigs shorter than
#   MIN_CONTIG are not drawn. Each panel therefore reports the full genome
#   size, how much of it the ring accounts for, and how many genes fall on
#   the omitted contigs - base pairs alone understate the loss, because short
#   contigs are where fragmented and partial CDS accumulate.
#
#   GC skew. Skew locates a replication origin and terminus only on a closed
#   circular replicon, where it flips sign once. On a draft assembly each
#   contig carries an arbitrary orientation, so the sign is meaningless and
#   any apparent flip is a contig boundary. SKEW defaults to "closed_only":
#   the ring is drawn for S. thiotaurini and omitted from the draft panel.
#   The two panels then differ by one ring, which is the honest outcome.
#
#   Rscript scripts/24_genome_atlas.R analysis/40_genome_comparison
#
# Writes one figure per genome plus a combined two-panel figure.
# ===========================================================================
if (!requireNamespace("circlize", quietly = TRUE))
  stop("circlize is required: install.packages('circlize')", call. = FALSE)
library(circlize)

args <- commandArgs(trailingOnly = TRUE)
DIR  <- if (length(args)) args[1] else "analysis/40_genome_comparison"
OUTD <- if (length(args) > 1) args[2] else DIR

MIN_CONTIG <- 20000     # the identity ring tolerates more sectors than links did
ID_FLOOR   <- 30        # bar baseline; DIAMOND reports nothing below ~25-30%

# How to draw the comparison ring:
#   "binary" - two colours only, shared or not shared. No identity values
#              anywhere, which keeps the figure about gene content.
#   "graded" - bar height and shade give the percent identity of the best hit.
#   "none"   - omit the ring; the figure becomes a plain genome atlas.
ID_TRACK   <- "binary"

# Whether the panel subtitle states how many genes have a counterpart.
SHOW_COUNTS <- TRUE

# GC skew: "closed_only" | "all" | "none". See the header.
#
# Default "none". It can only be drawn for Sedimenticola, which makes the two
# panels differ by a ring; it supports no claim in the paper; and the
# conventional purple/green pair collides with the sector colours of the two
# genomes (#6A3D9A and #117733), giving purple and green two meanings apiece
# in one legend. Set "closed_only" to restore it with the pair below.
SKEW       <- "none"
CLOSED_MAX <- 2
SKEW_POS   <- "#CC79A7"
SKEW_NEG   <- "#009E73"

G_ENDO <- "Thiodiazotropha_endolucinida"
G_SED  <- "Sedimenticola_thiotaurini"
NICE   <- c("Ca. Thiodiazotropha endolucinida", "Sedimenticola thiotaurini")
names(NICE) <- c(G_ENDO, G_SED)
COL_OF <- c("#117733", "#6A3D9A"); names(COL_OF) <- c(G_ENDO, G_SED)
# Red and blue carry the shared/absent distinction, which is the result this
# figure exists to show, so GC content uses a brown/teal diverging pair
# instead. 23_circos_plot.R uses the same two values.
GC_HI  <- "#8C510A"
GC_LO  <- "#01665E"

rd <- function(f) {
  p <- file.path(DIR, f)
  if (!file.exists(p))
    stop(f, " not found in ", DIR, " - rerun 22_circos_prep.py.", call. = FALSE)
  read.delim(p, stringsAsFactors = FALSE)
}
kary <- rd("circos_karyotype.tsv")
gc   <- rd("circos_gc.tsv")
dens <- rd("circos_gene_density.tsv")
idn  <- rd("circos_identity.tsv")

# Assemblies closed enough for GC skew to be interpretable, judged on the
# full karyotype rather than on the sectors that survive MIN_CONTIG.
n_seq_of       <- table(kary$genome)
closed_genomes <- names(n_seq_of)[n_seq_of <= CLOSED_MAX]

# Whether each panel drew a skew ring, so the shared legend can describe only
# what is actually on the page.
skew_seen <- new.env(parent = emptyenv())
assign("any", FALSE, envir = skew_seen)

atlas <- function(REF, panel = NULL, legend_here = TRUE) {
  OTHER <- setdiff(names(NICE), REF)
  k_all <- kary[kary$genome == REF, ]            # whole assembly
  k     <- k_all[k_all$length >= MIN_CONTIG, ]   # what gets drawn
  k     <- k[order(k$order), ]
  if (!nrow(k)) stop("no sectors for ", REF, call. = FALSE)

  # WGS contigs are shortened to their number; closed sequences keep their
  # accession, and the smaller of two closed sequences is the plasmid.
  base <- sub("\\.[0-9]+$", "", k$contig)
  slab <- if (REF == G_ENDO)
            sub("^[A-Za-z]+[0-9]{2}0*([0-9]+)$", "ctg \\1", base) else base
  if (REF == G_SED && nrow(k) > 1)
    slab[which.min(k$length)] <- paste0(slab[which.min(k$length)], " (plasmid)")
  names(slab) <- k$contig

  sect <- k$contig
  g  <- gc[gc$genome == REF & gc$contig %in% sect, ]
  d  <- dens[dens$genome == REF & dens$contig %in% sect, ]
  i_all <- idn[idn$genome == REF, ]
  ii    <- i_all[i_all$contig %in% sect, ]
  ii$pident <- suppressWarnings(as.numeric(ii$pident))

  # --- coverage of the assembly by the drawn ring --------------------------
  bp_all   <- sum(k_all$length)
  bp_drawn <- sum(k$length)
  g_all    <- nrow(i_all)
  g_drawn  <- nrow(ii)
  n_hit    <- sum(ii$has_hit == "yes")        # among the genes drawn
  n_hit_all <- sum(i_all$has_hit == "yes")    # over the whole proteome
  partial  <- bp_drawn < bp_all

  message(sprintf("%s: %d of %d sequences drawn, %s of %s bp (%.1f%%)",
                  NICE[[REF]], nrow(k), nrow(k_all),
                  format(bp_drawn, big.mark = ","),
                  format(bp_all, big.mark = ","), 100 * bp_drawn / bp_all))
  message(sprintf("    genes drawn: %d of %d (%.1f%%); %d on omitted contigs",
                  g_drawn, g_all, 100 * g_drawn / g_all, g_all - g_drawn))
  message(sprintf("    with a counterpart in %s: %d of %d over the whole proteome (%.1f%%)",
                  NICE[[OTHER]], n_hit_all, g_all, 100 * n_hit_all / g_all))
  message(sprintf("      among the genes drawn: %d of %d (%.1f%%)",
                  n_hit, g_drawn, 100 * n_hit / g_drawn))
  if ((g_all - g_drawn) > 50)
    message(sprintf("    NOTE: %d genes are not represented; lower MIN_CONTIG",
                    g_all - g_drawn), " if that matters for this figure.")

  bed <- data.frame(chr = factor(sect, levels = sect), start = 0, end = k$length)

  circos.clear()
  circos.par(start.degree = 90, gap.after = c(rep(0.6, nrow(k) - 1), 6),
             cell.padding = c(0, 0, 0, 0), track.margin = c(0.004, 0.004),
             points.overflow.warning = FALSE,
             canvas.xlim = c(-1.22, 1.22), canvas.ylim = c(-1.22, 1.22))
  circos.genomicInitialize(bed, plotType = NULL)

  # 1. contigs
  circos.track(ylim = c(0, 1), track.height = 0.035, bg.border = NA,
               panel.fun = function(x, y) {
    s <- CELL_META$sector.index
    circos.rect(CELL_META$xlim[1], 0, CELL_META$xlim[2], 1,
                col = COL_OF[[REF]], border = NA)
    if (CELL_META$xlim[2] > max(k$length) * 0.08)
      circos.text(CELL_META$xcenter, 2.2, slab[[s]], cex = 0.4,
                  facing = "clockwise", niceFacing = TRUE, adj = c(0, 0.5))
  })
  circos.track(ylim = c(0, 1), track.height = 0.018, bg.border = NA,
               panel.fun = function(x, y) {
    if (CELL_META$xlim[2] > 3e5)
      circos.axis("top", major.at = seq(0, CELL_META$xlim[2], 5e5),
                  labels = paste0(seq(0, CELL_META$xlim[2], 5e5) / 1e6, "M"),
                  labels.cex = 0.3, major.tick.length = mm_y(0.6))
  })

  # 2. THE COMPARISON: per gene, identity of its best hit in the other
  #    Genes with no hit are drawn in red at full height, so the specific
  #    regions read as solid red blocks rather than as absence of ink.
  ib <- data.frame(chr = ii$contig, start = ii$start, end = ii$end,
                   value = ifelse(ii$has_hit == "yes",
                                  pmax(ii$pident, ID_FLOOR), 100))
  # The colour travels as a column of the bed, so each rectangle keeps its own
  # colour inside panel.fun; CELL_META$subset is not dependable here.
  if (ID_TRACK != "none") {
    if (ID_TRACK == "binary") {
      # Every gene drawn at full height; only the colour distinguishes a gene
      # with a counterpart from one without.
      ib$value <- 100
      ib$col <- ifelse(ii$has_hit == "yes", "#2166AC", "#CB181D")
    } else {
      ramp <- colorRamp2(c(ID_FLOOR, 60, 100),
                         c("#DEEBF7", "#6BAED6", "#08519C"))
      ib$col <- ifelse(ii$has_hit == "yes", ramp(ib$value), "#CB181D")
    }
    ib <- ib[order(ib$chr, ib$start), ]
    # bg.border = NA throughout: the default black cell border frames every
    # contig's track in a box.
    circos.genomicTrack(ib, track.height = if (ID_TRACK == "binary") 0.12 else 0.20,
                        ylim = c(ID_FLOOR, 100), bg.border = NA,
                        panel.fun = function(region, value, ...) {
      circos.genomicRect(region, value, ytop.column = 1, ybottom = ID_FLOOR,
                         col = value[[2]], border = NA, ...)
    })
  }

  # 3. coding density, forward out and reverse in
  if (all(c("n_fwd", "n_rev") %in% names(d))) {
    db <- data.frame(chr = d$contig, start = d$start, end = d$end,
                     fwd = d$n_fwd, rev = -d$n_rev)
    m <- quantile(c(db$fwd, -db$rev), 0.99, na.rm = TRUE)
    circos.genomicTrack(db, track.height = 0.09, ylim = c(-m, m),
                        bg.border = NA,
                        panel.fun = function(region, value, ...) {
      circos.genomicLines(region, value[1], type = "h", baseline = 0,
                          col = "#444444", lwd = 0.4, ...)
      circos.genomicLines(region, value[2], type = "h", baseline = 0,
                          col = "#AAAAAA", lwd = 0.4, ...)
    })
  }

  # 4. GC content, deviation from the genome mean
  gb <- data.frame(chr = g$contig, start = g$start, end = g$end,
                   value = g$gc - mean(g$gc, na.rm = TRUE))
  r <- max(abs(gb$value), na.rm = TRUE)
  circos.genomicTrack(gb, track.height = 0.09, ylim = c(-r, r),
                      bg.border = NA,
                      panel.fun = function(region, value, ...) {
    circos.genomicLines(region, value, type = "h", baseline = 0,
                        col = ifelse(value[[1]] > 0, GC_HI, GC_LO),
                        lwd = 0.5, ...)
  })

  # 5. GC skew, on a closed assembly only
  draw_skew <- "skew" %in% names(g) &&
    switch(SKEW, closed_only = REF %in% closed_genomes,
                 all = TRUE, none = FALSE,
                 stop("SKEW must be closed_only, all or none", call. = FALSE))
  if (draw_skew) {
    sb <- data.frame(chr = g$contig, start = g$start, end = g$end,
                     value = g$skew)
    sr <- quantile(abs(sb$value), 0.99, na.rm = TRUE)
    circos.genomicTrack(sb, track.height = 0.09, ylim = c(-sr, sr),
                        bg.border = NA,
                        panel.fun = function(region, value, ...) {
      circos.genomicLines(region, value, type = "h", baseline = 0,
                          col = ifelse(value[[1]] > 0, SKEW_POS, SKEW_NEG),
                          lwd = 0.5, ...)
    })
    assign("any", TRUE, envir = skew_seen)
  } else if (SKEW == "closed_only" && "skew" %in% names(g)) {
    message("    GC skew omitted: a draft assembly cannot orient it")
  }
  circos.clear()

  nm  <- sub("^Ca\\. ", "", NICE[[REF]])
  pre <- if (REF == G_ENDO) "Ca. " else ""
  lead <- if (is.null(panel)) "" else paste0(panel, "   ")
  title(main = bquote(.(paste0(lead, pre)) * italic(.(nm))),
        cex.main = 0.95, line = 1.9, adj = if (is.null(panel)) 0.5 else 0)

  # Subtitle, in two lines. The first states the assembly as a whole and how
  # much of it the ring shows; the second the gene counts. Reporting the drawn
  # length as though it were the genome size would be the easy mistake here.
  asm <- if (nrow(k_all) <= CLOSED_MAX)
    sprintf("%.2f Mb, closed (%s)",
            bp_all / 1e6,
            if (nrow(k_all) == 2) "chromosome + plasmid" else "single replicon")
  else if (partial)
    sprintf("%.2f Mb draft, %d contigs; %d shown (>= %d kb) = %.1f%% of the assembly",
            bp_all / 1e6, nrow(k_all), nrow(k), MIN_CONTIG / 1000,
            100 * bp_drawn / bp_all)
  else
    sprintf("%.2f Mb draft, all %d contigs shown", bp_all / 1e6, nrow(k_all))

  lines_txt <- asm
  if (SHOW_COUNTS && ID_TRACK != "none") {
    # Quoted over the whole proteome, not over the drawn subset: whether a
    # gene has a counterpart is independent of whether its contig is large
    # enough to draw, and this is the number the Results text cites.
    gene_txt <- sprintf("%d of %d genes (%.0f%%) have a counterpart in %s",
                        n_hit_all, g_all, 100 * n_hit_all / g_all,
                        sub("^Ca\\. ", "", NICE[[OTHER]]))
    if (g_all > g_drawn)
      gene_txt <- paste0(gene_txt, sprintf("; %d lie on contigs not shown",
                                           g_all - g_drawn))
    lines_txt <- c(lines_txt, gene_txt)
  }
  for (j in seq_along(lines_txt))
    mtext(lines_txt[j], side = 3, line = 0.95 - 0.62 * (j - 1), cex = 0.56,
          adj = if (is.null(panel)) 0.5 else 0, col = "#444444")

  if (legend_here) {
    par(xpd = NA)
    draw_legend(x = 0, y = -1.28, ncol = 3, skew = draw_skew)
    par(xpd = FALSE)
  }
  invisible(c(genes = g_drawn, hit = n_hit, omitted = g_all - g_drawn))
}

# One legend definition, used standalone under a single panel or once under
# the combined figure. It carries no per-genome counts: those sit in the
# subtitles, so the same legend serves both panels. The skew entries appear
# only when a skew ring was actually drawn.
draw_legend <- function(x, y, ncol = 3, cex = 0.56, skew = TRUE) {
  cmp <- switch(ID_TRACK,
    graded = list(col = c("#08519C", "#6BAED6", "#DEEBF7", "#CB181D"),
                  lab = c("best hit >= 90% identity", "best hit ~60% identity",
                          sprintf("best hit ~%d%% identity", ID_FLOOR),
                          "no detectable counterpart")),
    binary = list(col = c("#2166AC", "#CB181D"),
                  lab = c("shared with the other genome",
                          "no counterpart in the other genome")),
    none   = list(col = character(0), lab = character(0)))
  cols <- c(cmp$col, "#444444", "#AAAAAA", GC_HI, GC_LO)
  labs <- c(cmp$lab, "CDS forward strand", "CDS reverse strand",
            "GC above genome mean", "GC below genome mean")
  if (isTRUE(skew)) {
    sfx  <- if (SKEW == "closed_only") " (closed assembly only)" else ""
    cols <- c(cols, SKEW_POS, SKEW_NEG)
    labs <- c(labs, paste0("GC skew positive", sfx),
                    paste0("GC skew negative", sfx))
  }
  legend(x = x, y = y, xjust = 0.5, yjust = 1, ncol = ncol, bty = "n",
         cex = cex, pch = 15, pt.cex = 1.2, x.intersp = 0.8,
         col = cols, legend = labs)
}

dir.create(OUTD, recursive = TRUE, showWarnings = FALSE)

# --- combined two-panel figure --------------------------------------------
# layout(): the two circles side by side, the shared legend across the bottom.
# PDF and SVG are vector and stay sharp at any magnification; the PNG is for
# quick viewing. A PDF that looks blurry when zoomed is being rasterised by
# the viewer - the file itself holds no pixels.
for (ext in c("pdf", "svg", "png")) {
  f <- file.path(OUTD, paste0("Fig_atlas_combined.", ext))
  if (ext == "pdf") {
    pdf(f, width = 14, height = 8.6)
  } else if (ext == "svg") {
    if (!isTRUE(capabilities("cairo"))) next
    svg(f, width = 14, height = 8.6)
  } else {
    if (!isTRUE(capabilities("cairo"))) next
    png(f, width = 14, height = 8.6, units = "in", res = 330, type = "cairo")
  }
  assign("any", FALSE, envir = skew_seen)
  layout(matrix(c(1, 2, 3, 3), nrow = 2, byrow = TRUE), heights = c(1, 0.13))
  par(mar = c(0.5, 0.5, 3.4, 0.5))
  atlas(G_ENDO, panel = "A", legend_here = FALSE)
  par(mar = c(0.5, 0.5, 3.4, 0.5))
  atlas(G_SED,  panel = "B", legend_here = FALSE)
  par(mar = c(0, 0, 0, 0)); plot.new(); par(xpd = NA)
  draw_legend(x = 0.5, y = 0.95, ncol = if (ID_TRACK == "graded") 5 else 4,
              cex = 0.72, skew = get("any", envir = skew_seen))
  par(xpd = FALSE)
  dev.off()
  layout(1)
  message("  wrote ", basename(f))
}

for (REF in c(G_ENDO, G_SED)) {
  tag <- if (REF == G_ENDO) "Thiodiazotropha" else "Sedimenticola"
  for (ext in c("pdf", "svg", "png")) {
    f <- file.path(OUTD, sprintf("Fig_atlas_%s.%s", tag, ext))
    if (ext == "pdf") {
      pdf(f, width = 8.6, height = 9.6)
    } else if (ext == "svg") {
      if (!isTRUE(capabilities("cairo"))) next
      svg(f, width = 8.6, height = 9.6)
    } else {
      if (!isTRUE(capabilities("cairo"))) next
      png(f, width = 8.6, height = 9.6, units = "in", res = 330, type = "cairo")
    }
    par(mar = c(5, 1, 3.2, 1))
    atlas(REF)
    dev.off()
    message("  wrote ", basename(f))
  }
}
