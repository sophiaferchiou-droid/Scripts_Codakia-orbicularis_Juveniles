# ===========================================================================
# Circular comparison of Sedimenticola thiotaurini SIP-G1 and Candidatus
# Thiodiazotropha endolucinida strain COS.
#
# Reads the tables written by 22_circos_prep.py from the same directory.
#
# Two properties of this comparison shape the figure.
#
# 1. The two assemblies are not equivalent. S. thiotaurini is closed
#    (chromosome + plasmid); T. endolucinida is a 55-contig draft. A ring
#    built from a draft assembly is not a chromosome: the sector order comes
#    from 22_circos_prep.py, which places each contig by the median position
#    of its orthologues on the Sedimenticola genome and appends the
#    unplaceable ones by decreasing length. Adjacency across a contig
#    boundary is therefore an artefact of that layout and carries no
#    biological meaning. Every track drawn here is a per-window or per-gene
#    property, so none of them depends on the contig order being right.
#
# 2. Gene order is weakly conserved and nowhere collinear. On the P32
#    assembly the four contigs carry 897, 637, 410 and 154 orthologues at
#    |rho| = 0.42, 0.13, 0.26 and 0.20 - weighted mean 0.286, against 0.085
#    for randomised controls, and not one contig reaches 0.7. (The four
#    "collinear" contigs seen in the 55-contig COS assembly carried only
#    104, 33, 19 and 15 orthologues each; that collinearity was an artefact
#    of measuring over short fragments.) There are therefore no collinear
#    contigs to pick out, and the default instead highlights the largest
#    contig: 897 orthologues from one 1.78 Mb sequence scattering across the
#    whole partner chromosome is what absent synteny looks like drawn.
#    LINK_MODE changes this.
#
# GC skew only locates a replication origin and terminus on a complete
# circular replicon, where it flips sign once. On a draft assembly each
# contig has an arbitrary orientation, so the sign is meaningless and any
# apparent flip is a contig boundary. SKEW is therefore "closed_only" by
# default: the ring is drawn for S. thiotaurini and left blank on the draft
# sectors rather than inviting a reading it cannot support.
#
#   Rscript scripts/23_circos_plot.R analysis/40_genome_comparison
# ===========================================================================
suppressPackageStartupMessages({
  ok <- requireNamespace("circlize", quietly = TRUE)
})
if (!ok)
  stop("circlize is not installed. Install it into a personal library:\n",
       "    Rscript -e 'install.packages(\"circlize\", repos=\"https://cloud.r-project.org\")'",
       call. = FALSE)
library(circlize)

args <- commandArgs(trailingOnly = TRUE)
DIR  <- if (length(args)) args[1] else "analysis/40_genome_comparison"
OUTD <- if (length(args) > 1) args[2] else DIR

# --- settings --------------------------------------------------------------
LINK_MODE  <- "contigs"     # "contigs" | "conserved" | "category" | "all" | "none"
HL_CONTIGS <- c("ctg 1")    # for LINK_MODE "contigs": accessions or short
                            # labels. "ctg 1" is CDXHCG010000001.1, the
                            # 1.78 Mb contig carrying 897 orthologues.
RHO_MIN    <- 0.7           # a contig counts as collinear above this |rho|.
                            # No P32 contig reaches it, so LINK_MODE
                            # "conserved" selects nothing by design.
CATEGORIES <- c("Lipid A biosynthesis", "O-antigen", "Flagellar assembly",
                "Type VI secretion", "Sulfur oxidation", "Nitrogen fixation")
# Contigs shorter than this are not drawn. At 50 kb the ring left out 462 of
# the 4,135 T. endolucinida genes (11%), which is more than a figure legend
# can carry; at 20 kb it leaves out 105 (2.5%). The atlas uses the same value
# so the two figures report the same coverage for the same genome.
MIN_CONTIG <- 20000
MAX_LINKS  <- 2500          # safety valve

# GC skew: "closed_only" draws it only for genomes assembled into at most
# CLOSED_MAX sequences; "all" draws it everywhere (not recommended for a
# draft); "none" omits the ring entirely.
#
# Default "none". The ring could only ever be drawn for one of the two
# genomes, it supports no claim made in the paper, and its conventional
# purple/green pair collides with the genome colours in the sector bars
# (Sedimenticola #6A3D9A, Thiodiazotropha #117733), which would give purple
# and green two meanings apiece in one legend. To restore it, set
# "closed_only" and use the distinct pair below.
SKEW       <- "none"
CLOSED_MAX <- 2
SKEW_POS   <- "#CC79A7"     # used only when SKEW is not "none"
SKEW_NEG   <- "#009E73"

# A sector is labelled when it covers at least this fraction of the drawn
# ring, or when its links are highlighted. Gating on a fraction rather than
# on MIN_CONTIG means lowering MIN_CONTIG adds sectors without burying the
# figure in unreadable labels.
LABEL_MIN_FRAC <- 0.012

# Degrees of blank space shared out between contigs within a genome, and the
# wider gap separating the two genomes. The budget keeps the layout stable
# when MIN_CONTIG changes; GAP_WITHIN_MAX caps it, because with only a few
# sectors an evenly divided budget would make the within-genome gaps as wide
# as the between-genome one and the two halves would stop reading as two
# genomes.
GAP_BUDGET     <- 34
GAP_WITHIN_MAX <- 2.5
GAP_GENOME     <- 12

COL_SED  <- "#6A3D9A"       # matches Sedimenticola in Figures 1-5
COL_ENDO <- "#117733"
# GC content uses a brown/teal diverging pair rather than the usual red/blue,
# so that red and blue are reserved for the shared/absent distinction in the
# companion atlas figure. The two figures share this palette deliberately.
GC_HI    <- "#8C510A"
GC_LO    <- "#01665E"
G_ENDO   <- "Thiodiazotropha_endolucinida"
G_SED    <- "Sedimenticola_thiotaurini"

rd <- function(f, required = TRUE) {
  p <- file.path(DIR, f)
  if (!file.exists(p)) {
    if (required)
      stop(f, " not found in ", DIR, " - run 22_circos_prep.py first.",
           call. = FALSE)
    return(NULL)
  }
  read.delim(p, stringsAsFactors = FALSE)
}
kary  <- rd("circos_karyotype.tsv")
gc    <- rd("circos_gc.tsv")
dens  <- rd("circos_gene_density.tsv")
links <- rd("circos_links.tsv")
idn   <- rd("circos_identity.tsv", required = FALSE)   # for the gene census

kary_all <- kary        # kept unfiltered: the census and the closed-genome
                        # test must both be computed against the whole
                        # assembly, not against what survives MIN_CONTIG.

rho_file <- file.path(DIR, "gene_order_conservation.tsv")
rho <- if (file.exists(rho_file)) {
  read.delim(rho_file, stringsAsFactors = FALSE)
} else {
  data.frame(contig = character(), abs_rho = numeric())
}

# Which genomes are closed enough for GC skew to mean anything.
n_seq_of <- table(kary_all$genome)
closed_genomes <- names(n_seq_of)[n_seq_of <= CLOSED_MAX]

# --- sector labels, built on the FULL karyotype ----------------------------
# Labels are needed before filtering, because HL_CONTIGS may be given as short
# labels and a highlighted contig must survive the size filter.
mklab <- function(k) {
  b <- sub("\\.[0-9]+$", "", k$contig)
  l <- ifelse(k$genome == G_ENDO,
              sub("^[A-Za-z]+[0-9]{2}0*([0-9]+)$", "ctg \\1", b), b)
  i <- which(k$genome == G_SED)
  if (length(i) > 1) {
    pl <- i[which.min(k$length[i])]
    l[pl] <- paste0(l[pl], " (plasmid)")
  }
  setNames(l, k$contig)
}
slab_all <- mklab(kary)

collinear <- rho$contig[!is.na(rho$abs_rho) & rho$abs_rho >= RHO_MIN]
hl_resolved <- unique(c(intersect(HL_CONTIGS, kary$contig),
                        names(slab_all)[slab_all %in% HL_CONTIGS]))

# --- sectors ---------------------------------------------------------------
# A contig below MIN_CONTIG is still drawn when its links are highlighted:
# filtering out the very contigs the figure is meant to show would be
# self-defeating, and it is what made only ctg 10 appear previously.
must <- switch(LINK_MODE,
               contigs   = hl_resolved,
               conserved = collinear,
               character(0))
small_kept <- intersect(must, kary$contig[kary$length < MIN_CONTIG])
kary <- kary[kary$length >= MIN_CONTIG | kary$genome == G_SED |
             kary$contig %in% must, ]
kary <- kary[order(kary$genome != G_SED, kary$order), ]   # Sedimenticola first

sectors <- kary$contig

# --- census: how much of each assembly the ring actually accounts for ------
# This is the number the figure legend has to carry. Omitting short contigs
# is normal and defensible; omitting them silently is not, and base pairs
# alone understate the loss, because short contigs are where fragmented and
# partial CDS accumulate.
census <- function(genome) {
  k <- kary_all[kary_all$genome == genome, ]
  if (!nrow(k)) return(NULL)
  d <- k$contig %in% sectors
  out <- list(label    = genome,
              n_all    = nrow(k),       n_drawn  = sum(d),
              bp_all   = sum(k$length), bp_drawn = sum(k$length[d]),
              g_all    = NA_integer_,   g_drawn  = NA_integer_)
  if (!is.null(idn) && all(c("genome", "contig") %in% names(idn))) {
    i <- idn[idn$genome == genome, ]
    if (nrow(i)) {
      out$g_all   <- nrow(i)
      out$g_drawn <- sum(i$contig %in% sectors)
    }
  }
  out
}
cen <- Filter(Negate(is.null), lapply(unique(kary_all$genome), census))
names(cen) <- vapply(cen, `[[`, "", "label")

for (cc in cen) {
  message(sprintf("%s: %d of %d sequences drawn, %s of %s bp (%.1f%%)",
                  cc$label, cc$n_drawn, cc$n_all,
                  format(cc$bp_drawn, big.mark = ","),
                  format(cc$bp_all, big.mark = ","),
                  100 * cc$bp_drawn / cc$bp_all))
  if (!is.na(cc$g_all))
    message(sprintf("    genes on drawn sequences: %d of %d (%.1f%%); %d omitted",
                    cc$g_drawn, cc$g_all, 100 * cc$g_drawn / cc$g_all,
                    cc$g_all - cc$g_drawn))
}
for (cc in cen) {
  if (!is.na(cc$g_all) && (cc$g_all - cc$g_drawn) > 50)
    message(sprintf("NOTE: %d genes of %s sit on contigs below %d bp and are not represented.",
                    cc$g_all - cc$g_drawn, cc$label, MIN_CONTIG),
            "\n  Lower MIN_CONTIG if a reader could ask where they went.")
}
if (length(small_kept))
  message(sprintf("  kept below the cutoff because highlighted: %s",
                  paste(slab_all[small_kept], collapse = ", ")))

gcol <- setNames(ifelse(kary$genome == G_SED, COL_SED, COL_ENDO), sectors)
slab <- slab_all[sectors]

# Label sectors wide enough to carry one, any highlighted sector, and every
# sequence of a closed genome - the Sedimenticola plasmid is only 0.4% of the
# ring and would otherwise appear as an unexplained sliver.
lab_ok <- setNames(kary$length / sum(kary$length) >= LABEL_MIN_FRAC |
                   kary$contig %in% hl_resolved |
                   kary$genome %in% closed_genomes, sectors)

bed_init <- data.frame(chr = factor(sectors, levels = sectors),
                       start = 0, end = kary$length)

keep <- function(d) d[d$contig %in% sectors, , drop = FALSE]
gc   <- keep(gc); dens <- keep(dens)
links <- links[links$endo_contig %in% sectors & links$sed_contig %in% sectors, ]

# A larger gap between the two genomes than within each, so the two halves
# read as two genomes rather than one ring. The within-genome gaps share a
# fixed budget, so adding sectors narrows the gaps instead of eating the ring.
n_sed  <- sum(kary$genome == G_SED)
n_endo <- nrow(kary) - n_sed
within <- min(GAP_WITHIN_MAX,
              max(0.3, GAP_BUDGET / max(1, nrow(kary) - 2)))
gaps   <- c(rep(within, max(0, n_sed - 1)), GAP_GENOME,
            rep(within, max(0, n_endo - 1)), GAP_GENOME)
stopifnot(length(gaps) == nrow(kary))
message(sprintf("sectors: %d Sedimenticola, %d Thiodiazotropha (gap %.2f deg)",
                n_sed, n_endo, within))

# --- which links to colour -------------------------------------------------
if (LINK_MODE == "contigs") {
  if (!length(hl_resolved))
    stop("HL_CONTIGS matched no sector. Available labels include:\n  ",
         paste(utils::head(slab_all[kary$genome == G_ENDO], 12), collapse = ", "),
         call. = FALSE)
  message("highlighting: ", paste(slab[hl_resolved], collapse = ", "))
}

links$hl <- switch(
  LINK_MODE,
  contigs   = links$endo_contig %in% hl_resolved,
  conserved = links$endo_contig %in% collinear,
  category  = links$category %in% CATEGORIES,
  all       = rep(TRUE, nrow(links)),
  none      = rep(FALSE, nrow(links)),
  stop("LINK_MODE must be contigs, conserved, category, all or none",
       call. = FALSE))
message(sprintf("links: %d total, %d highlighted (mode '%s')",
                nrow(links), sum(links$hl), LINK_MODE))
if (nrow(links) > MAX_LINKS) {
  message("  more than ", MAX_LINKS, " links; background links thinned")
  bg <- which(!links$hl)
  links <- links[c(which(links$hl),
                   sample(bg, min(length(bg), MAX_LINKS - sum(links$hl)))), ]
}

# GC skew is restricted to the closed genome(s); on the remaining sectors the
# track is simply empty.
skew_contigs <- switch(
  SKEW,
  closed_only = kary$contig[kary$genome %in% closed_genomes],
  all         = sectors,
  none        = character(0),
  stop("SKEW must be closed_only, all or none", call. = FALSE))
if (SKEW == "closed_only")
  message("GC skew drawn for: ",
          if (length(closed_genomes)) paste(closed_genomes, collapse = ", ")
          else "no genome (none is closed)")

draw <- function() {
  circos.clear()
  # canvas.xlim/ylim wider than the default (-1, 1) leaves space outside the
  # circle so the contig labels are not clipped at the plot edge.
  circos.par(start.degree = 90, gap.after = gaps, cell.padding = c(0, 0, 0, 0),
             track.margin = c(0.004, 0.004), points.overflow.warning = FALSE,
             canvas.xlim = c(-1.32, 1.32), canvas.ylim = c(-1.32, 1.32))
  circos.genomicInitialize(bed_init, plotType = NULL)

  # 1. sector bars, coloured by genome
  circos.track(ylim = c(0, 1), track.height = 0.045, bg.border = NA,
               panel.fun = function(x, y) {
    s <- CELL_META$sector.index
    circos.rect(CELL_META$xlim[1], 0, CELL_META$xlim[2], 1,
                col = gcol[s], border = NA)
    # Contig labels outside the ring. Accessions are shortened to their
    # distinguishing part: MARB01000013.1 -> ctg 13, CP011412.1 -> CP011412.
    if (isTRUE(lab_ok[[s]]))
      circos.text(CELL_META$xcenter, 1.9, slab[[s]], cex = 0.40,
                  facing = "clockwise", niceFacing = TRUE, adj = c(0, 0.5))
  })

  # 2. a Mb axis, sparse enough to stay readable
  circos.track(ylim = c(0, 1), track.height = 0.02, bg.border = NA,
               panel.fun = function(x, y) {
    if (CELL_META$xlim[2] > 3e5)
      circos.axis(h = "top", major.at = seq(0, CELL_META$xlim[2], by = 5e5),
                  labels = paste0(seq(0, CELL_META$xlim[2], by = 5e5) / 1e6, "M"),
                  labels.cex = 0.3, major.tick.length = mm_y(0.6))
  })

  # 3. GC content, as deviation from the overall mean of each genome
  gmean <- tapply(gc$gc, gc$genome, mean)
  gcb <- data.frame(chr = gc$contig, start = gc$start, end = gc$end,
                    value = gc$gc - gmean[gc$genome])
  rng <- max(abs(gcb$value), na.rm = TRUE)
  # bg.border = NA throughout: circos.genomicTrack otherwise frames every
  # cell in black, which reads as a box drawn round each contig's track.
  circos.genomicTrack(gcb, track.height = 0.10, ylim = c(-rng, rng),
                      bg.border = NA,
                      panel.fun = function(region, value, ...) {
    circos.genomicLines(region, value, type = "h", baseline = 0,
                        col = ifelse(value[[1]] > 0, GC_HI, GC_LO),
                        lwd = 0.5, ...)
  })

  # 4. GC skew, (G-C)/(G+C), on the closed genome only. The sign flip marks
  # the replication origin and terminus; see the header for why the draft
  # sectors are deliberately left blank.
  skew_drawn <- FALSE
  if ("skew" %in% names(gc) && length(skew_contigs)) {
    sk <- gc[gc$contig %in% skew_contigs, ]
    if (nrow(sk)) {
      skb <- data.frame(chr = sk$contig, start = sk$start, end = sk$end,
                        value = sk$skew)
      srng <- quantile(abs(skb$value), 0.99, na.rm = TRUE)
      circos.genomicTrack(skb, track.height = 0.09, ylim = c(-srng, srng),
                          bg.border = NA,
                          panel.fun = function(region, value, ...) {
        circos.genomicLines(region, value, type = "h", baseline = 0,
                            col = ifelse(value[[1]] > 0, SKEW_POS, SKEW_NEG),
                            lwd = 0.5, ...)
      })
      skew_drawn <- TRUE
    }
  }

  # 5. coding density, forward strand outward and reverse strand inward
  if (all(c("n_fwd", "n_rev") %in% names(dens))) {
    db <- data.frame(chr = dens$contig, start = dens$start, end = dens$end,
                     fwd = dens$n_fwd, rev = -dens$n_rev)
    m <- quantile(c(db$fwd, -db$rev), 0.99, na.rm = TRUE)
    circos.genomicTrack(db, track.height = 0.10, ylim = c(-m, m),
                        bg.border = NA,
                        panel.fun = function(region, value, ...) {
      circos.genomicLines(region, value[1], type = "h", baseline = 0,
                          col = "#444444", lwd = 0.4, ...)
      circos.genomicLines(region, value[2], type = "h", baseline = 0,
                          col = "#999999", lwd = 0.4, ...)
    })
  } else {
    db <- data.frame(chr = dens$contig, start = dens$start, end = dens$end,
                     value = dens$n_genes)
    circos.genomicTrack(db, track.height = 0.08, bg.border = NA,
                        ylim = c(0, quantile(db$value, 0.99, na.rm = TRUE)),
                        panel.fun = function(region, value, ...) {
      circos.genomicLines(region, value, type = "h", baseline = 0,
                          col = "#777777", lwd = 0.4, ...)
    })
  }

  # 6. links between orthologous genes
  if (LINK_MODE != "none" && nrow(links)) {
    W <- 400   # links are drawn between points; give them a little width
    slen <- setNames(kary$length, kary$contig)
    mk <- function(d, side) {
      ch <- d[[paste0(side, "_contig")]]
      po <- d[[paste0(side, "_pos")]]
      L  <- slen[ch]
      # Clamp to the sector: without this circlize warns that a link end is
      # drawn outside its sector whenever a gene sits within W of a contig end.
      data.frame(chr   = ch,
                 start = pmax(0, pmin(po - W, L - 1)),
                 end   = pmin(L, pmax(po + W, 1)))
    }
    bgl <- links[!links$hl, ]
    hll <- links[links$hl, ]
    if (nrow(bgl))
      circos.genomicLink(mk(bgl, "endo"), mk(bgl, "sed"),
                         col = adjustcolor("#999999", alpha.f = 0.05),
                         border = NA)
    if (nrow(hll))
      circos.genomicLink(mk(hll, "endo"), mk(hll, "sed"),
                         col = adjustcolor("#E69F00", alpha.f = 0.45),
                         border = NA)
  }

  circos.clear()
  title(main = expression(paste(italic("Sedimenticola thiotaurini"),
                                "  and  ", italic("Ca."),
                                " Thiodiazotropha endolucinida")),
        cex.main = 0.95, line = 0.2)

  # Legend entries carry the drawn fraction of each assembly, so the figure
  # states its own coverage instead of leaving it to the caption.
  cs <- cen[[G_SED]]; ce <- cen[[G_ENDO]]
  sed_lab <- if (is.null(cs)) "S. thiotaurini" else
    sprintf("S. thiotaurini - %s (%.2f Mb)",
            if (cs$n_all <= 2) "chromosome + plasmid"
            else sprintf("%d sequences", cs$n_all),
            cs$bp_drawn / 1e6)
  endo_lab <- if (is.null(ce)) "Ca. T. endolucinida" else
    sprintf("Ca. T. endolucinida - %d of %d contigs, %.1f%% of %.2f Mb",
            ce$n_drawn, ce$n_all, 100 * ce$bp_drawn / ce$bp_all,
            ce$bp_all / 1e6)

  cols <- c(COL_SED, COL_ENDO, GC_HI, GC_LO)
  labs <- c(sed_lab, endo_lab, "GC above genome mean", "GC below genome mean")
  if (skew_drawn) {
    cols <- c(cols, SKEW_POS, SKEW_NEG)
    sfx  <- if (SKEW == "closed_only") " (closed genome)" else ""
    labs <- c(labs, paste0("GC skew positive", sfx),
                    paste0("GC skew negative", sfx))
  }
  cols <- c(cols, "#444444", "#999999", "#E69F00")
  labs <- c(labs, "CDS, forward strand", "CDS, reverse strand",
            switch(LINK_MODE,
                   contigs   = paste("orthologues of",
                                     paste(slab[hl_resolved], collapse = ", ")),
                   conserved = sprintf("orthologues on collinear contigs (|rho| >= %.1f)",
                                       RHO_MIN),
                   category  = "orthologues in the selected categories",
                   all       = "orthologue pairs", none = ""))

  par(xpd = NA)
  legend(x = 0, y = -1.26, xjust = 0.5, yjust = 1, ncol = 2, bty = "n",
         cex = 0.58, pch = 15, pt.cex = 1.2, x.intersp = 0.8,
         col = cols, legend = labs)
  # The one thing a reader cannot infer from the rings: that the draft
  # contigs are ordered by the position of their orthologues on the closed
  # genome, so adjacency between them is a layout artefact.
  mtext(paste("Draft contigs are ordered by the median position of their",
              "orthologues on the closed genome;",
              "\nadjacency across contig boundaries reflects that layout,",
              "not the assembly."),
        side = 1, line = 3.6, cex = 0.5, col = "#666666")
  par(xpd = FALSE)
}

dir.create(OUTD, recursive = TRUE, showWarnings = FALSE)
# PDF and SVG are both vector and stay sharp at any magnification; the PNG is
# for quick viewing and for slides. If a PDF looks blurry when zoomed, the
# viewer is rasterising it - the file itself holds no pixels.
for (ext in c("pdf", "svg", "png")) {
  f <- file.path(OUTD, paste0("Fig_genome_circos.", ext))
  if (ext == "pdf") {
    pdf(f, width = 9, height = 9.8)
  } else if (ext == "svg") {
    if (!isTRUE(capabilities("cairo"))) {
      message("  no cairo device - skipping SVG"); next
    }
    svg(f, width = 9, height = 9.8)
  } else {
    type <- if (isTRUE(capabilities("cairo"))) "cairo" else NA
    if (is.na(type)) { message("  no raster device - skipping PNG"); next }
    png(f, width = 9, height = 9.8, units = "in", res = 330, type = type)
  }
  par(mar = c(6.4, 1, 2.2, 1))
  draw()
  dev.off()
  message("  wrote ", basename(f))
}
