# ===========================================================================
# Figure S4: what each expression pattern is made of.
#
# Figure S3 shows the mean trajectory of each pattern; this shows the gene
# families inside it and the direction of change from the first to the last
# time point. It is the figure that supports sentences of the form "P02
# contains five papain-family peptidases and caveolins, and rises from day 2
# to day 8".
#
#   CODAKIA_FIGDIR=analysis/30_figures Rscript scripts/06_pattern_functions.R
# ===========================================================================
if (!exists("COL")) {
  .a    <- commandArgs(trailingOnly = FALSE)
  .f    <- sub("^--file=", "", .a[grep("^--file=", .a)])
  .here <- if (length(.f)) dirname(normalizePath(.f, mustWork = FALSE)) else getwd()
  .try  <- character(0)
  .env  <- Sys.getenv("CODAKIA_SETUP", "")
  if (nzchar(.env)) .try <- c(.try, .env)
  for (.r in unique(c(.here, getwd()))) {
    .p <- .r
    for (.up in 0:4) {
      .try <- c(.try, file.path(.p, c("00_setup.R", "R/00_setup.R")))
      .p <- dirname(.p); if (.p == dirname(.p)) break
    }
  }
  .setup <- Filter(file.exists, unique(.try))[1]
  if (is.na(.setup)) {
    .subs <- unlist(lapply(unique(c(.here, getwd(), dirname(.here))), function(d)
      tryCatch(list.dirs(d, recursive = FALSE, full.names = TRUE),
               error = function(e) character(0))))
    .hit <- Filter(file.exists, file.path(.subs, "00_setup.R"))
    if (length(.hit)) .setup <- .hit[1]
  }
  if (is.na(.setup)) stop("Could not find 00_setup.R.", call. = FALSE)
  message("setup: ", .setup)
  source(.setup)
}
if (nzchar(Sys.getenv("CODAKIA_FIGDIR"))) FIGD <- Sys.getenv("CODAKIA_FIGDIR")
dir.create(FIGD, recursive = TRUE, showWarnings = FALSE)
FIGD <- normalizePath(FIGD)
message("figures -> ", FIGD)

MIN_GENES <- 2     # a category is shown if some pattern holds at least this many
EVAL_MAX  <- 1e-10

# --- functional categories -------------------------------------------------
# Matched against the InterProScan description and the Swiss-Prot description
# together, with word boundaries. Edit freely: these are the families the
# paper discusses, and the figure is only as good as this list.
CATS <- c(
  "Papain-family peptidases"      = "\\bpapain|peptidase C1|cysteine peptidase",
  "Caveolins"                     = "\\bcaveolin",
  "Aminoacyl-tRNA ligases"        = "aminoacyl-tRNA|tRNA ligase|tRNA synthetase",
  "Heat-shock chaperones"         = "heat shock|\\bHSP[0-9]|chaperone|\\bBiP\\b|Stress-70",
  "E3 ubiquitin ligases"          = "E3 ubiquitin|RING finger E3|RBR family|ubiquitin-protein ligase",
  "Ubiquitin-conjugating enzymes" = "[Uu]biquitin-conjugating|NEDD8-conjugating",
  "Autophagy"                     = "[Aa]utophagy|sequestosome|Atg8",
  "TIR / Toll-like receptors"     = "Toll/interleukin-1|Toll-like receptor",
  "NF-kappa-B"                    = "NF-kappa|NF-kB",
  "Alternative oxidase"           = "[Aa]lternative oxidase",
  "Nitrogen transport"            = "[Aa]mmonium|urea transporter|[Nn]itrate transporter|[Gg]lutamine synthetase",
  "Dual oxidase / peroxidase"     = "[Dd]ual oxidase|[Hh]aem peroxidase",
  "Hexosamine biosynthesis"       = "[Gg]lucosamine-fructose|hexosamine",
  "Glutathione transferases"      = "[Gg]lutathione transferase|glutathione S-transferase",
  "Oxidoreductases (FAD/NAD)"     = "FAD/NAD|oxidoreductase",
  "Zinc fingers"                  = "[Zz]inc finger",
  "bZIP / Ets transcription factors" = "\\bbZIP|\\bEts\\b|basic-leucine zipper")

# --- inputs ----------------------------------------------------------------
find_one <- function(pat, extra = character(0)) {
  cand <- c(extra, file.path(CSVD, c("Patterns", ".")))
  hit <- Filter(file.exists, file.path(c(file.path(CSVD, "Patterns"), CSVD), pat))
  if (length(hit)) return(hit[1])
  roots <- Filter(dir.exists, unique(c(CSVD, dirname(CSVD), getwd(),
                                       file.path(getwd(), "analysis"))))
  f <- unique(unlist(lapply(roots, function(r)
    tryCatch(list.files(r, pattern = paste0("^", gsub("\\.", "\\\\.", pat), "$"),
                        recursive = TRUE, full.names = TRUE),
             error = function(e) character(0)))))
  if (length(f) > 1)
    message("NOTE: several files named ", pat, "; using the first:\n  ",
            paste(f, collapse = "\n  "))
  if (length(f)) f[1] else NA_character_
}

LFC_FILE <- find_one("pattern_lfc_matrix_vs_UntrT1.csv")
if (is.na(LFC_FILE)) stop("pattern_lfc_matrix_vs_UntrT1.csv not found.",
                          call. = FALSE)
message("pattern matrix: ", LFC_FILE)
lfc <- read.csv(LFC_FILE, stringsAsFactors = FALSE)

ANN_FILE <- find_one("gene_annotation_master.tsv")
ann <- if (!is.na(ANN_FILE)) {
  message("annotation: ", ANN_FILE)
  read.delim(ANN_FILE, stringsAsFactors = FALSE, quote = "",
             na.strings = c("", "NA"))
} else {
  message("NOTE: gene_annotation_master.tsv not found - InterPro text only.")
  data.frame(gene_id = character(), sprot_desc = character(),
             sprot_evalue = character(), stringsAsFactors = FALSE)
}

GRP <- grep("_T[0-9]+$", names(lfc), value = TRUE)
TP  <- unique(sub("^.*_", "", GRP))
TP  <- TP[order(as.integer(sub("^T", "", TP)))]
first_tp <- TP[1]; last_tp <- TP[length(TP)]

# Report the per-pattern sizes so they can be checked against Figure S3.
np <- table(lfc$pattern)
message(sprintf("patterns: %d, genes: %d", length(np), nrow(lfc)))
message("  ", paste(sprintf("%s n=%d", names(np), as.integer(np)),
                    collapse = ", "))

# --- the text searched for each gene ---------------------------------------
i  <- match(lfc$gene_id, ann$gene_id)
ev <- suppressWarnings(as.numeric(ann$sprot_evalue[i]))
sp <- ann$sprot_desc[i]
ip <- if ("interpro_desc" %in% names(lfc)) lfc$interpro_desc else rep(NA, nrow(lfc))
# Both sources are searched: a family may be named by one and not the other.
hay <- paste(ifelse(is.na(ip), "", ip),
             ifelse(!is.na(sp) & !is.na(ev) & ev <= EVAL_MAX, sp, ""))

# --- change from the first to the last time point --------------------------
d_first <- as.matrix(lfc[, paste(ARMS, first_tp, sep = "_")[
  paste(ARMS, first_tp, sep = "_") %in% GRP], drop = FALSE])
d_last  <- as.matrix(lfc[, paste(ARMS, last_tp, sep = "_")[
  paste(ARMS, last_tp, sep = "_") %in% GRP], drop = FALSE])
storage.mode(d_first) <- storage.mode(d_last) <- "double"
delta <- rowMeans(d_last, na.rm = TRUE) - rowMeans(d_first, na.rm = TRUE)

# --- category x pattern ----------------------------------------------------
rows <- do.call(rbind, lapply(names(CATS), function(cn) {
  hit <- grepl(CATS[[cn]], hay, perl = TRUE)
  if (!any(hit)) return(NULL)
  do.call(rbind, lapply(sort(unique(lfc$pattern)), function(p) {
    k <- hit & lfc$pattern == p
    if (!any(k)) return(NULL)
    data.frame(category = cn, pattern = p, n = sum(k),
               delta = mean(delta[k], na.rm = TRUE), stringsAsFactors = FALSE)
  }))
}))
if (is.null(rows)) stop("No category matched any gene - check CATS.",
                        call. = FALSE)

keep <- unique(rows$category[rows$n >= MIN_GENES])
rows <- rows[rows$category %in% keep, ]
rows$category <- factor(rows$category, levels = rev(names(CATS)[names(CATS) %in% keep]))
rows$pattern  <- factor(rows$pattern, levels = sort(unique(lfc$pattern)))
message(sprintf("%d categories shown (>= %d genes in some pattern)",
                length(keep), MIN_GENES))

lim <- max(abs(rows$delta), na.rm = TRUE)
p <- ggplot(rows, aes(pattern, category)) +
  geom_point(aes(size = n, fill = delta), shape = 21, colour = "#555555",
             stroke = .25) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                       midpoint = 0, limits = c(-lim, lim),
                       name = sprintf("mean change\n%s to %s (log2)",
                                      first_tp, last_tp)) +
  scale_size_area(max_size = 7, breaks = scales::breaks_pretty(4),
                  name = "genes") +
  labs(x = NULL, y = NULL,
       title = "Composition and direction of each expression pattern",
       caption = paste0(
         "Dot area gives the number of genes of that family in the pattern; ",
         "fill gives the mean change in expression from\n", first_tp, " to ",
         last_tp, ", averaged over all treatments, so red families rise over ",
         "the experiment and blue families fall.\nFamilies are matched against ",
         "InterProScan and Swiss-Prot descriptions; only those with at least ",
         MIN_GENES, " genes\nin some pattern are shown.")) +
  theme_codakia() +
  theme(panel.grid.major = element_line(colour = "#F2F2F2", linewidth = .25),
        axis.text.y = element_text(size = 6.6),
        axis.text.x = element_text(size = 7, face = "bold"),
        legend.position = "right",
        legend.title = element_text(size = 6.4),
        legend.text = element_text(size = 6))

H <- max(3.4, 0.26 * length(keep) + 2.1)
save_fig(p, "FigS4_pattern_composition", 8.6, H)

# Companion table, so the counts in the text can be quoted from a file.
out <- rows[order(rows$pattern, -rows$n), c("pattern", "category", "n", "delta")]
out$delta <- round(out$delta, 3)
names(out)[4] <- sprintf("mean_delta_%s_to_%s", first_tp, last_tp)
write.table(out, file.path(FIGD, "TableS_pattern_composition.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
message("  wrote TableS_pattern_composition.tsv (", nrow(out), " rows)")
