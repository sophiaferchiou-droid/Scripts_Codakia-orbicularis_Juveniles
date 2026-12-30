# ===========================================================================
# Shared setup: paths, palette, theme, helpers.
# Sourced by every other script. Nothing here writes output.
# ===========================================================================
suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(tidyr); library(scales)
  library(patchwork)
})

# --- paths -----------------------------------------------------------------
# BASE is the 'reproduce' folder: the one containing data/ and R/.
#
# Resolved in this order:
#   1. the CODAKIA_BASE environment variable, if set
#   2. the script's own location, when run with Rscript
#   3. a search upwards from the working directory for a folder containing
#      data/CSV_Lukas_Report  -- this is the path taken when the file is
#      sourced interactively in RStudio, where (2) is unavailable
# If none of those finds the data, we stop with instructions rather than
# continuing with an empty file list and failing later with a cryptic error.
.has_data <- function(p)
  dir.exists(file.path(p, "data", "CSV_Lukas_Report"))

.find_base <- function() {
  e <- Sys.getenv("CODAKIA_BASE", unset = NA)
  if (!is.na(e) && nzchar(e)) return(normalizePath(e, mustWork = FALSE))

  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) {
    p <- normalizePath(file.path(dirname(f[1]), ".."), mustWork = FALSE)
    if (.has_data(p)) return(p)
  }

  # interactive: walk up from the working directory, and also try ./R/..
  p <- normalizePath(getwd(), mustWork = FALSE)
  for (i in 0:4) {
    if (.has_data(p)) return(p)
    up <- normalizePath(file.path(p, ".."), mustWork = FALSE)
    if (identical(up, p)) break
    p <- up
  }
  NA_character_
}

if (!exists("BASE") || !.has_data(BASE)) BASE <- .find_base()

if (is.na(BASE)) {
  stop("Could not locate the 'reproduce' folder (the one containing ",
       "data/CSV_Lukas_Report).\n",
       "  Working directory is: ", getwd(), "\n\n",
       "  Fix it in one of these ways:\n",
       "    setwd(\"/path/to/paper_out/reproduce\")   # then source again\n",
       "  or\n",
       "    Sys.setenv(CODAKIA_BASE = \"/path/to/paper_out/reproduce\")\n",
       "  or run from a shell:  bash run_all_R.sh",
       call. = FALSE)
}

DATA <- file.path(BASE, "data")
CSVD <- file.path(DATA, "CSV_Lukas_Report")
AUD  <- file.path(DATA, "audit")
OUTD <- Sys.getenv("CODAKIA_OUT", unset = file.path(BASE, "out_R"))
FIGD <- file.path(OUTD, "figures")
dir.create(FIGD, showWarnings = FALSE, recursive = TRUE)
message("BASE: ", BASE)
message("OUT : ", OUTD)

ALPHA <- 0.05
LFC   <- 1

# --- palette ---------------------------------------------------------------
# Okabe-Ito, colourblind-safe. The previous green/orange pair was
# indistinguishable under protanopia (Delta E 0.8; blue/orange is 13.1).
ARMS <- c("Untreated", "CrudeSed", "EnrichCod", "Sedimenticola")
COL  <- c(Untreated = "#8C8C8C", CrudeSed = "#0072B2",
          EnrichCod = "#E69F00", Sedimenticola = "#6A3D9A")
LAB  <- c(Untreated = "Untreated", CrudeSed = "Crude sediment",
          EnrichCod = "Codakia enrichment", Sedimenticola = "Sedimenticola")
SHP  <- c(Untreated = 16, CrudeSed = 15, EnrichCod = 17, Sedimenticola = 18)
TPS  <- c("T1", "T2", "T3")
DAYS <- c(T1 = 2, T2 = 4, T3 = 8)
TP_LAB <- sprintf("%s\n(day %d)", TPS, DAYS[TPS]); names(TP_LAB) <- TPS

# --- theme -----------------------------------------------------------------
theme_codakia <- function(base_size = 8) {
  theme_bw(base_size = base_size) +
    theme(
      panel.border     = element_blank(),
      axis.line        = element_line(colour = "#444444", linewidth = .25),
      panel.grid.minor = element_blank(),
      panel.grid.major.x = element_blank(),
      panel.grid.major.y = element_line(colour = "#EFEFEF", linewidth = .25),
      axis.text        = element_text(colour = "#444444"),
      axis.title       = element_text(colour = "#222222"),
      plot.title       = element_text(face = "bold", size = base_size + .5,
                                      hjust = 0),
      plot.title.position = "plot",
      plot.caption     = element_text(colour = "#666666", hjust = 0,
                                      size = base_size - 1.6),
      plot.caption.position = "plot",
      legend.key       = element_blank(),
      legend.background = element_blank(),
      strip.background = element_blank(),
      strip.text       = element_text(face = "bold", hjust = 0,
                                      size = base_size - .6)
    )
}

# ggplot2 3.5 renamed inside-panel legend placement. Support both, so the
# same script runs on an older cluster R and on a current one.
legend_inside <- function(x, y, just = c(0, .5)) {
  if (utils::packageVersion("ggplot2") >= "3.5.0")
    theme(legend.position = "inside",
          legend.position.inside = c(x, y), legend.justification = just)
  else
    theme(legend.position = c(x, y), legend.justification = just)
}

save_fig <- function(p, name, width, height) {
  for (ext in c("pdf", "png")) {
    ggsave(file.path(FIGD, paste0(name, ".", ext)), p,
           width = width, height = height, dpi = 330,
           device = ext, bg = "white")
  }
  message("  wrote ", name)
}

# --- data helpers -----------------------------------------------------------
read_contrast <- function(name) {
  f <- file.path(CSVD, paste0(name, ".annotated.csv"))
  if (!file.exists(f)) f <- file.path(CSVD, paste0(name, ".csv"))
  if (!file.exists(f)) return(NULL)
  read.csv(f, stringsAsFactors = FALSE)
}

is_sig <- function(d) !is.na(d$padj) & d$padj < ALPHA &
                      abs(d$log2FoldChange) > LFC

arm_factor <- function(x) factor(x, levels = ARMS)
tp_factor  <- function(x) factor(x, levels = TPS)
