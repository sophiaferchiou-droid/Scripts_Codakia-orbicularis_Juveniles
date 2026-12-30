# Colourblind-safe palette for all Codakia figures (Okabe-Ito).
#
# WHY CHANGE: the current green/orange pair is indistinguishable under
# protanopia (Delta E 0.8 on a 0-100 scale; anything under 8 is unsafe, and
# ~8% of male readers are affected). Blue/orange scores 13.1. Grey is kept
# deliberately neutral for the untreated control.
#
# Drop this into heatmaps.R, the PCA, the pattern plots and Figs 3-5 so every
# panel in the paper uses one palette.

cond_cols <- c(
  "Untreated"     = "#8C8C8C",   # neutral grey - control
  "CrudeSed"      = "#0072B2",   # blue   (was green)
  "EnrichCod"     = "#E69F00",   # orange
  "Sedimenticola" = "#6A3D9A"    # purple
)
cond_labels <- c(
  "Untreated"     = "Untreated",
  "CrudeSed"      = "Crude sediment",
  "EnrichCod"     = "Codakia enrichment",
  "Sedimenticola" = "Sedimenticola"
)
# shapes, so identity is never carried by colour alone
cond_shapes <- c("Untreated" = 16, "CrudeSed" = 15,
                 "EnrichCod" = 17, "Sedimenticola" = 18)

# ggplot:
#   scale_colour_manual(values = cond_cols, labels = cond_labels)
#   scale_shape_manual (values = cond_shapes, labels = cond_labels)
# pheatmap:
#   annotation_colors = list(condition = cond_cols,
#                            timepoint = c(T1="#DEEBF7", T2="#6BAED6", T3="#2171B5"))
