# =============================================================================
# Figure 7 - Acoustic typology of the 15 forest sites: hierarchical structure
#            (dendrogram) + per-index cluster labels (letter matrix)
# CHAOS: Composite Harmonics from Organic Signals
#
# Top: hierarchical clustering of the sites on their typology distance
#      (1 - proportion of the six indices for which two sites share a cluster
#      label), Ward.D2 linkage, tree cut at k = 4; branches and site labels
#      coloured by the four groups.
# Bottom: for each site (column) and index (row), the letter code of the
#      cluster it belongs to, coloured by cluster (tomato / slateblue):
#      RMS & SFM  E/L = early/late risers ; ACI & Ht  S/V = seasonal/volatile ;
#      Hf  Lo/Hi = lower/higher values    ; ZCR  LS/HS = low/high spring.
#
# Input : output/per_second_metrics.csv
# Output: output/figure7_typology.{pdf,png,tiff}
# Reproducible: set.seed(42).
#
# NOTE: the two panels share a single coordinate system (dendrogram in the
# positive y-band, matrix in the negative y-band) so columns are guaranteed to
# align. The layout parameters flagged "# tune" below may need small
# adjustments depending on device size / font.
# =============================================================================

rm(list = ls())
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(tibble)
  library(dendextend)
  library(here)
})
set.seed(42)
OUT_DIR <- here("output")

norm01 <- function(x) { r <- range(x, na.rm = TRUE); if (diff(r) < 1e-9) x*0 else (x-r[1])/diff(r) }

METS       <- c("rms", "aci", "Ht", "SFM", "Hf", "zcr")
label_map  <- c(rms="RMS", aci="ACI", Ht="Ht", SFM="SFM", Hf="Hf", zcr="ZCR")
metric_lv  <- unname(label_map[METS])
pal_group  <- c("#5E4FA2", "#66A61E", "#E6AB02", "#E7298A")
col_red    <- "tomato3"; col_blue <- "slateblue4"
red_levels <- c("early risers", "seasonal", "lower values", "high spring")

# ---- data & per-index clustering --------------------------------------------
pr <- read.csv(file.path(OUT_DIR, "per_second_metrics.csv"))
cluster_of <- list()
for (m in METS) {
  W <- pr |> group_by(site) |> mutate(v = norm01(.data[[m]])) |> ungroup() |>
    select(site, second, v) |> pivot_wider(names_from = second, values_from = v) |>
    column_to_rownames("site") |> as.matrix()
  W[is.na(W)] <- 0
  sc <- prcomp(W, center = TRUE, scale. = FALSE)$x[, 1:2]
  cluster_of[[m]] <- setNames(kmeans(sc, centers = 2, nstart = 25)$cluster, rownames(W))
}

manual_labels <- data.frame(
  metric  = rep(metric_lv, each = 2),
  cluster = rep(c(1, 2), times = 6),
  label   = c("late risers","early risers", "volatile","seasonal",
              "volatile","seasonal",         "late risers","early risers",
              "higher values","lower values","low spring","high spring"),
  stringsAsFactors = FALSE)

typ <- bind_rows(lapply(METS, function(m)
  data.frame(site = names(cluster_of[[m]]), metric = label_map[[m]],
             cluster = as.integer(cluster_of[[m]])))) |>
  left_join(manual_labels, by = c("metric","cluster")) |>
  select(site, metric, label) |>
  pivot_wider(names_from = metric, values_from = label) |>
  select(site, all_of(metric_lv)) |> arrange(site)

# ---- typology distance + Ward.D2 clustering ---------------------------------
labmat <- as.matrix(typ[, metric_lv]); rownames(labmat) <- typ$site
n <- nrow(labmat)
sim <- matrix(0, n, n, dimnames = list(rownames(labmat), rownames(labmat)))
for (i in 1:n) for (j in 1:n) sim[i, j] <- mean(labmat[i, ] == labmat[j, ])
hc  <- hclust(as.dist(1 - sim), method = "ward.D2")
grp <- cutree(hc, k = 4)
ord <- hc$order; sites_ord <- hc$labels[ord]
grp_by_leaf <- unique(grp[ord])
grp_col <- setNames(pal_group[seq_along(grp_by_leaf)], as.character(grp_by_leaf))

dend <- as.dendrogram(hc)
dend <- color_branches(dend, clusters = match(grp[labels(dend)], grp_by_leaf),
                       col = unname(grp_col[as.character(grp_by_leaf)]))

# ---- letter code + colour per (index, label) --------------------------------
letter_of <- function(idx, lab) {
  switch(paste(idx, lab),
    "RMS early risers"="E","RMS late risers"="L",
    "SFM early risers"="E","SFM late risers"="L",
    "ACI seasonal"="S","ACI volatile"="V",
    "Ht seasonal"="S","Ht volatile"="V",
    "Hf lower values"="Lo","Hf higher values"="Hi",
    "ZCR low spring"="LS","ZCR high spring"="HS", "?")
}
rows_disp <- c("RMS","ACI","Ht","Hf","SFM","ZCR")
nr <- length(rows_disp)
gap   <- 0.45                                   # vertical spacing between matrix rows (tune)
yrows <- -seq(0.9, by = gap, length.out = nr)   # matrix row y-positions
grp_sizes <- as.integer(table(factor(grp[ord], levels = grp_by_leaf)))
sep_x <- head(cumsum(grp_sizes), -1) + 0.5       # group separators

# ---- draw (single coordinate system) ----------------------------------------
draw_fig7 <- function() {
  par(mar = c(0.5, 3.6, 1.2, 0.6), xpd = NA)
  plot(dend, ylim = c(min(yrows) - 0.6, 1.55), xlim = c(-1.2, n + 0.6),
       leaflab = "none", yaxt = "n", ylab = "")
  axis(2, at = c(0, 0.5, 1.0, 1.5), cex.axis = 0.8, las = 1)
  mtext("Distance (1 - proportion matching)", side = 2, line = 2.3, at = 0.75, cex = 0.85)
  # site labels under the leaves, coloured by group
  text(x = 1:n, y = -0.1, labels = sites_ord, srt = 90, adj = c(1, 0.5),
       cex = 0.8, font = 2, col = grp_col[as.character(grp[sites_ord])])
  # group separators across the matrix band
  segments(sep_x, min(yrows) - 0.45, sep_x, -0.75, col = "grey55", lwd = 1)
  # row labels + letters
  for (r in seq_len(nr)) {
    idx <- rows_disp[r]
    text(x = -1.0, y = yrows[r], labels = idx, adj = c(0, 0.2), font = 2, cex = 0.95)
    for (j in seq_len(n)) {
      lab <- typ[[idx]][match(sites_ord[j], typ$site)]
      col <- if (lab %in% red_levels) col_red else col_blue
      text(x = j, y = yrows[r], labels = letter_of(idx, lab),
           col = col, font = 2, cex = 1.0)
    }
    if (r < nr) abline(h = yrows[r] - gap/2, col = "grey88", lty = 3)  # row separators
  }
}

# ---- publication-grade export (174 mm) --------------------------------------
w_mm <- 174; h_mm <- 130
png(file.path(OUT_DIR, "Figure_7.png"),
    width = w_mm, height = h_mm*1.2, units = "mm", res = 600, bg = "white"); draw_fig7(); dev.off()


message("Figure 7 written. Groups (leaf order): ",
        paste(sprintf("%s:{%s}", names(tapply(sites_ord, grp[sites_ord], paste, collapse=",")),
                      tapply(sites_ord, grp[sites_ord], paste, collapse=",")), collapse = " | "))
