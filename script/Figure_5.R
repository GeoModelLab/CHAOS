# =============================================================================
# Figure 5 - Seasonal trajectories of the six ecoacoustic indices, by cluster
# CHAOS: Composite Harmonics from Organic Signals
#
# For each index, each site's 60-ring (one-second) seasonal trajectory is
# normalised to [0,1], ordinated by PCA and clustered (k-means, k = 2) on the
# first two components. The median trajectory (+/- interquartile band) of each
# cluster is then plotted, faceted by index and grouped by acoustic domain.
#
# Input : output/per_second_metrics.csv   (columns: site, second, doy_approx,
#                                           rms, aci, Ht, SFM, Hf, zcr)
# Output: output/figure5_trajectories.{pdf,png,tiff}
# Reproducible: set.seed(42). Cluster numbering is fixed by the seed; if a
# future run flips a cluster's number, swap its two labels in `manual_labels`.
# =============================================================================

rm(list = ls())
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(ggplot2)
  library(here)
  library(lemon)     # facet_rep_wrap(): repeats axis tick labels on every row
})
set.seed(42)

OUT_DIR <- here("output")

# ---- helpers ----------------------------------------------------------------
norm01 <- function(x) {
  r <- range(x, na.rm = TRUE)
  if (diff(r) < 1e-9) x * 0 else (x - r[1]) / diff(r)
}

# ---- index definitions & display maps ---------------------------------------
# METS is also the facet order (paper layout): Activity row = RMS, ACI, Ht;
# Spectral row = SFM, Hf, ZCR (ncol = 3).
METS       <- c("rms", "aci", "Ht", "SFM", "Hf", "zcr")
label_map  <- c(rms = "RMS", aci = "ACI", Ht = "Ht",
                SFM = "SFM", Hf = "Hf",  zcr = "ZCR")
domain_map <- c(rms = "Activity", aci = "Activity", Ht = "Activity",
                SFM = "Spectral", Hf = "Spectral",  zcr = "Spectral")
metric_lv  <- unname(label_map[METS])                 # display order of facets
k_by_index <- c(rms = 2, aci = 2, Ht = 2, SFM = 2, Hf = 2, zcr = 2)  # silhouette-validated (Methods)

pal_cluster <- c("1" = "slateblue4", "2" = "tomato3") # colour = cluster number
band_q      <- c(0.25, 0.75)                          # ribbon = interquartile range

# ---- data -------------------------------------------------------------------
pr <- read.csv(file.path(OUT_DIR, "per_second_metrics.csv"))
stopifnot(all(c("site", "second", "doy_approx", METS) %in% names(pr)))

# ---- 1. per-index clustering of the seasonal trajectories -------------------
cluster_of <- list()
for (m in METS) {
  W <- pr |>
    group_by(site) |> mutate(v = norm01(.data[[m]])) |> ungroup() |>
    select(site, second, v) |>
    pivot_wider(names_from = second, values_from = v) |>
    column_to_rownames("site") |> as.matrix()
  W[is.na(W)] <- 0
  sc <- prcomp(W, center = TRUE, scale. = FALSE)$x[, 1:2]
  cluster_of[[m]] <- setNames(kmeans(sc, centers = k_by_index[m], nstart = 25)$cluster,
                              rownames(W))
}

# ---- 2. aggregate trajectories per index x cluster --------------------------
traj_agg <- lapply(METS, function(m) {
  pr |>
    group_by(site) |> mutate(v = norm01(.data[[m]])) |> ungroup() |>
    mutate(metric = label_map[[m]], cluster = cluster_of[[m]][site])
}) |>
  bind_rows() |>
  group_by(metric, cluster, second) |>
  summarise(doy = median(doy_approx),
            mu  = median(v, na.rm = TRUE),
            lo  = quantile(v, band_q[1], na.rm = TRUE),
            hi  = quantile(v, band_q[2], na.rm = TRUE), .groups = "drop") |>
  mutate(metric  = factor(metric, levels = metric_lv),
         cluster = factor(cluster))

# ---- 3. cluster labels (manual; match set.seed(42) numbering) ---------------
manual_labels <- data.frame(
  metric  = rep(c("RMS", "ACI", "Ht", "SFM", "Hf", "ZCR"), each = 2),
  cluster = rep(c(1, 2), times = 6),
  label   = c("late risers",   "early risers",    # RMS
              "volatile",      "seasonal",         # ACI
              "volatile",      "seasonal",         # Ht
              "late risers",   "early risers",     # SFM
              "higher values", "lower values",     # Hf
              "low spring",    "high spring"),      # ZCR
  stringsAsFactors = FALSE
)

# ---- 4. in-plot legend (colour + definition, one pair per panel) ------------
# Labels sit just above the [0,1] data band; the two clusters are stacked.
inplot_legend <- manual_labels |>
  mutate(x       = 8,
         y       = ifelse(cluster == 1, 1.30, 1.13),
         cluster = factor(cluster),
         metric  = factor(metric, levels = metric_lv))

# ---- 5. figure --------------------------------------------------------------
strip_lab   <- setNames(paste0(unname(domain_map[METS]), ": ", metric_lv), metric_lv)
month_break <- c(1, 60, 121, 182, 244, 305)
month_lab   <- c("Jan", "Mar", "May", "Jul", "Sep", "Nov")

fig5 <- ggplot(traj_agg, aes(doy, mu, colour = cluster, fill = cluster)) +
  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.20, colour = NA) +
  geom_line(linewidth = 0.8) +
  geom_label(data = inplot_legend,
             aes(x = x, y = y, label = label, colour = cluster),
             inherit.aes = FALSE, fill = "white", label.size = 0.3,
             size = 3.6, hjust = 0, vjust = 1,
             label.padding = unit(0.15, "lines"), show.legend = FALSE) +
  scale_colour_manual(values = pal_cluster, guide = "none") +
  scale_fill_manual(values = pal_cluster, guide = "none") +
  scale_x_continuous(breaks = month_break, labels = month_lab) +
  scale_y_continuous(breaks = seq(0, 1, 0.25)) +
  lemon::facet_rep_wrap(~metric, ncol = 3, scales = "fixed",
                        labeller = as_labeller(strip_lab),
                        repeat.tick.labels = TRUE) +
  labs(x = NULL, y = "Normalised index value") +
  theme_classic(base_size = 11) +
  theme(panel.grid.minor = element_blank(),
        strip.background  = element_rect(fill = "white", colour = NA),
        strip.text        = element_text(size = 11, face = "bold"),
        axis.title        = element_text(size = 11),
        axis.text         = element_text(size = 9.5),
        plot.margin       = margin(4, 6, 4, 4))

# ---- 6. publication-grade export (174 mm, Cell Press double column) ---------
ggsave(file.path(OUT_DIR, "Figure_5.png"),  fig5,
       width = 174, height = 110, units = "mm", dpi = 600, bg = "white")

message("Figure 5 written to ", OUT_DIR,
        " (.png). Cluster sizes per index:")
invisible(lapply(METS, function(m)
  message("  ", label_map[[m]], ": ",
          paste(sprintf("k%d=%d", as.integer(names(table(cluster_of[[m]]))),
                        table(cluster_of[[m]])), collapse = ", "))))
