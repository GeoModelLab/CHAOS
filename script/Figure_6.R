# =============================================================================
# Figure 6 - Multiple Correspondence Analysis (MCA) of the categorical
#            acoustic typology
# CHAOS: Composite Harmonics from Organic Signals
#
# Each site is described by the cluster label it carries on each of the six
# per-index trajectory clusterings (the "acoustic typology"). These six
# categorical variables are ordinated by MCA; sites are coloured by the four
# groups obtained from hierarchical clustering on the typology distance
# (Figure 7), and category points are coloured by cluster (tomato/slateblue).
#
# Input : output/per_second_metrics.csv
# Output: output/figure6_mca_biplot.{pdf,png,tiff}
# Reproducible: set.seed(42).
# =============================================================================

rm(list = ls())
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(tibble)
  library(ggplot2); library(ggrepel)
  library(FactoMineR)
  library(here)
})
set.seed(42)
OUT_DIR <- here("output")

norm01 <- function(x) { r <- range(x, na.rm = TRUE); if (diff(r) < 1e-9) x*0 else (x-r[1])/diff(r) }

# ---- index maps (columns in paper order) ------------------------------------
METS       <- c("rms", "aci", "Ht", "SFM", "Hf", "zcr")
label_map  <- c(rms="RMS", aci="ACI", Ht="Ht", SFM="SFM", Hf="Hf", zcr="ZCR")
domain_map <- c(RMS="Activity", ACI="Activity", Ht="Activity",
                SFM="Spectral", Hf="Spectral", ZCR="Spectral")
metric_lv  <- unname(label_map[METS])
pal_group  <- c("#5E4FA2", "#66A61E", "#E6AB02", "#E7298A")   # 4 site groups
red_levels <- c("early risers", "seasonal", "lower values", "high spring")  # tomato; else slateblue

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

# ---- cluster labels (manual; match set.seed(42) numbering) ------------------
manual_labels <- data.frame(
  metric  = rep(metric_lv, each = 2),
  cluster = rep(c(1, 2), times = 6),
  label   = c("late risers","early risers",   # RMS
              "volatile","seasonal",           # ACI
              "volatile","seasonal",           # Ht
              "late risers","early risers",    # SFM
              "higher values","lower values",  # Hf
              "low spring","high spring"),      # ZCR
  stringsAsFactors = FALSE)

# ---- site x index categorical typology --------------------------------------
typ <- bind_rows(lapply(METS, function(m)
  data.frame(site = names(cluster_of[[m]]),
             metric = label_map[[m]],
             cluster = as.integer(cluster_of[[m]])))) |>
  left_join(manual_labels, by = c("metric","cluster")) |>
  select(site, metric, label) |>
  pivot_wider(names_from = metric, values_from = label) |>
  select(site, all_of(metric_lv)) |> arrange(site)

typ_df <- typ |> select(all_of(metric_lv)) |> mutate(across(everything(), as.factor)) |> as.data.frame()
rownames(typ_df) <- typ$site

# ---- MCA + site groups (hierarchical clustering on typology distance) -------
res_mca <- MCA(typ_df, graph = FALSE)
eig <- get_eigenvalue(res_mca)

labmat <- as.matrix(typ[, metric_lv]); rownames(labmat) <- typ$site
n <- nrow(labmat)
sim <- matrix(0, n, n, dimnames = list(rownames(labmat), rownames(labmat)))
for (i in 1:n) for (j in 1:n) sim[i, j] <- mean(labmat[i, ] == labmat[j, ])
hc  <- hclust(as.dist(1 - sim), method = "ward.D2")
grp <- cutree(hc, k = 4)
grp_by_leaf <- unique(grp[hc$order])                       # colour by order of appearance
grp_col <- setNames(pal_group[seq_along(grp_by_leaf)], as.character(grp_by_leaf))

# ---- biplot data ------------------------------------------------------------
ind_mca <- as.data.frame(res_mca$ind$coord[, 1:2]); colnames(ind_mca) <- c("Dim1","Dim2")
ind_mca$site  <- rownames(ind_mca)
ind_mca$group <- factor(grp[ind_mca$site])

var_mca <- as.data.frame(res_mca$var$coord[, 1:2]); colnames(var_mca) <- c("Dim1","Dim2")
var_mca$index  <- rep(metric_lv, times = sapply(typ_df, nlevels))
var_mca$level  <- unlist(lapply(typ_df, levels), use.names = FALSE)
var_mca$domain <- domain_map[var_mca$index]
var_mca$lab    <- paste0(var_mca$index, ": ", var_mca$level)
var_mca$clus   <- ifelse(var_mca$level %in% red_levels, "tomato", "slateblue")

glv <- levels(ind_mca$group)

# ---- figure -----------------------------------------------------------------
fig6 <- ggplot() +
  geom_hline(yintercept = 0, colour = "grey85") +
  geom_vline(xintercept = 0, colour = "grey85") +
  #geom_point(data = var_mca, aes(Dim1, Dim2, shape = domain), size = 2.6) +
  geom_text_repel(data = var_mca, aes(Dim1, Dim2, label = lab, colour = clus),
                  fontface = "italic", size = 3.2, seed = 7, max.overlaps = Inf,
                  box.padding = 0, min.segment.length = 0, show.legend = FALSE) +
   geom_point(data = ind_mca, aes(Dim1, Dim2, fill = group), shape = 21,
              size = 4, colour = "black", stroke = 0.4) +
  geom_text_repel(data = ind_mca, aes(Dim1, Dim2, label = site),
                  fontface = "bold", size = 3.2, seed = 1, max.overlaps = Inf,
                  box.padding = 0.4) +
  scale_colour_identity() +
  scale_shape_manual(values = c(Activity = 2, Spectral = 3), name = "Index domain") +
  scale_fill_manual(values = setNames(unname(grp_col[glv]), glv), name = "Site group (k = 4)") +
  labs(x = sprintf("Dimension 1 (%.1f%%)", eig[1, 2]),
       y = sprintf("Dimension 2 (%.1f%%)", eig[2, 2])) +
  theme_classic(base_size = 11) +
  theme(legend.position = "top", panel.grid.minor = element_blank(),
        axis.title = element_text(size = 11), axis.text = element_text(size = 9.5))

# ---- publication-grade export (174 mm) --------------------------------------
ggsave(file.path(OUT_DIR, "Figure_6.png"),  fig6,
       width = 174, height = 150, units = "mm", dpi = 600, bg = "white")


message(sprintf("Figure 6 written. MCA Dim1 = %.1f%%, Dim2 = %.1f%%. Groups: %s",
                eig[1,2], eig[2,2],
                paste(sprintf("g%s(n=%d)", names(table(grp)), table(grp)), collapse = ", ")))
