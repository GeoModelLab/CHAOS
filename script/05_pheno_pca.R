# ══════════════════════════════════════════════════════════════════════════════
# CHAOS PIPELINE — Script 05: Phenological Space Analysis
#
# Input (output/ from Script 04):
#   phenology_comparison.csv   — 16 sites × DOY columns (L1 / L2 / L3)
#
# Analyses:
#   A. Long-format PCA  — 48 obs (16 sites × 3 levels) × 4 DOY metrics
#      Level (L1/L2/L3) treated as supplementary grouping variable
#      (centroids, ellipses); site labels shown on L1 points only.
#   B. PERMANOVA (vegan::adonis2) — variance partitioning: Level vs. Site
#   C. RV coefficient (Robert & Escoufier 1976) — multivariate correlation
#      between the three phenological tables; permutation significance.
#
# Outputs:
#   pheno_pca_scores.csv        — 48 rows (site × level) × PC columns
#   pheno_permanova.csv         — PERMANOVA table
#   pheno_rv.csv                — RV coefficients + p-values
#   pheno_pca_biplot.png
#   pheno_doy_boxplot.png
#   pheno_rv.png
# ══════════════════════════════════════════════════════════════════════════════

library(dplyr)
library(tidyr)
library(ggplot2)
library(ggrepel)
library(patchwork)
library(vegan)
library(here)

OUT_DIR <- here("output")

# Palette consistent with Scripts 01-04
LEV_COL <- c(L1 = "#2a9d8f", L2 = "#e76f51", L3 = "#7B4F9E")
LEV_LAB <- c(L1 = "L1 (MODIS EVI)", L2 = "L2 (WAV RMS power)", L3 = "L3 (GPR ring ratio)")
PHENO_POINTS <- c("Greenup", "Maturity", "Senescence", "Dormancy")

# ══════════════════════════════════════════════════════════════════════════════
# 1. LOAD & RESHAPE TO LONG FORMAT
# ══════════════════════════════════════════════════════════════════════════════
cat("══ LOADING DATA ══\n")

pheno_wide <- read.csv(file.path(OUT_DIR, "phenology_comparison.csv"),
                       stringsAsFactors = FALSE)
cat(sprintf("  %d sites × %d columns\n\n", nrow(pheno_wide), ncol(pheno_wide)))

df_long <- bind_rows(
  pheno_wide %>%
    select(site,
           Greenup    = Greenup_L1,
           Maturity   = Maturity_L1,
           Senescence = Senescence_L1,
           Dormancy   = Dormancy_L1) %>%
    mutate(level = "L1"),
  pheno_wide %>%
    select(site,
           Greenup    = Greenup_L2,
           Maturity   = Maturity_L2,
           Senescence = Senescence_L2,
           Dormancy   = Dormancy_L2) %>%
    mutate(level = "L2"),
  pheno_wide %>%
    select(site,
           Greenup    = Greenup_L3,
           Maturity   = Maturity_L3,
           Senescence = Senescence_L3,
           Dormancy   = Dormancy_L3) %>%
    mutate(level = "L3")
) %>%
  mutate(level = factor(level, levels = c("L1","L2","L3")))

n_total    <- nrow(df_long)
n_complete <- sum(complete.cases(df_long[, PHENO_POINTS]))
na_rows    <- df_long[!complete.cases(df_long[, PHENO_POINTS]), c("site","level")]

cat(sprintf("Long format: %d obs total  |  %d complete  |  %d with NA\n\n",
            n_total, n_complete, nrow(na_rows)))
if (nrow(na_rows) > 0) {
  cat("Incomplete observations (NA in ≥1 DOY metric):\n")
  print(na_rows, row.names = FALSE)
  cat("  → projected as supplementary individuals in PCA\n\n")
}

# ══════════════════════════════════════════════════════════════════════════════
# 2. PCA
# ══════════════════════════════════════════════════════════════════════════════
cat("══ PCA (long format) ══\n")

df_active  <- df_long[complete.cases(df_long[, PHENO_POINTS]), ]
df_sup_ind <- df_long[!complete.cases(df_long[, PHENO_POINTS]), ]

mat_active <- as.matrix(df_active[, PHENO_POINTS])

pca_res <- prcomp(mat_active, scale. = TRUE, center = TRUE)
var_e   <- summary(pca_res)$importance[2, ] * 100

for (k in seq_len(min(4L, length(var_e))))
  cat(sprintf("  PC%d: %5.1f%%  cum: %5.1f%%\n", k, var_e[k], cumsum(var_e)[k]))

scores_active <- as.data.frame(pca_res$x)
scores_active$site         <- df_active$site
scores_active$level        <- df_active$level
scores_active$supplementary <- FALSE

# ── Project supplementary individuals (impute NA with column mean) ──────────
if (nrow(df_sup_ind) > 0) {
  mat_sup <- matrix(NA_real_, nrow = nrow(df_sup_ind), ncol = length(PHENO_POINTS),
                    dimnames = list(NULL, PHENO_POINTS))
  for (p in PHENO_POINTS) {
    v <- df_sup_ind[[p]]
    v[is.na(v)] <- pca_res$center[p]          # impute NA with training mean
    mat_sup[, p] <- (v - pca_res$center[p]) / pca_res$scale[p]
  }
  scores_sup <- as.data.frame(mat_sup %*% pca_res$rotation)
  scores_sup$site          <- df_sup_ind$site
  scores_sup$level         <- df_sup_ind$level
  scores_sup$supplementary <- TRUE
  scores <- bind_rows(scores_active, scores_sup)
} else {
  scores <- scores_active
}

# ── Level centroids ──────────────────────────────────────────────────────────
centroids <- scores %>%
  filter(!supplementary) %>%
  group_by(level) %>%
  summarise(PC1 = mean(PC1), PC2 = mean(PC2), .groups = "drop")

cat("\n── Level centroids (PC1, PC2) ──\n")
print(centroids, digits = 3)

# ── Centroid distances ───────────────────────────────────────────────────────
cat("\n── Centroid distances in PC1-PC2 space ──\n")
pairs <- list(c("L1","L2"), c("L1","L3"), c("L2","L3"))
cent_dist <- do.call(rbind, lapply(pairs, function(p) {
  c1 <- centroids[centroids$level == p[1], c("PC1","PC2")]
  c2 <- centroids[centroids$level == p[2], c("PC1","PC2")]
  d  <- sqrt((c1$PC1 - c2$PC1)^2 + (c1$PC2 - c2$PC2)^2)
  cat(sprintf("  %s ↔ %s : %.3f\n", p[1], p[2], d))
  data.frame(comparison = paste(p, collapse=" vs "), centroid_dist = round(d, 4))
}))

# ── Loadings ─────────────────────────────────────────────────────────────────
rot <- as.data.frame(pca_res$rotation[, 1:2])
rot$variable  <- rownames(rot)
rot$magnitude <- sqrt(rot$PC1^2 + rot$PC2^2)

sc_rng <- max(abs(scores[, c("PC1","PC2")]), na.rm = TRUE)
ld_rng <- max(rot$magnitude)
sf     <- sc_rng / ld_rng * 0.62
rot$PC1s <- rot$PC1 * sf
rot$PC2s <- rot$PC2 * sf

# ══════════════════════════════════════════════════════════════════════════════
# 3. PERMANOVA — variance partitioning: Level vs. Site
# ══════════════════════════════════════════════════════════════════════════════
cat("\n══ PERMANOVA (Level + Site) ══\n")

df_perm  <- df_long[complete.cases(df_long[, PHENO_POINTS]), ]
mat_perm <- as.matrix(df_perm[, PHENO_POINTS])

perm_res <- adonis2(mat_perm ~ level + site,
                    data         = df_perm,
                    method       = "euclidean",
                    permutations = 999,
                    by           = "margin")
print(perm_res)

perm_df        <- as.data.frame(perm_res)
perm_df$term   <- rownames(perm_df)

# ══════════════════════════════════════════════════════════════════════════════
# 4. RV COEFFICIENT (Robert & Escoufier 1976)
#
# RV(X,Y) = tr(X X' Y Y') / sqrt(tr((X X')^2) × tr((Y Y')^2))
# where X, Y are column-centred.
# Null distribution via row-permutation of Y (999 permutations).
# ══════════════════════════════════════════════════════════════════════════════
cat("\n══ RV COEFFICIENTS ══\n")

rv_coeff <- function(X, Y) {
  X  <- scale(X, center = TRUE, scale = FALSE)
  Y  <- scale(Y, center = TRUE, scale = FALSE)
  Sx <- X %*% t(X)
  Sy <- Y %*% t(Y)
  sum(Sx * Sy) / sqrt(sum(Sx * Sx) * sum(Sy * Sy))
}

rv_ptest <- function(X, Y, nrepet = 999) {
  obs  <- rv_coeff(X, Y)
  null <- replicate(nrepet, rv_coeff(X, Y[sample(nrow(Y)), , drop = FALSE]))
  p    <- mean(c(null, obs) >= obs)
  list(rv = obs, pvalue = p)
}

# Same sites across all three levels (exclude JP-Yms L3 partial)
common_sites_rv <- Reduce(intersect, lapply(c("L1","L2","L3"), function(lv) {
  d <- df_long[df_long$level == lv, ]
  d$site[complete.cases(d[, PHENO_POINTS])]
}))
cat(sprintf("Sites for RV: %d\n", length(common_sites_rv)))

make_lv_mat <- function(lv) {
  d <- df_long[df_long$level == lv & df_long$site %in% common_sites_rv, ]
  d <- d[match(common_sites_rv, d$site), ]
  as.matrix(d[, PHENO_POINTS])
}

set.seed(42)
rv12 <- rv_ptest(make_lv_mat("L1"), make_lv_mat("L2"))
rv13 <- rv_ptest(make_lv_mat("L1"), make_lv_mat("L3"))
rv23 <- rv_ptest(make_lv_mat("L2"), make_lv_mat("L3"))

rv_df <- data.frame(
  comparison = c("L1 vs L2","L1 vs L3","L2 vs L3"),
  RV         = round(c(rv12$rv, rv13$rv, rv23$rv), 4),
  p_value    = round(c(rv12$pvalue, rv13$pvalue, rv23$pvalue), 4),
  signif     = sapply(c(rv12$pvalue, rv13$pvalue, rv23$pvalue),
                      function(p) ifelse(p<0.001,"***",
                                  ifelse(p<0.01,"**",
                                  ifelse(p<0.05,"*",
                                  ifelse(p<0.10,".","ns")))))
)

cat("\n── RV coefficients ──\n")
print(rv_df, row.names = FALSE)

# ══════════════════════════════════════════════════════════════════════════════
# 5. FIGURES
# ══════════════════════════════════════════════════════════════════════════════
cat("\n══ FIGURES ══\n")

# ── Fig A: PCA biplot ─────────────────────────────────────────────────────────
p_biplot <- ggplot() +
  # 68% confidence ellipses (≈ 1 SD) per level — active individuals only
  stat_ellipse(data     = scores %>% filter(!supplementary),
               aes(x = PC1, y = PC2, colour = level, fill = level),
               geom     = "polygon", alpha = 0.07, level = 0.68,
               linetype = "dashed", linewidth = 0.35, show.legend = FALSE) +
  # variable arrows
  geom_segment(data = rot,
               aes(x = 0, y = 0, xend = PC1s, yend = PC2s),
               arrow   = arrow(length = unit(0.20, "cm"), type = "closed"),
               colour  = "grey25", linewidth = 0.65, alpha = 0.9) +
  geom_text_repel(data = rot,
                  aes(x = PC1s, y = PC2s, label = variable),
                  colour = "grey20", size = 3.2, fontface = "italic",
                  box.padding = 0.45, max.overlaps = 20) +
  # active individuals
  geom_point(data = scores %>% filter(!supplementary),
             aes(x = PC1, y = PC2, colour = level),
             size = 2.5, alpha = 0.70) +
  # supplementary individuals (open circles)
  geom_point(data = scores %>% filter(supplementary),
             aes(x = PC1, y = PC2, colour = level),
             size = 2.8, alpha = 0.55, shape = 1, stroke = 1.1) +
  # level centroids (diamonds)
  geom_point(data = centroids,
             aes(x = PC1, y = PC2, colour = level),
             size = 8, shape = 18) +
  geom_text_repel(data = centroids,
                  aes(x = PC1, y = PC2, label = level, colour = level),
                  size = 4.8, fontface = "bold",
                  box.padding = 0.7, max.overlaps = 10) +
  # site labels on L1 only
  geom_text_repel(data   = scores %>% filter(level == "L1", !supplementary),
                  aes(x = PC1, y = PC2, label = site),
                  colour = "grey50", size = 2.2,
                  box.padding = 0.30, max.overlaps = 20) +
  scale_colour_manual(values = LEV_COL, labels = LEV_LAB, name = NULL) +
  scale_fill_manual(  values = LEV_COL, guide  = "none") +
  labs(title    = "Phenological space PCA — L1 / L2 / L3",
       subtitle = sprintf(
         "%d observations (16 sites × 3 levels)  |  PC1=%.1f%%  PC2=%.1f%%\n◆ centroid per level  ○ supplementary (incomplete DOY record)",
         n_complete, var_e[1], var_e[2]),
       x = sprintf("PC1 (%.1f%%)", var_e[1]),
       y = sprintf("PC2 (%.1f%%)", var_e[2])) +
  theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank(),
        legend.position  = "bottom")

print(p_biplot)
ggsave(file.path(OUT_DIR, "pheno_pca_biplot.png"), p_biplot,
       width = 10, height = 8, dpi = 250, bg = "white")

# ── Fig B: DOY distribution per metric × level (boxplot + jitter) ────────────
df_box <- df_long %>%
  pivot_longer(all_of(PHENO_POINTS), names_to = "metric", values_to = "doy") %>%
  filter(!is.na(doy)) %>%
  mutate(metric = factor(metric, levels = PHENO_POINTS))

p_box <- ggplot(df_box, aes(x = level, y = doy, fill = level)) +
  geom_boxplot(alpha = 0.65, outlier.shape = NA, width = 0.50, linewidth = 0.4) +
  geom_jitter(aes(colour = level), width = 0.13, size = 1.4, alpha = 0.65) +
  facet_wrap(~metric, scales = "fixed", nrow = 1) +
  scale_fill_manual(  values = LEV_COL, guide = "none") +
  scale_colour_manual(values = LEV_COL, guide = "none") +
  labs(title    = "Phenological DOY distribution by level",
       subtitle = "Boxes = IQR  |  dots = individual sites  |  Maturity shows systematic +13–22 day lag in L2/L3",
       x = NULL, y = "Day of Year") +
  theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank(),
        strip.text = element_text(face = "bold", size = 11))

print(p_box)
ggsave(file.path(OUT_DIR, "pheno_doy_boxplot.png"), p_box,
       width = 13, height = 5, dpi = 250, bg = "white")

# ── Fig C: RV coefficients bar chart ─────────────────────────────────────────
p_rv <- ggplot(rv_df, aes(x = comparison, y = RV, fill = comparison)) +
  geom_col(width = 0.52, alpha = 0.85) +
  geom_text(aes(label = sprintf("RV=%.3f\n%s (p=%.3f)", RV, signif, p_value)),
            vjust = -0.25, size = 3.1) +
  scale_fill_manual(values = c("#2a9d8f","#e9c46a","#e76f51"), guide = "none") +
  scale_y_continuous(limits = c(0, 1.15), breaks = seq(0, 1, 0.2)) +
  labs(title    = "RV coefficient — phenological table correlation",
       subtitle = "RV ∈ [0,1]: multivariate correlation between site DOY rankings across levels",
       x = NULL, y = "RV coefficient") +
  theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank(),
        axis.text.x = element_text(size = 10))

print(p_rv)
ggsave(file.path(OUT_DIR, "pheno_rv.png"), p_rv,
       width = 6, height = 5, dpi = 250, bg = "white")

# ── Fig D: Centroid displacement arrows ──────────────────────────────────────
# Shows the systematic shift from L1 to L2/L3 in PCA space
cent_arrows <- data.frame(
  x0    = rep(centroids$PC1[centroids$level == "L1"], 2),
  y0    = rep(centroids$PC2[centroids$level == "L1"], 2),
  x1    = centroids$PC1[centroids$level %in% c("L2","L3")],
  y1    = centroids$PC2[centroids$level %in% c("L2","L3")],
  label = paste("L1 →", c("L2","L3")),
  col   = c(LEV_COL["L2"], LEV_COL["L3"])
)

p_cent <- ggplot(scores %>% filter(!supplementary),
                 aes(x = PC1, y = PC2)) +
  geom_point(aes(colour = level), size = 2.2, alpha = 0.5) +
  geom_point(data = centroids, aes(x = PC1, y = PC2, colour = level),
             size = 7, shape = 18) +
  geom_segment(data = cent_arrows,
               aes(x = x0, y = y0, xend = x1, yend = y1),
               arrow     = arrow(length = unit(0.25,"cm"), type = "closed"),
               linewidth = 1.1, colour = "grey30") +
  geom_label(data = cent_arrows,
             aes(x = (x0 + x1)/2, y = (y0 + y1)/2, label = label),
             size = 3.2, colour = "grey20", fill = "white", label.size = 0.2) +
  geom_text_repel(data = centroids,
                  aes(x = PC1, y = PC2, label = level, colour = level),
                  size = 4.2, fontface = "bold", box.padding = 0.6) +
  scale_colour_manual(values = LEV_COL, labels = LEV_LAB, name = NULL) +
  labs(title    = "Centroid displacement in phenological PCA space",
       subtitle = "Arrows show systematic shift of L2/L3 centroids from L1 (acoustic metabolic lag)",
       x = sprintf("PC1 (%.1f%%)", var_e[1]),
       y = sprintf("PC2 (%.1f%%)", var_e[2])) +
  theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank(),
        legend.position  = "bottom")

print(p_cent)
ggsave(file.path(OUT_DIR, "pheno_centroid_shift.png"), p_cent,
       width = 8, height = 7, dpi = 250, bg = "white")

# ══════════════════════════════════════════════════════════════════════════════
# 6. SAVE OUTPUTS
# ══════════════════════════════════════════════════════════════════════════════
cat("\n══ SAVING OUTPUTS ══\n")

write.csv(scores,    file.path(OUT_DIR, "pheno_pca_scores.csv"),  row.names = FALSE)
write.csv(perm_df,   file.path(OUT_DIR, "pheno_permanova.csv"),   row.names = FALSE)
write.csv(rv_df,     file.path(OUT_DIR, "pheno_rv.csv"),          row.names = FALSE)
write.csv(cent_dist, file.path(OUT_DIR, "pheno_centroid_dist.csv"), row.names = FALSE)

cat(sprintf("pheno_pca_scores.csv     — %d rows\n",  nrow(scores)))
cat(sprintf("pheno_permanova.csv      — %d terms\n", nrow(perm_df)))
cat(sprintf("pheno_rv.csv             — 3 comparisons\n"))
cat("\n══ SCRIPT 05 COMPLETE ══\n")
