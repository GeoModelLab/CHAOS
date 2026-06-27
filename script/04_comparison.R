# ══════════════════════════════════════════════════════════════════════════════
# CHAOS PIPELINE — Script 04: Comparison — what does each layer add?
#
# Narrative arc:
#   L1 (Script 01): EVI phenology ↔ NEE phenology  [the carbon-vegetation gap]
#   L2 (Script 02): sonification  → acoustic space  [does sound reveal new structure?]
#   L3 (Script 03): dendrochronification → ring space [does wood reveal new structure?]
#   L4 (this script): what sites MOVE between layers? what pairs CHANGE proximity?
#
# Four analyses:
#   1. Procrustes — are the three spaces congruent?
#   2. Site trajectories — which sites move across L1→L2→L3?
#   3. Proximity changes — which PAIRS get closer/farther in L2/L3?
#   4. Seasonal PCA — how does the ecosystem traverse metabolic space over the year?
#
# Inputs: output/ from Scripts 01–03
#   pca_classiche_scores.csv   (L1)
#   pca_acustiche_scores.csv   (L2)
#   pca_dendro_scores.csv      (L3)
#   per_ring_metrics.csv       (L2 per-ring, for seasonal PCA)
#   dati_giornalieri.csv       (L1 daily flux, for seasonal PCA)
# ══════════════════════════════════════════════════════════════════════════════

library(vegan)
library(dplyr)
library(tidyr)
library(ggplot2)
library(ggrepel)
library(patchwork)
library(here)

OUT_DIR <- here("output")
N_PERM  <- 999L

# ══════════════════════════════════════════════════════════════════════════════
# 1. LOAD PCA SCORES
# ══════════════════════════════════════════════════════════════════════════════
cat("══ LOADING PCA SCORES ══\n")

load_pca <- function(f) {
  path <- file.path(OUT_DIR, f)
  if (!file.exists(path)) { cat(sprintf("  [WARN] %s not found\n", f)); return(NULL) }
  d <- read.csv(path, stringsAsFactors = FALSE)
  cat(sprintf("  %-36s %d sites × %d cols\n", f, nrow(d), ncol(d)))
  d
}

pc1 <- load_pca("pca_classiche_scores.csv")   # L1: flux + EVI phenofit
pc2 <- load_pca("pca_acustiche_scores.csv")   # L2: sonification bioacoustics
pc3 <- load_pca("pca_dendro_scores.csv")      # L3: ring-width network

# Common sites across available layers
avail        <- Filter(Negate(is.null), list(pc1, pc2, pc3))
common_sites <- Reduce(intersect, lapply(avail, `[[`, "site"))
cat(sprintf("\nCommon sites: %d — %s\n\n",
            length(common_sites), paste(common_sites, collapse = ", ")))

align_scores <- function(df) {
  if (is.null(df)) return(NULL)
  df[match(common_sites, df$site), ]
}
pc1 <- align_scores(pc1)
pc2 <- align_scores(pc2)
pc3 <- align_scores(pc3)

# Extract PC matrix (up to 3 PCs, rule: floor(n/4) capped at 3)
N_PC <- min(max(floor(length(common_sites) / 4L), 2L), 3L)
cat(sprintf("PCs per layer: %d  (n_sites=%d)\n\n", N_PC, length(common_sites)))

get_mat <- function(df, label) {
  if (is.null(df)) return(NULL)
  cols <- grep("^PC[0-9]+$", names(df), value = TRUE)
  cols <- cols[order(as.integer(sub("PC", "", cols)))]
  cols <- cols[seq_len(min(N_PC, length(cols)))]
  m    <- as.matrix(df[, cols, drop = FALSE])
  rownames(m) <- common_sites
  cat(sprintf("  %-4s  PCs: %s\n", label, paste(cols, collapse = "+")))
  m
}

mat1 <- get_mat(pc1, "L1")
mat2 <- get_mat(pc2, "L2")
mat3 <- get_mat(pc3, "L3")
cat("\n")

# ══════════════════════════════════════════════════════════════════════════════
# 2. PROCRUSTES — significance + per-site residuals
# ══════════════════════════════════════════════════════════════════════════════
cat("══ PROCRUSTES ══\n")

run_proc <- function(X, Y, lx, ly) {
  if (is.null(X) || is.null(Y)) return(NULL)
  proc <- procrustes(X, Y, symmetric = TRUE)
  prot <- protest(X, Y, permutations = N_PERM, symmetric = TRUE)
  sig  <- ifelse(prot$signif < 0.001, "***",
          ifelse(prot$signif < 0.01,  "**",
          ifelse(prot$signif < 0.05,  "*", "ns")))
  cat(sprintf("  %-6s vs %-4s  m²=%.3f  residual=%.3f  t=%.3f  p=%.3f %s\n",
              lx, ly, proc$ss, 1 - proc$ss, prot$t0, prot$signif, sig))
  list(proc = proc, m2 = proc$ss, t = prot$t0, p = prot$signif,
       lx = lx, ly = ly, sig = sig)
}

res      <- list()
res$L1L2 <- run_proc(mat1, mat2, "L1", "L2")
res$L1L3 <- run_proc(mat1, mat3, "L1", "L3")
res$L2L3 <- run_proc(mat2, mat3, "L2", "L3")
res      <- Filter(Negate(is.null), res)

proc_summary <- bind_rows(lapply(res, function(r)
  data.frame(comparison = paste(r$lx, "vs", r$ly),
             m2         = round(r$m2, 3),
             residual   = round(1 - r$m2, 3),
             t          = round(r$t, 3),
             p          = round(r$p, 4),
             signif     = r$sig)))

# Per-site residuals for all comparisons
proc_resid <- bind_rows(lapply(res, function(r)
  data.frame(comparison = paste(r$lx, "vs", r$ly),
             site       = common_sites,
             residual   = residuals(r$proc))))

cat("\n")
print(proc_summary, row.names = FALSE)

# ══════════════════════════════════════════════════════════════════════════════
# 3. SITE TRAJECTORIES — where does each site move across L1 → L2 → L3?
#
# Strategy: Procrustes-rotate L2 and L3 onto L1 (common reference frame),
# then plot each site as three connected points (L1 → L2 → L3).
# Sites that travel far have the most "new information" in L2/L3.
# ══════════════════════════════════════════════════════════════════════════════
cat("\n══ SITE TRAJECTORIES ══\n")

# Rotate L2 and L3 onto L1 reference frame
rot_to_L1 <- function(mat, ref) {
  if (is.null(mat) || is.null(ref)) return(NULL)
  pr <- procrustes(ref, mat, symmetric = FALSE)   # rotate mat → ref
  as.data.frame(pr$Yrot)[, 1:2] |>
    setNames(c("x", "y")) |>
    mutate(site = common_sites)
}

traj_L1 <- as.data.frame(mat1[, 1:2]) |>
  setNames(c("x", "y")) |> mutate(site = common_sites, layer = "L1")
traj_L2 <- rot_to_L1(mat2, mat1) |> mutate(layer = "L2")
traj_L3 <- rot_to_L1(mat3, mat1) |> mutate(layer = "L3")

traj_all <- bind_rows(
  traj_L1, traj_L2, traj_L3
) |> mutate(layer = factor(layer, levels = c("L1", "L2", "L3")))

# Total displacement per site (L1 → L2 + L2 → L3 path length)
displ <- traj_all |>
  arrange(site, layer) |>
  group_by(site) |>
  summarise(
    d_L1_L2 = sqrt((x[2]-x[1])^2 + (y[2]-y[1])^2),
    d_L2_L3 = sqrt((x[3]-x[2])^2 + (y[3]-y[2])^2),
    d_total  = d_L1_L2 + d_L2_L3,
    .groups  = "drop"
  ) |>
  arrange(desc(d_total))

cat("Site displacement (L1→L2→L3 path length, descending):\n")
print(displ, digits = 3)

# ══════════════════════════════════════════════════════════════════════════════
# 4. PROXIMITY CHANGES — which PAIRS get closer or farther in L2 / L3?
#
# For each pair (i,j): compute distance in L1, L2, L3.
# Delta = dist_L2 − dist_L1  and  dist_L3 − dist_L1.
# Large negative delta: pair was far in flux-space but converges in L2/L3
#   → sonification/dendro reveals hidden similarity.
# Large positive delta: pair was close in flux-space but diverges
#   → new layer reveals hidden difference.
# ══════════════════════════════════════════════════════════════════════════════
cat("\n══ PROXIMITY CHANGES (site pairs) ══\n")

pairwise_dist <- function(mat) {
  n    <- nrow(mat)
  sites <- rownames(mat)
  pairs <- expand.grid(i = seq_len(n), j = seq_len(n)) |>
    filter(i < j) |>
    mutate(
      s1   = sites[i],
      s2   = sites[j],
      dist = sqrt(rowSums((mat[i, , drop=FALSE] - mat[j, , drop=FALSE])^2))
    ) |>
    select(s1, s2, dist)
  pairs
}

d1 <- pairwise_dist(mat1) |> rename(d_L1 = dist)
d2 <- if (!is.null(mat2)) pairwise_dist(mat2) |> rename(d_L2 = dist) else NULL
d3 <- if (!is.null(mat3)) pairwise_dist(mat3) |> rename(d_L3 = dist) else NULL

prox <- d1
if (!is.null(d2)) prox <- left_join(prox, d2, by = c("s1","s2"))
if (!is.null(d3)) prox <- left_join(prox, d3, by = c("s1","s2"))

if (!is.null(d2)) prox <- prox |> mutate(delta_L2 = d_L2 - d_L1)
if (!is.null(d3)) prox <- prox |> mutate(delta_L3 = d_L3 - d_L1)

# Top converging and diverging pairs in L2
if ("delta_L2" %in% names(prox)) {
  cat("\nTop 5 pairs CONVERGING in L2 (far in flux, close in sonification):\n")
  print(head(arrange(prox, delta_L2),  5) |>
          select(s1, s2, d_L1, d_L2, delta_L2), digits = 3, row.names = FALSE)
  cat("\nTop 5 pairs DIVERGING in L2 (close in flux, far in sonification):\n")
  print(head(arrange(prox, desc(delta_L2)), 5) |>
          select(s1, s2, d_L1, d_L2, delta_L2), digits = 3, row.names = FALSE)
}
if ("delta_L3" %in% names(prox)) {
  cat("\nTop 5 pairs CONVERGING in L3 (far in flux, close in dendro):\n")
  print(head(arrange(prox, delta_L3),  5) |>
          select(s1, s2, d_L1, d_L3, delta_L3), digits = 3, row.names = FALSE)
  cat("\nTop 5 pairs DIVERGING in L3 (close in flux, far in dendro):\n")
  print(head(arrange(prox, desc(delta_L3)), 5) |>
          select(s1, s2, d_L1, d_L3, delta_L3), digits = 3, row.names = FALSE)
}

# ══════════════════════════════════════════════════════════════════════════════
# 5. FIGURES
# ══════════════════════════════════════════════════════════════════════════════
cat("\n══ FIGURES ══\n")

COL <- c(L1 = "#2a9d8f", L2 = "#e76f51", L3 = "#7B4F9E")

# ── Fig A: Site trajectory map ───────────────────────────────────────────────
# Each site: three connected points (L1→L2→L3) in the Procrustes-aligned space.
# Arrow direction = where the site "moves" when you change representation.

seg_12 <- left_join(
  traj_all |> filter(layer == "L1") |> select(site, x, y),
  traj_all |> filter(layer == "L2") |> select(site, x2=x, y2=y),
  by = "site")
seg_23 <- left_join(
  traj_all |> filter(layer == "L2") |> select(site, x, y),
  traj_all |> filter(layer == "L3") |> select(site, x2=x, y2=y),
  by = "site")

p_traj <- ggplot() +
  # L1→L2 arrows (solid)
  geom_segment(data = seg_12,
               aes(x=x, y=y, xend=x2, yend=y2),
               arrow = arrow(length=unit(0.18,"cm"), type="open"),
               colour = "#aaaaaa", linewidth = 0.6) +
  # L2→L3 arrows (dashed) — only if L3 exists
  {if (!is.null(mat3))
    geom_segment(data = seg_23,
                 aes(x=x, y=y, xend=x2, yend=y2),
                 arrow = arrow(length=unit(0.18,"cm"), type="open"),
                 colour = "#cccccc", linewidth = 0.5, linetype = "dashed")
  } +
  # Points for each layer
  geom_point(data = traj_all,
             aes(x=x, y=y, colour=layer, shape=layer), size=3.5) +
  geom_text_repel(data = traj_all |> filter(layer == "L1"),
                  aes(x=x, y=y, label=site),
                  size=2.8, colour="grey30", max.overlaps=20, box.padding=0.35) +
  scale_colour_manual(values=COL, name="Layer") +
  scale_shape_manual(values=c(L1=16, L2=17, L3=15), name="Layer") +
  labs(
    title    = "Site trajectories across representation layers",
    subtitle = paste("L1 (●) = flux+EVI phenofit  |  L2 (▲) = sonification",
                     "  |  L3 (■) = ring-width network",
                     "\nAll rotated to L1 reference frame via symmetric Procrustes",
                     "\nSolid arrow = L1→L2  |  Dashed arrow = L2→L3"),
    x = "PC1 (Procrustes-aligned)", y = "PC2 (Procrustes-aligned)"
  ) +
  theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank(), legend.position = "bottom")

print(p_traj)
ggsave(file.path(OUT_DIR, "site_trajectories.png"),
       p_traj, width=10, height=8, dpi=200, bg="white")

# ── Fig B: Per-site residuals (how much each site disagrees between layers) ──
p_resid <- ggplot(proc_resid,
                  aes(x=reorder(site, residual), y=residual, fill=comparison)) +
  geom_col(position="dodge", width=0.7) +
  scale_fill_manual(values=c("#2a9d8f","#e9c46a","#e76f51"), name=NULL) +
  coord_flip() +
  labs(
    title    = "Per-site Procrustes residuals",
    subtitle = "High = site occupies a different relative position between layers\n→ these sites gain most from the new representation",
    x=NULL, y="Procrustes residual"
  ) +
  theme_minimal(base_size=10) +
  theme(panel.grid.minor=element_blank(), legend.position="bottom")

print(p_resid)
ggsave(file.path(OUT_DIR, "procrustes_residuals.png"),
       p_resid, width=9, height=6, dpi=200, bg="white")

# ── Fig C: Proximity change — delta distance in L2 and L3 vs L1 ───────────────
# Each dot = a site pair. X = distance in L1, Y = distance in L2 (or L3).
# Dots below diagonal: pair converges in L2/L3 (hidden similarity revealed).
# Dots above diagonal: pair diverges (hidden difference revealed).

if ("delta_L2" %in% names(prox)) {
  p_prox_L2 <- ggplot(prox, aes(x=d_L1, y=d_L2)) +
    geom_abline(slope=1, intercept=0, linetype="dashed", colour="grey60") +
    geom_point(aes(colour=delta_L2), size=2.5, alpha=0.8) +
    geom_text_repel(
      data = bind_rows(
        slice_min(prox, delta_L2, n=4),
        slice_max(prox, delta_L2, n=4)
      ),
      aes(label=paste(s1, s2, sep="–")),
      size=2.5, max.overlaps=20, box.padding=0.3
    ) +
    scale_colour_gradient2(low="#264653", mid="white", high="#e76f51",
                           midpoint=0, name="Δdist\n(L2−L1)") +
    labs(
      title    = "Proximity change: L1 (flux) → L2 (sonification)",
      subtitle = "Below diagonal: pair converges (hidden similarity)\nAbove diagonal: pair diverges (hidden difference)",
      x="Distance in L1 (flux space)",
      y="Distance in L2 (acoustic space)"
    ) +
    theme_minimal(base_size=11) +
    theme(panel.grid.minor=element_blank())

  print(p_prox_L2)
  ggsave(file.path(OUT_DIR, "proximity_change_L2.png"),
         p_prox_L2, width=8, height=7, dpi=200, bg="white")
}

if ("delta_L3" %in% names(prox)) {
  p_prox_L3 <- ggplot(prox, aes(x=d_L1, y=d_L3)) +
    geom_abline(slope=1, intercept=0, linetype="dashed", colour="grey60") +
    geom_point(aes(colour=delta_L3), size=2.5, alpha=0.8) +
    geom_text_repel(
      data = bind_rows(
        slice_min(prox, delta_L3, n=4),
        slice_max(prox, delta_L3, n=4)
      ),
      aes(label=paste(s1, s2, sep="–")),
      size=2.5, max.overlaps=20, box.padding=0.3
    ) +
    scale_colour_gradient2(low="#264653", mid="white", high="#e76f51",
                           midpoint=0, name="Δdist\n(L3−L1)") +
    labs(
      title    = "Proximity change: L1 (flux) → L3 (dendro)",
      subtitle = "Below diagonal: pair converges (hidden similarity)\nAbove diagonal: pair diverges (hidden difference)",
      x="Distance in L1 (flux space)",
      y="Distance in L3 (dendro space)"
    ) +
    theme_minimal(base_size=11) +
    theme(panel.grid.minor=element_blank())

  print(p_prox_L3)
  ggsave(file.path(OUT_DIR, "proximity_change_L3.png"),
         p_prox_L3, width=8, height=7, dpi=200, bg="white")
}

# ── Fig D: Procrustes summary bar ────────────────────────────────────────────
p_m2 <- ggplot(proc_summary, aes(x=comparison, y=residual, fill=comparison)) +
  geom_col(width=0.6) +
  geom_text(aes(label=sprintf("%s\n1-m²=%.3f", signif, residual)),
            vjust=-0.2, size=3.2) +
  scale_fill_manual(values=c("#2a9d8f","#e9c46a","#e76f51"), guide="none") +
  ylim(0, 1.1) +
  labs(
    title    = "Procrustes residual variance (1 − m²)",
    subtitle = "How much structure is NOT shared between representation layers",
    x=NULL, y="1 − m²"
  ) +
  theme_minimal(base_size=11) +
  theme(panel.grid.minor=element_blank())

print(p_m2)
ggsave(file.path(OUT_DIR, "procrustes_summary.png"),
       p_m2, width=6, height=5, dpi=200, bg="white")

# ══════════════════════════════════════════════════════════════════════════════
# 5b. HYSTERESIS LOOPS — acoustic signal vs flux over the annual cycle
#
# Core question: does the acoustic encoding follow the same seasonal trajectory
# as the biological signal, or is there a systematic lead/lag (hysteresis)?
#
# A closed loop (instead of a straight line) means the acoustic metric does NOT
# mirror the flux variable symmetrically: the spring rise differs from the
# autumn decline. This is the acoustic "memory" or "inertia" of the sonification.
#
# Panel A: RMS acoustic power vs GPP
#   — RMS tracks total WAV energy; GPP tracks photosynthesis.
#   — If the loop is clockwise: RMS rises before GPP (spring acoustic lead).
#   — If counterclockwise: RMS lags GPP (acoustic inertia).
#
# Panel B: ZCR temporal complexity vs EVI
#   — ZCR is high when the signal oscillates rapidly through zero (dormant season:
#     small flux values → near-zero WAV → many zero crossings).
#   — EVI is high in summer. Expect an inverse / asymmetric loop.
#
# Panel C: gpp_reco ratio vs NEE  [per-site facets]
#   — gpp_reco = e_gpp / e_reco = acoustic carbon balance proxy.
#   — NEE shows the actual carbon balance. Does the ratio track NEE seasonally?
#   — Per-site facets reveal which sites show anomalous acoustic encoding.
#
# Thin lines = individual sites; thick line = cross-site mean; arrow = Jan→Dec.
# ══════════════════════════════════════════════════════════════════════════════
cat("\n══ HYSTERESIS LOOPS (acoustic vs flux) ══\n")

ring_metrics <- tryCatch(
  read.csv(file.path(OUT_DIR, "per_ring_metrics.csv"), stringsAsFactors = FALSE),
  error = function(e) { cat("  [WARN] per_ring_metrics.csv not found\n"); NULL })

daily_flux <- tryCatch(
  read.csv(file.path(OUT_DIR, "dati_giornalieri.csv"), stringsAsFactors = FALSE),
  error = function(e) { cat("  [WARN] dati_giornalieri.csv not found\n"); NULL })

if (!is.null(ring_metrics) && !is.null(daily_flux)) {

  MONTH_BREAKS <- c(1,32,60,91,121,152,182,213,244,274,305,335,366)
  MONTH_LABS   <- c("Jan","Feb","Mar","Apr","May","Jun",
                    "Jul","Aug","Sep","Oct","Nov","Dec")
  SEASON_COL   <- c(Inverno="#4a90d9", Primavera="#52b788",
                    Estate="#f4a261", Autunno="#a98467", Inverno2="#7eb8f7")

  season_of <- function(m) dplyr::case_when(
    m %in% c(12,1,2)  ~ "Inverno",
    m %in% c(3,4,5)   ~ "Primavera",
    m %in% c(6,7,8)   ~ "Estate",
    m %in% c(9,10,11) ~ "Autunno",
    TRUE               ~ "Inverno"
  )

  # ── Monthly means per site ────────────────────────────────────────────────
  monthly_L2 <- ring_metrics |>
    mutate(month = cut(doy_approx, breaks = MONTH_BREAKS,
                       labels = 1:12, right = FALSE) |> as.integer()) |>
    filter(!is.na(month)) |>
    group_by(site, month) |>
    summarise(rms      = mean(rms,      na.rm = TRUE),
              zcr      = mean(zcr,      na.rm = TRUE),
              gpp_reco = mean(gpp_reco, na.rm = TRUE),
              .groups  = "drop")

  monthly_L1 <- daily_flux |>
    mutate(month = cut(doy, breaks = MONTH_BREAKS,
                       labels = 1:12, right = FALSE) |> as.integer()) |>
    filter(!is.na(month)) |>
    group_by(site, month) |>
    summarise(GPPmean  = mean(GPPmean,  na.rm = TRUE),
              RECOmean = mean(RECOmean, na.rm = TRUE),
              NEEmean  = mean(NEEmean,  na.rm = TRUE),
              EVImean  = mean(EVImean,  na.rm = TRUE),
              .groups  = "drop")

  hyst <- left_join(monthly_L2, monthly_L1, by = c("site","month")) |>
    mutate(
      month_lab = factor(MONTH_LABS[month], levels = MONTH_LABS),
      season    = season_of(month),
      season    = ifelse(month == 12L, "Inverno2", season),
      season    = factor(season, levels = names(SEASON_COL))
    )

  # Cross-site mean trajectory
  hyst_mean <- hyst |>
    group_by(month, month_lab, season) |>
    summarise(across(c(rms, zcr, gpp_reco, GPPmean, RECOmean, NEEmean, EVImean),
                     \(x) mean(x, na.rm = TRUE)),
              .groups = "drop") |>
    arrange(month)

  # Close the loop (repeat January at end so path connects back)
  hyst_loop <- bind_rows(hyst_mean, hyst_mean[1L, ])

  cat(sprintf("  Sites: %d  |  Site×month rows: %d\n",
              n_distinct(hyst$site), nrow(hyst)))

  # ── Panel A: RMS vs EVI ───────────────────────────────────────────────────
  # RMS = total acoustic power; EVI = vegetation greenness.
  # Both driven by canopy activity, but through different pathways.
  # Loop asymmetry = spring vs autumn encoding difference.
  p_rms_evi <- ggplot() +
    geom_path(data    = hyst |> arrange(site, month),
              mapping = aes(x = EVImean, y = rms, group = site),
              colour = "grey82", linewidth = 0.3, alpha = 0.7) +
    geom_path(data    = hyst_loop,
              mapping = aes(x = EVImean, y = rms, group = 1),
              colour = "grey30", linewidth = 1.1,
              arrow  = arrow(length = unit(0.20, "cm"), type = "open", ends = "last")) +
    geom_point(data    = hyst_mean,
               mapping = aes(x = EVImean, y = rms, colour = season),
               size = 4.5) +
    geom_text_repel(data    = hyst_mean,
                    mapping = aes(x = EVImean, y = rms,
                                  label = month_lab, colour = season),
                    size = 3.2, fontface = "bold", show.legend = FALSE,
                    max.overlaps = 20, box.padding = 0.45) +
    scale_colour_manual(values = SEASON_COL, name = NULL) +
    labs(
      title    = "Hysteresis: RMS acoustic power vs EVI",
      subtitle = paste("Clockwise → RMS leads EVI (spring: canopy greens up after acoustic peak)",
                       "\nCounterclockwise → RMS lags EVI",
                       "\nThin = individual sites  |  Thick = cross-site mean"),
      x = "EVI (vegetation greenness)",
      y = "RMS acoustic power (wideband)"
    ) +
    theme_minimal(base_size = 11) +
    theme(panel.grid.minor = element_blank(), legend.position = "bottom")

  # ── Panel B: RMS vs NEE ───────────────────────────────────────────────────
  # RMS vs NEE (plotted as −NEE = uptake positive).
  # Tests whether the total acoustic energy tracks the carbon balance.
  # Narrow loop = tight coupling; wide loop = acoustic encoding independent of C-flux.
  hyst_loop_b <- bind_rows(hyst_mean, hyst_mean[1L, ])

  p_rms_nee <- ggplot() +
    geom_path(data    = hyst |> arrange(site, month),
              mapping = aes(x = -NEEmean, y = rms, group = site),
              colour = "grey82", linewidth = 0.3, alpha = 0.7) +
    geom_path(data    = hyst_loop_b,
              mapping = aes(x = -NEEmean, y = rms, group = 1),
              colour = "grey30", linewidth = 1.1,
              arrow  = arrow(length = unit(0.20, "cm"), type = "open", ends = "last")) +
    geom_point(data    = hyst_mean,
               mapping = aes(x = -NEEmean, y = rms, colour = season),
               size = 4.5) +
    geom_text_repel(data    = hyst_mean,
                    mapping = aes(x = -NEEmean, y = rms,
                                  label = month_lab, colour = season),
                    size = 3.2, fontface = "bold", show.legend = FALSE,
                    max.overlaps = 20, box.padding = 0.45) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey60",
               linewidth = 0.5) +
    scale_colour_manual(values = SEASON_COL, name = NULL) +
    labs(
      title    = "Hysteresis: RMS acoustic power vs NEE",
      subtitle = paste("−NEE > 0 = net C uptake (summer); −NEE < 0 = net C release",
                       "\nLoop width = acoustic decoupling from carbon balance"),
      x = expression("−NEE (net carbon uptake, μmol CO"[2]*" m"^{-2}*" s"^{-1}*")"),
      y = "RMS acoustic power (wideband)"
    ) +
    theme_minimal(base_size = 11) +
    theme(panel.grid.minor = element_blank(), legend.position = "bottom")

  # ── Panels A+B combined ───────────────────────────────────────────────────
  p_hyst <- p_rms_evi + p_rms_nee +
    plot_layout(guides = "collect") &
    theme(legend.position = "bottom")

  print(p_hyst)
  ggsave(file.path(OUT_DIR, "hysteresis_acoustic_flux.png"),
         p_hyst, width = 13, height = 6, dpi = 200, bg = "white")

  # ── Panel C: gpp_reco ratio vs NEE — per-site facets ─────────────────────
  # Reveals which sites show anomalous acoustic carbon-balance encoding.
  # If gpp_reco tracks −NEE correctly: the encoding is faithful.
  # Divergence (loop width) = acoustic distortion of the C-balance signal.
  hyst_sites <- hyst |>
    filter(!is.na(gpp_reco) & !is.na(NEEmean)) |>
    group_by(site) |>
    filter(n() == 12L) |>           # only sites with all 12 months
    ungroup() |>
    arrange(site, month)

  if (nrow(hyst_sites) > 0) {
    hyst_sites_loop <- bind_rows(
      hyst_sites,
      hyst_sites |> group_by(site) |> slice(1L) |> ungroup()
    ) |> arrange(site, month)

    p_facet <- ggplot() +
      geom_path(data    = hyst_sites_loop,
                mapping = aes(x = -NEEmean, y = gpp_reco,
                              group = site, colour = season),
                linewidth = 0.7,
                arrow = arrow(length = unit(0.14,"cm"), type="open", ends="last")) +
      geom_point(data    = hyst_sites,
                 mapping = aes(x = -NEEmean, y = gpp_reco, colour = season),
                 size = 1.8) +
      scale_colour_manual(values = SEASON_COL, name = NULL) +
      facet_wrap(~site, ncol = 4, scales = "free") +
      labs(
        title    = "Per-site hysteresis: GPP/RECO acoustic ratio vs NEE",
        subtitle = "Narrow loop = faithful C-balance encoding  |  Wide loop = acoustic distortion",
        x = "−NEE (net carbon uptake,  μmol CO₂ m⁻² s⁻¹)",
        y = "GPP/RECO acoustic band-energy ratio"
      ) +
      theme_minimal(base_size = 10) +
      theme(panel.grid.minor = element_blank(),
            legend.position  = "bottom",
            strip.text       = element_text(face = "bold", size = 9))

    print(p_facet)
    ggsave(file.path(OUT_DIR, "hysteresis_persite.png"),
           p_facet, width = 13, height = 10, dpi = 200, bg = "white")
    cat(sprintf("  Per-site hysteresis: %d sites with complete 12-month data\n",
                n_distinct(hyst_sites$site)))
  }

  cat("  Hysteresis plots saved\n")

} else {
  cat("  Hysteresis skipped (per_ring_metrics.csv and dati_giornalieri.csv needed)\n")
}

# ══════════════════════════════════════════════════════════════════════════════
# 6. SAVE
# ══════════════════════════════════════════════════════════════════════════════
cat("\n══ SAVING ══\n")

write.csv(proc_summary,  file.path(OUT_DIR, "procrustes_results.csv"),   row.names=FALSE)
write.csv(proc_resid,    file.path(OUT_DIR, "procrustes_residuals.csv"), row.names=FALSE)
write.csv(displ,         file.path(OUT_DIR, "site_displacement.csv"),    row.names=FALSE)
write.csv(prox,          file.path(OUT_DIR, "proximity_changes.csv"),    row.names=FALSE)

cat("procrustes_results.csv    — global Procrustes summary\n")
cat("procrustes_residuals.csv  — per-site residuals\n")
cat("site_displacement.csv     — path length per site across layers\n")
cat("proximity_changes.csv     — all pairwise distance changes\n")
cat("\n══ SCRIPT 04 COMPLETE ══\n")
