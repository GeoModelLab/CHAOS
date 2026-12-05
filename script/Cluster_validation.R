# ══════════════════════════════════════════════════════════════════════════════
# question2_cluster_validation.R — silhouette-width validation for every
# clustering used in question2_bioacoustic_indices.R
#
# CANONICAL VERSION NOTE: corrected to validate H (total acoustic entropy,
# Hf x Ht) rather than the retired HET (temporal heterogeneity) index — keep
# this METS list IN SYNC with question2_bioacoustic_indices.R.
#
# For each clustering (the joint index x phenophase PCA, each of the six
# per-index trajectory PCAs, and the classical phenology PCA), computes
# average silhouette width for k = 2-5 on PC1-PC2 k-means solutions, plus the
# minimum cluster size at each k. Degenerate solutions (min cluster size < 3
# of 15 sites) are NOT filtered out here — that filtering is a downstream,
# manual step (see paper Methods §2.3.3: "smallest k achieving the highest
# silhouette width among NON-DEGENERATE solutions"), so both `sil_all` and
# the naive `best_k` (plain silhouette-max, ignoring degeneracy) are written
# out; always cross-check best_k against min_cluster_size before using it.
# ══════════════════════════════════════════════════════════════════════════════
library(dplyr); library(tidyr); library(here); library(FactoMineR); library(cluster)

OUT_DIR <- here("output")
pr <- read.csv(here("output","per_ring_metrics.csv"))
cl <- read.csv(here("output","metriche_classiche.csv"))
ac <- read.csv(here("output","metriche_acustiche.csv")) |>
  mutate(SGS_ACO=SGS_L2, MAT_ACO=MAT_L2, SEN_ACO=SEN_L2, EGS_ACO=EGS_L2)

norm01 <- function(x){ r<-range(x,na.rm=TRUE); if(diff(r)<1e-9) return(x*0); (x-r[1])/diff(r) }

# ── six canonical indices (KEEP IN SYNC with question2_bioacoustic_indices.R) ─
METS <- c("rms", "Hf", "Ht", "SFM", "zcr", "aci")
mappa_indici <- c("rms"="RMS", "Hf"="Hf", "Ht"="Ht", "SFM"="SFM", "zcr"="ZCR", "aci"="ACI")

sil_for_k <- function(coords, k){
  set.seed(42); km <- kmeans(coords, centers=k, nstart=25)
  sw <- silhouette(km$cluster, dist(coords))
  data.frame(k=k, avg_sil=mean(sw[,3]), min_cluster_size=min(table(km$cluster)))
}
validate_clustering <- function(coords, label) bind_rows(lapply(2:5, function(k) sil_for_k(coords,k))) |> mutate(label=label, .before=1)

# ══════════════════════════════════════════════════════════════════════════════
# 1. JOINT (index x phenophase) PCA — rebuild exactly as in
# question2_bioacoustic_indices.R Sections 0-1
# ══════════════════════════════════════════════════════════════════════════════
pr <- pr |>
  left_join(ac |> select(site, SGS_ACO, MAT_ACO, SEN_ACO, EGS_ACO), by="site") |>
  mutate(phase = case_when(
    doy_approx < SGS_ACO | doy_approx > EGS_ACO ~ "Dormancy",
    doy_approx >= SGS_ACO & doy_approx < MAT_ACO ~ "Growth",
    doy_approx >= MAT_ACO & doy_approx < SEN_ACO ~ "Greendown",
    doy_approx >= SEN_ACO & doy_approx <= EGS_ACO ~ "Decline"),
    phase = factor(phase, levels=c("Dormancy","Growth","Greendown","Decline")))

phase_means <- pr |> filter(!is.na(phase)) |> group_by(site, phase) |>
  summarise(across(all_of(METS), ~mean(.x, na.rm=TRUE)), .groups="drop")
phase_wide  <- phase_means |> pivot_wider(names_from=phase, values_from=all_of(METS), names_sep="_")
mat_phase <- phase_wide |> select(-site) |> as.matrix()
mat_phase <- apply(mat_phase, 2, function(x){ x[is.na(x)] <- mean(x, na.rm=TRUE); x })
mat_phase <- mat_phase[, apply(mat_phase, 2, function(x) var(x) > 1e-10), drop=FALSE]
rownames(mat_phase) <- phase_wide$site

res.pca <- PCA(mat_phase, scale.unit=TRUE, graph=FALSE)
sil_joint <- validate_clustering(res.pca$ind$coord[,1:2], "Joint (index x phenophase)")

# ══════════════════════════════════════════════════════════════════════════════
# 2. PER-INDEX TRAJECTORY PCAs — rebuild exactly as in
# question2_bioacoustic_indices.R Section 4-5
# ══════════════════════════════════════════════════════════════════════════════
sil_per_index <- bind_rows(lapply(METS, function(m){
  wide <- pr |> group_by(site) |> mutate(v=norm01(.data[[m]])) |>
    select(site,ring,v) |> pivot_wider(names_from=ring, values_from=v) |>
    tibble::column_to_rownames("site") |> as.matrix()
  wide[is.na(wide)] <- 0
  pc <- prcomp(wide, scale.=FALSE, center=TRUE)
  validate_clustering(pc$x[,1:2], mappa_indici[m])
}))

# ══════════════════════════════════════════════════════════════════════════════
# 3. CLASSICAL PHENOLOGY PCA — rebuild exactly as in
# question2_bioacoustic_indices.R Section 6
# ══════════════════════════════════════════════════════════════════════════════
classical_feat <- cl |> select(site, SGS, MAT, SEN, EGS, SGSgpp, MATgpp, SENgpp, EGSgpp,
                               SGSreco, MATreco, SENreco, EGSreco, SGSnee, MATnee, SENnee, EGSnee)
mat_cl <- classical_feat |> select(-site) |> as.matrix()
mat_cl <- apply(mat_cl, 2, function(x){ x[is.na(x)]<-mean(x,na.rm=TRUE); x })
pca_cl <- prcomp(mat_cl, scale.=TRUE, center=TRUE)
sil_classical <- validate_clustering(pca_cl$x[,1:2], "Classical phenology")

# ══════════════════════════════════════════════════════════════════════════════
# 4. COMBINE, PRINT, SAVE
# ══════════════════════════════════════════════════════════════════════════════
sil_all <- bind_rows(sil_joint, sil_per_index, sil_classical)

cat("══ Average silhouette width by k, for every clustering used in the paper ══\n")
print(as.data.frame(sil_all |> mutate(avg_sil=round(avg_sil,3))), row.names=FALSE)
write.csv(sil_all, file.path(OUT_DIR,"cluster_k_validation_silhouette.csv"), row.names=FALSE)

# naive best-k (silhouette-max, IGNORING degeneracy) — for reference only;
# always cross-check against min_cluster_size before treating as final
best_k <- sil_all |> group_by(label) |> slice_max(avg_sil, n=1) |>
  select(label, best_k=k, avg_sil, min_cluster_size)
cat("\n  Naive best k by silhouette width (NOT degeneracy-filtered), per clustering:\n")
print(as.data.frame(best_k |> mutate(avg_sil=round(avg_sil,3))), row.names=FALSE)

# degeneracy-filtered best-k (min_cluster_size >= 3), the actual paper rule
best_k_valid <- sil_all |> filter(min_cluster_size>=3) |> group_by(label) |> slice_max(avg_sil, n=1) |>
  select(label, best_k=k, avg_sil, min_cluster_size)
cat("\n  VALID best k (min_cluster_size >= 3, the paper's actual selection rule):\n")
print(as.data.frame(best_k_valid |> mutate(avg_sil=round(avg_sil,3))), row.names=FALSE)
write.csv(best_k_valid, file.path(OUT_DIR,"cluster_k_validation_best_valid.csv"), row.names=FALSE)

cat("\n\u2713 question2_cluster_validation complete\n")

