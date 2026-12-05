# ══════════════════════════════════════════════════════════════════════════════
# CHAOS PIPELINE — Q3_site_characterisation.R (FactoMineR + factoextra)
# (canonical Question-3 script; supersedes question2_bioacoustic_indices.R,
#  0X_question2b.R and question2_cluster_validation.R, all moved to old/)
# Run order: 01_flux_analysis.R -> 02_extraction.R -> Q3_site_characterisation.R
#
# QUESTION 3: do the six bioacoustic indices provide an acoustic
# CHARACTERISATION of the SITES, resolving functional diversity among forests
# along multiple, complementary dimensions?
#
# CANONICAL INDEX SET (the paper's six): RMS, Hf, Ht, SFM, ZCR, ACI, grouped
# into two acoustic domains — Activity {RMS, Ht, ACI} and Spectral {Hf, SFM,
# ZCR}. All six are already columns of per_ring_metrics.csv (02_extraction.R);
# no new feature extraction is needed. (Earlier drafts using AMM/SKW/HET or
# BI/NDSI/H are retired in old/.)
#
# MAIN-TEXT FIGURES produced here:
#   figure5_bioacoustic_trajectories.png : per-index seasonal trajectories,
#          one k-means site clustering per index.
#   figure5b_site_typology_heatmap.png   : site x index typology (descriptive
#          cluster label per site per index).
#   figure_index_concordance.png         : cross-index shape concordance
#          (adjusted Rand index matrix; median |ARI| annotated). Near-zero
#          off-diagonal = the six indices span nearly independent dimensions.
#   figure_mca_dendrogram.png            : hierarchical structure of the site
#          typology (Ward on the label-matching similarity, k = 4).
#   figure6_mca_biplot.png               : MCA biplot (SYNTHESIS), sites
#          coloured by the same typology k = 4 groups.
#
# The four site groups are defined by cutting the site-typology dendrogram at
# k = 4 (Section 19); the MCA provides the ordination in which these groups are
# displayed. Redundancy with classical phenology is summarised by a SINGLE
# adjusted Rand index between the four site groups and the classical
# phenological clustering (Section 19). The per-index magnitude
# (Spearman) concordance and per-index ARI-vs-classical table of earlier drafts
# have been dropped; only shape (ARI) concordance is shown.
#
# Hysteresis / climate-forcing analyses are NOT part of the paper and are not
# in this pipeline (old/04_hysteresis.R).
# ══════════════════════════════════════════════════════════════════════════════

library(dplyr)
library(tidyr)
library(ggplot2)
library(ggrepel)
library(here)
library(FactoMineR)
library(factoextra)
library(corrplot)
library(RColorBrewer)
library(patchwork)
library(lemon)   # facet_rep_wrap (repeated axis tick labels per row) — Section 12

OUT_DIR <- here("output")

pr <- read.csv(here("output", "per_second_metrics.csv"))
cl <- read.csv(here("output", "standard_metrics.csv"))
ac <- read.csv(here("output", "sonified_metrics.csv"))

norm01 <- function(x) {
  r <- range(x, na.rm=TRUE)
  if(diff(r) < 1e-9) return(x * 0)
  (x - r[1]) / diff(r)
}

adj_rand <- function(a,b){
  tab<-table(a,b); nij<-sum(choose(tab,2))
  ai<-sum(choose(rowSums(tab),2)); bj<-sum(choose(colSums(tab),2))
  N<-choose(length(a),2); ex<-ai*bj/N; mx<-(ai+bj)/2
  if(mx-ex==0) return(NA_real_); (nij-ex)/(mx-ex) }

report_cluster_sizes <- function(cl_vec, label){
  sizes <- table(cl_vec)
  cat(sprintf("  [%s] cluster sizes: %s", label, paste(sprintf("k%s=%d", names(sizes), sizes), collapse=", ")))
  if(any(sizes==1)) cat("  <-- WARNING: singleton cluster(s) present, solution may be unstable\n") else cat("\n")
}

# ── six canonical indices (the paper's set) ─────────────────────────────────
# Two acoustic domains, all six already computed by 02_extraction.R (no new
# extraction needed):
#   Activity : RMS (broadband intensity), Ht (temporal entropy of the
#              envelope), ACI (Acoustic Complexity Index; Pieretti et al. 2011)
#   Spectral : Hf (spectral entropy), SFM (spectral flatness), ZCR
#              (zero-crossing rate)
# Column names in per_ring_metrics.csv are lowercase for rms/zcr/aci and
# mixed-case for Hf/Ht/SFM — preserved exactly here.
METS <- c("rms", "Hf", "Ht", "SFM", "zcr", "aci")
domain_of <- c(rms="Activity", Hf="Spectral", Ht="Activity",
               SFM="Spectral", zcr="Spectral", aci="Activity")

pal_cl     <- c("1" = "#e76f51", "2" = "#2a9d8f", "3" = "#457b9d", "4" = "#e9c46a")
pal_domain <- c(Activity = "#D95F02", Spectral = "#7570B3")

mappa_indici <- c("rms" = "RMS", "Hf" = "Hf", "Ht" = "Ht", "SFM" = "SFM", "zcr" = "ZCR", "aci" = "ACI")
mappa_fasi   <- c("Decline" = "Dec", "Growth" = "Gro", "Dormancy" = "Dor", "Greendown" = "Grd")
METS_SHORT   <- unname(mappa_indici[METS])
short_to_domain <- setNames(unname(domain_of[METS]), unname(mappa_indici[METS]))

# Domain-ordered metric levels (Amplitude, Spectral, Complexity — 2 indices
# each), used for the Figure 5 facet layout (each row = one domain), the
# heatmap column order, and the cluster-label table order. HARDCODED (not
# derived via match()/order() on short_to_domain) so a silent upstream name
# mismatch can never produce an NA that order() then sorts to the end,
# silently scrambling the row layout — see reorganisation note above; this
# is exactly the bug that was chased for several iterations.
domain_order      <- c("Activity", "Spectral")
# facet/column order for Figures 5 & 6: indices in METS order (paper layout)
metric_by_domain  <- c("RMS", "ACI", "Ht", "SFM","Hf", "ZCR")
stopifnot(setequal(metric_by_domain, METS_SHORT))  # fails loudly if METS changes and this isn't updated

# ══════════════════════════════════════════════════════════════════════════════
# 1. CLASSIFY EACH RING into its ACOUSTIC phenophase window
# ══════════════════════════════════════════════════════════════════════════════
cat("══ 1. Acoustic phenophase classification ══\n")
ac <- ac |> mutate(SGS_ACO=SGS_L2, MAT_ACO=MAT_L2, SEN_ACO=SEN_L2, EGS_ACO=EGS_L2)

pr <- pr |>
  left_join(ac |> select(site, SGS_ACO, MAT_ACO, SEN_ACO, EGS_ACO), by="site") |>
  mutate(phase = case_when(
    doy_approx < SGS_ACO | doy_approx > EGS_ACO ~ "Dormancy",
    doy_approx >= SGS_ACO & doy_approx < MAT_ACO ~ "Growth",
    doy_approx >= MAT_ACO & doy_approx < SEN_ACO ~ "Greendown",
    doy_approx >= SEN_ACO & doy_approx <= EGS_ACO ~ "Decline"),
    phase = factor(phase, levels=c("Dormancy", "Growth", "Greendown", "Decline")))

# ══════════════════════════════════════════════════════════════════════════════
# 2. PER-PHENOPHASE AGGREGATION & JOINT PCA (FactoMineR) — becomes FIGURE 4A
# ══════════════════════════════════════════════════════════════════════════════
cat("\n══ 2. Per-phenophase (ACO-segmented) mean index values + joint PCA ══\n")
phase_means <- pr |>
  filter(!is.na(phase)) |>
  group_by(site, phase) |>
  summarise(across(all_of(METS), ~mean(.x, na.rm=TRUE)), .groups="drop")

phase_wide <- phase_means |>
  pivot_wider(names_from=phase, values_from=all_of(METS), names_sep="_")
write.csv(phase_wide, file.path(OUT_DIR, "bioacoustic_by_phenophase.csv"), row.names=FALSE)

mat_phase <- phase_wide |> select(-site) |> as.matrix()
mat_phase <- apply(mat_phase, 2, function(x){ x[is.na(x)] <- mean(x, na.rm=TRUE); x })
mat_phase <- mat_phase[, apply(mat_phase, 2, function(x) var(x) > 1e-10), drop=FALSE]
rownames(mat_phase) <- phase_wide$site

vec_names <- colnames(mat_phase)
phase_raw <- sub(".*_", "", vec_names)
index_raw <- sub("_(Dormancy|Growth|Greendown|Decline)$", "", vec_names)
nuovo_indice <- coalesce(mappa_indici[index_raw], index_raw)
nuova_fase   <- coalesce(mappa_fasi[phase_raw], phase_raw)
colnames(mat_phase) <- paste0(nuovo_indice, "_", nuova_fase)

res.pca <- PCA(mat_phase, scale.unit=TRUE, graph=FALSE)
eig.val <- get_eigenvalue(res.pca)
cat(sprintf("  PCA (FactoMineR): PC1=%.1f%% PC2=%.1f%% PC3=%.1f%%\n",
            eig.val[1,2], eig.val[2,2], eig.val[3,2]))

set.seed(42)
pca_coords <- res.pca$ind$coord[, 1:2]
res.kmeans <- kmeans(pca_coords, centers = 2, nstart = 25)
# k=2: with the six-index set here, k=3 for this joint ordination is
# DEGENERATE (silhouette-validation in question2_cluster_validation.R gives
# min cluster size = 1 at k=3, 4, and 5); only k=2 has a non-degenerate
# minimum cluster size (6) among the top-silhouette solutions.
cl_phase <- res.kmeans$cluster
report_cluster_sizes(cl_phase, "index x phenophase, k-means k=2 (only non-degenerate solution)")
cat("  Cluster assignment:\n")
for(g in 1:2) cat(sprintf("    %d: %s\n", g, paste(sort(names(cl_phase[cl_phase==g])),collapse=", ")))

scores_df <- as.data.frame(pca_coords)
scores_df$cluster <- factor(cl_phase)
hull_df <- scores_df |> group_by(cluster) |> slice(chull(Dim.1, Dim.2))

# aggregate the 24 index x phenophase loadings into 6 per-index arrows: the
# full phenophase-level biplot (24 arrows) was too dense to read; averaging
# the 4 phenophase loadings per index gives one arrow per index (guaranteed
# to show all 6), while the full 24-loading table is kept as supplementary CSV
var_loadings_full <- as.data.frame(res.pca$var$coord[,1:2])
var_loadings_full$feature <- rownames(var_loadings_full)
var_loadings_full$index <- sub("_.*$","",var_loadings_full$feature)
var_loadings_full$phase <- sub("^[A-Z]+_","",var_loadings_full$feature)
write.csv(var_loadings_full, file.path(OUT_DIR,"bioacoustic_phenophase_pca_loadings_full.csv"), row.names=FALSE)

var_agg <- var_loadings_full |> group_by(index) |>
  summarise(Dim.1=mean(Dim.1), Dim.2=mean(Dim.2), .groups="drop")
var_agg$domain <- short_to_domain[var_agg$index]

cat("\n  Per-index averaged loadings (mean across 4 phenophases), used in Figure 4A:\n")
print(as.data.frame(var_agg |> mutate(across(c(Dim.1,Dim.2), ~round(.x,3)))), row.names=FALSE)

sf <- max(abs(scores_df[,c("Dim.1","Dim.2")])) / max(abs(var_agg[,c("Dim.1","Dim.2")])) * 0.7
var_agg$Dim.1s <- var_agg$Dim.1 * sf
var_agg$Dim.2s <- var_agg$Dim.2 * sf
# ══════════════════════════════════════════════════════════════════════════════
# 3. CLUSTER CHARACTERISATION of the joint PCA (catdes) — continuous variables
# ══════════════════════════════════════════════════════════════════════════════
cat("\n══ 3. Cluster characterisation of joint PCA (catdes) ══\n")
df_car <- as.data.frame(mat_phase); df_car$Cluster <- factor(cl_phase)
caratterizzazione <- catdes(df_car, num.var=ncol(df_car), proba=0.1)
for(cid in names(caratterizzazione$category)){
  cat(sprintf("\n\u2794 Significant variables for cluster %s:\n", cid))
  print(caratterizzazione$quanti[[cid]])
}

# ══════════════════════════════════════════════════════════════════════════════
# 5. SITE-MEAN CORRELATION MATRIX — magnitude concordance, NOT the same as
# trajectory-shape ARI below (feeds Table 2, Section 16; not a standalone figure)
# ══════════════════════════════════════════════════════════════════════════════
cat("\n══ 5. Site-mean correlation matrix (magnitude concordance) ══\n")
corr_df <- pr |> group_by(site) |> summarise(across(all_of(METS), ~mean(.x, na.rm=TRUE)), .groups="drop")
corr_mat <- corr_df |> select(-site) |> cor(use="pairwise.complete.obs", method="spearman")
write.csv(corr_mat, file.path(OUT_DIR, "bioacoustic_indices_correlation_matrix.csv"))
colnames(corr_mat) <- coalesce(mappa_indici[colnames(corr_mat)], colnames(corr_mat))
rownames(corr_mat) <- coalesce(mappa_indici[rownames(corr_mat)], rownames(corr_mat))

# ══════════════════════════════════════════════════════════════════════════════
# 6. PER-RING TRAJECTORIES: PCA + K-means clustering PER INDEX, ARI matrix
# ══════════════════════════════════════════════════════════════════════════════
cat("\n══ 6. Per-ring PCA and K-means clustering per index ══\n")
sites_all <- unique(pr$site)
cluster_list <- list(); pca_list <- list(); cluster_list_short <- list()

# k per index, chosen via silhouette-width validation
# (question2_cluster_validation.R): smallest k within the top silhouette
# range among solutions with a non-degenerate minimum cluster size (>=3 of
# 15 sites), avoiding the small-sample artefact where silhouette rewards
# isolating 1-2 outliers into a spurious extra cluster.
#
# k=2 for all six indices: the non-degeneracy-filtered silhouette optimum
# (silhouette validation over k = 2-5 is in old/question2_cluster_validation.R,
# kept for the record). Solutions isolating 1-2
# outlier sites into a spurious extra cluster are rejected as degenerate
# (min cluster size < 3 of 15 sites); k=2 is the smallest k within the top
# silhouette range with a non-degenerate minimum cluster size for every index.
k_by_index <- c(rms=2, Hf=2, Ht=2, SFM=2, zcr=2, aci=2)

for(m in METS){
  m_short <- mappa_indici[m]
  k_m <- k_by_index[m]
  wide <- pr |> group_by(site) |> mutate(v=norm01(.data[[m]])) |>
    select(site,second,v) |> pivot_wider(names_from=second, values_from=v) |>
    tibble::column_to_rownames("site") |> as.matrix()
  wide[is.na(wide)] <- 0
  pc <- prcomp(wide, scale.=FALSE, center=TRUE)
  ve <- summary(pc)$importance[2,]*100
  sc <- pc$x[,1:2]
  set.seed(42)
  km <- kmeans(sc, centers=k_m, nstart=25)
  cl_m <- km$cluster; names(cl_m) <- rownames(wide)
  cluster_list[[m]] <- cl_m
  cluster_list_short[[m_short]] <- cl_m
  pca_list[[m]] <- list(pca=pc, ve=ve, scores=sc)
  cat(sprintf("  %-4s [%-11s] k=%d  PC1=%5.1f%% PC2=%5.1f%%  ", m_short, domain_of[m], k_m, ve[1], ve[2]))
  report_cluster_sizes(cl_m, m_short)
}

cat("\n  Pairwise adjusted Rand index (trajectory SHAPE concordance):\n")
ari_mat <- matrix(NA, length(METS_SHORT), length(METS_SHORT), dimnames=list(METS_SHORT,METS_SHORT))
for(i in seq_along(METS_SHORT)) for(j in seq_along(METS_SHORT)){
  a <- cluster_list_short[[METS_SHORT[i]]][sites_all]; b <- cluster_list_short[[METS_SHORT[j]]][sites_all]
  ari_mat[i,j] <- adj_rand(a,b)
}
print(round(ari_mat,2))
write.csv(ari_mat, file.path(OUT_DIR,"bioacoustic_index_ari_matrix.csv"))
vals <- ari_mat[upper.tri(ari_mat)]
cat(sprintf("\n  Median pairwise ARI = %.3f | %d/%d pairs < 0.20\n", median(vals,na.rm=TRUE), sum(vals<0.20,na.rm=TRUE), length(vals)))

# ══════════════════════════════════════════════════════════════════════════════
# 7. ACOUSTIC vs CLASSICAL clustering
# ══════════════════════════════════════════════════════════════════════════════
cat("\n══ 7. Acoustic clustering vs classical phenological clustering ══\n")
classical_feat <- cl |> select(site, SGS, MAT, SEN, EGS, SGSgpp, MATgpp, SENgpp, EGSgpp,
                               SGSreco, MATreco, SENreco, EGSreco, SGSnee, MATnee, SENnee, EGSnee)
mat_cl <- classical_feat |> select(-site) |> as.matrix()
mat_cl <- apply(mat_cl, 2, function(x){ x[is.na(x)]<-mean(x,na.rm=TRUE); x })
pca_cl <- prcomp(mat_cl, scale.=TRUE, center=TRUE)
set.seed(42)
km_cl <- kmeans(pca_cl$x[,1:2], centers=3, nstart=25)  # k=3: silhouette-validated (0.495, min size=3; see question2_cluster_validation.R)
cl_classical <- km_cl$cluster; names(cl_classical) <- classical_feat$site
report_cluster_sizes(cl_classical, "classical phenology, k-means k=3")

ari_vs_classical <- sapply(METS, function(m) adj_rand(cluster_list[[m]][sites_all], cl_classical[sites_all]))
names(ari_vs_classical) <- METS_SHORT
ari_phase_vs_classical <- adj_rand(cl_phase[phase_wide$site], cl_classical[phase_wide$site])

cat("\n  ARI (per-index trajectory clustering vs classical phenology):\n")
print(round(ari_vs_classical,3))
cat(sprintf("\n  ARI (index x acoustic-phenophase clustering vs classical phenology): %.3f\n", ari_phase_vs_classical))

write.csv(data.frame(index=c(METS_SHORT,"index_x_phenophase"), domain=c(unname(domain_of[METS]),"combined"),
                     ari_vs_classical=c(ari_vs_classical, ari_phase_vs_classical)),
          file.path(OUT_DIR,"bioacoustic_vs_classical_ari.csv"), row.names=FALSE)

# ══════════════════════════════════════════════════════════════════════════════
# 8. TRAJECTORY DATA PREP + CLUSTER CHARACTERISATION (feeds Figure 5)
# ══════════════════════════════════════════════════════════════════════════════
cat("\n══ 8. Trajectory data prep ══\n")
traj_long <- lapply(METS, function(m){
  cl_m <- cluster_list[[m]]
  pr |> filter(!is.na(phase)) |> group_by(site) |> mutate(v=norm01(.data[[m]])) |> ungroup() |>
    mutate(cluster=factor(cl_m[site]), metric=mappa_indici[m]) |>
    select(site, second, doy_approx, metric, v, cluster)
}) |> bind_rows()

traj_agg <- traj_long |> group_by(metric, cluster, second) |>
  summarise(doy=median(doy_approx), mu=median(v,na.rm=TRUE),
            lo=quantile(v,.4,na.rm=TRUE), hi=quantile(v,.6,na.rm=TRUE), .groups="drop") |>
  mutate(metric=factor(metric, levels=METS_SHORT))

# Cluster characterisation: peak day-of-year, summer-plateau height, trough
# day/value (indices where the two clusters differ in dip depth/timing
# rather than peak timing, e.g. NDSI), and SD of the trajectory (indices
# where clusters differ mainly in volatility, e.g. BI). Not every index
# separates its two clusters along the same axis — informs the manual
# labelling in Section 9.
cluster_char <- traj_agg |> group_by(metric,cluster) |>
  summarise(peak_doy=doy[which.max(mu)],
            summer_plateau=mean(mu[doy>=152 & doy<=244], na.rm=TRUE),
            trough_doy=doy[which.min(mu)],
            trough_val=min(mu, na.rm=TRUE),
            traj_sd=sd(mu, na.rm=TRUE), .groups="drop") |>
  left_join(traj_long |> distinct(metric,site,cluster) |> group_by(metric,cluster) |>
              summarise(n_sites=n(), sites=paste(sort(site),collapse=", "), .groups="drop"),
            by=c("metric","cluster")) |>
  # cluster arrives as a FACTOR (inherited from traj_long's factor(cl_m[site]));
  # coerced to integer once here so every downstream join/comparison
  # (Section 9's labels, the inplot_legend cluster==1/2 checks, Section 10's
  # join against cluster_list's as.integer() values) has a consistent type.
  mutate(cluster = as.integer(as.character(cluster)))
write.csv(cluster_char, file.path(OUT_DIR,"bioacoustic_cluster_characterisation.csv"), row.names=FALSE)
cat("  Per-index cluster characterisation (peak/trough DOY, summer-plateau, SD, membership):\n")
print(as.data.frame(cluster_char |> mutate(across(c(peak_doy,summer_plateau,trough_doy,trough_val,traj_sd), ~round(.x,2)))), row.names=FALSE)
cat("  \u2713 bioacoustic_cluster_characterisation.csv\n")

# ══════════════════════════════════════════════════════════════════════════════
# 9. MANUAL CLUSTER LABELS + DISPLAY-COLOUR SWAP
#
# Naming the two clusters per index is a judgement call (which axis — timing,
# dip depth, volatility, shape — best characterises the contrast for THAT
# index), so it is done by hand: EDIT THE `label` COLUMN in `manual_labels`
# below directly, using cluster_char above and Figure 5 itself as reference.
#
# `colour` here is the RAW cluster-1/2 colour (pal_cl_traj); a SEPARATE
# display-only swap is applied afterward (`cluster_disp`) for indices in
# `swap_colour_for`, so that colour consistently represents the same TYPE of
# behaviour across panels where that comparison makes sense (e.g. "early"
# behaviour = same colour for RMS and SFM), without touching the underlying
# cluster identity, labels, or any statistic — only which of the two fixed
# colours gets drawn. `cluster_disp` is computed for BOTH traj_agg (lines)
# and inplot_legend (labels, built further below) — using the swap on only
# one of the two layers is what silently broke it in an earlier version.
# ══════════════════════════════════════════════════════════════════════════════
cat("\n══ 9. Cluster labels (manual) + display-colour swap ══\n")

pal_cl_traj <- c("1"="slateblue4", "2"="tomato3")

# EDIT THIS TABLE. One row per index x cluster (12 rows).
# Labels below correspond to the k-means cluster NUMBERS produced with
# set.seed(42) (Section 6) and match bioacoustic_cluster_membership_grid.csv.
# If a future run flips a cluster's number (label-switching), just swap the
# two labels for that index here — statistics and membership are unaffected.
manual_labels <- data.frame(
  metric  = rep(c("RMS","Hf","Ht","SFM","ZCR","ACI"), each = 2),
  cluster = rep(c(1,2), times = 6),
  label   = c(
    "late risers",     "early risers",    # RMS : c1 = 11 later sites, c2 = 4 warm early sites
    "higher values",   "lower values",    # Hf  : c1 = 5 high-entropy sites, c2 = 10
    "volatile",        "seasonal",        # Ht  : c1 = 3 volatile sites, c2 = 12
    "late risers",     "early risers",    # SFM : c1 = 10 later sites, c2 = 5 early sites
    "low spring",      "high spring",     # ZCR : c1 = 10 low-spring sites, c2 = 5 high-spring
    "volatile",        "seasonal"         # ACI : c1 = 3 volatile sites, c2 = 12
  ),
  stringsAsFactors = FALSE
)

cluster_char_labelled <- cluster_char |>
  left_join(manual_labels, by=c("metric","cluster")) |>
  left_join(tibble(metric=METS_SHORT, domain=short_to_domain[METS_SHORT]), by="metric") |>
  mutate(colour = pal_cl_traj[as.character(cluster)]) |>
  select(domain, metric, cluster, colour, label, n_sites, peak_doy, summer_plateau, trough_doy, trough_val, traj_sd, sites) |>
  arrange(match(metric, metric_by_domain), cluster)

print(as.data.frame(cluster_char_labelled |> select(-sites) |>
                      mutate(across(c(peak_doy,summer_plateau,trough_doy,trough_val,traj_sd), ~round(.x,2)))), row.names=FALSE)
write.csv(cluster_char_labelled, file.path(OUT_DIR,"table_cluster_labels.csv"), row.names=FALSE)
cat("  \u2713 table_cluster_labels.csv (manually labelled cluster contrasts + colour)\n")

# DISPLAY-ONLY colour swap. EDIT this list after inspecting Figure 5.
# With the current labels, RMS and SFM already share the same colour for
# "early risers" (cluster 2 -> tomato3), so no swap is needed. Add an index
# name here if, after inspecting Figure 5, you want to flip its two colours.
swap_colour_for <- character(0)

traj_agg <- traj_agg |>
  mutate(cluster_disp = factor(ifelse(as.character(metric) %in% swap_colour_for,
                                      3L - as.integer(as.character(cluster)),
                                      as.integer(as.character(cluster)))))

# ══════════════════════════════════════════════════════════════════════════════
# 10. SITE x INDEX MEMBERSHIP TABLE — descriptive labels, not bare cluster
# numbers. Reader-facing companion to Figure 5: the figure shows the six
# SHAPES, this table shows which shape each site falls into, per index.
# ══════════════════════════════════════════════════════════════════════════════
cat("\n══ 10. Site x index cluster membership (labelled) ══\n")

site_cluster_table <- bind_rows(lapply(METS, function(m){
  m_short <- mappa_indici[m]
  data.frame(site=names(cluster_list[[m]]), metric=m_short, cluster=as.integer(cluster_list[[m]]))
})) |>
  left_join(cluster_char_labelled |> select(metric,cluster,label), by=c("metric","cluster")) |>
  select(site, metric, label) |>
  pivot_wider(names_from=metric, values_from=label) |>
  select(site, all_of(metric_by_domain)) |>
  arrange(site)

print(as.data.frame(site_cluster_table), row.names=FALSE)
write.csv(site_cluster_table, file.path(OUT_DIR,"table_site_cluster_membership.csv"), row.names=FALSE)
cat("  \u2713 table_site_cluster_membership.csv (site x index, labelled)\n")

# ══════════════════════════════════════════════════════════════════════════════
# 11. IN-PLOT LEGEND DATA (colour+definition, per panel, custom position)
# ══════════════════════════════════════════════════════════════════════════════
cat("\n══ 11. Building in-plot legend for Figure 5 ══\n")

# Custom per-panel label position — the six trajectories occupy very
# different regions of [0,1] (e.g. NDSI sits near its ceiling almost
# everywhere except its dip), so a single fixed corner does not work for
# all six. EDIT x1/y1/x2/y2 per index directly.
label_pos <- data.frame(
  metric = c("RMS","Hf","Ht","SFM","ZCR","ACI"),
  x1 = rep(8, 6),  y1 = rep(1.3, 6),   # cluster 1 label (x,y) — top-left
  x2 = rep(8, 6),  y2 = rep(1.1, 6)    # cluster 2 label (x,y), stacked below
)

inplot_legend <- cluster_char_labelled |>
  left_join(label_pos, by="metric") |>
  mutate(x = ifelse(cluster==1, x1, x2),
         y = ifelse(cluster==1, y1, y2),
         # Same display-colour swap as traj_agg (Section 9) — MUST be
         # applied to both layers or the label colour and line colour go
         # out of sync for swapped indices (this is what broke previously).
         cluster_disp = factor(ifelse(metric %in% swap_colour_for, 3L - cluster, cluster)),
         # Force the SAME factor (identical levels/order) as traj_agg$metric.
         # facet_wrap combines the facetting variable across every layer's
         # data; if the two layers encode "metric" inconsistently (factor vs
         # character, or differently-ordered factor), ggplot2 can fall back
         # to alphabetical order when reconciling the union — the exact
         # ordering bug chased over several iterations. ALWAYS use
         # factor(metric, levels=metric_by_domain) with EXPLICIT levels, not
         # bare as.factor(x), which sorts alphabetically by default whenever
         # x is not already an identically-ordered factor.
         metric = factor(metric, levels = metric_by_domain))

# ══════════════════════════════════════════════════════════════════════════════
# 12. FIGURE 5 — seasonal trajectories, in-plot colour+definition legend,
# rows = acoustic domain (Amplitude / Spectral / Complexity)
# ══════════════════════════════════════════════════════════════════════════════
cat("\n══ 12. Figure 5 (seasonal trajectories) ══\n")

strip_lab_vec <- setNames(
  paste0(short_to_domain[metric_by_domain], ": ", metric_by_domain),
  metric_by_domain)

month_starts <- c(1,32,60,91,121,152,182,213,244,274,305,335)
month_labels <- c("J","F","M","A","M","J","J","A","S","O","N","D")
traj_agg$metric <- factor(traj_agg$metric, levels = metric_by_domain)
panelC <- ggplot(traj_agg, aes(doy, mu, colour=cluster_disp, fill=cluster_disp)) +
  geom_ribbon(aes(ymin=lo,ymax=hi), alpha=.2, colour=NA) +
  geom_line(linewidth=.8) +
  geom_label(data=inplot_legend, aes(x=x, y=y, label=label, colour=cluster_disp),
             inherit.aes=FALSE, fill="white", label.size=0.3, size=5,
             fontface="plain", hjust=0, vjust=1, label.padding=unit(0.15,"lines"),
             show.legend=FALSE) +
  scale_colour_manual(values=pal_cl_traj, guide="none") +
  scale_fill_manual(values=pal_cl_traj, guide="none") +
  scale_x_continuous(breaks=month_starts, labels=month_labels) +
  scale_y_continuous(breaks=seq(0,1,.25)) +
  lemon::facet_rep_wrap(~metric, scales="fixed", ncol=3, labeller=as_labeller(strip_lab_vec),
                        repeat.tick.labels = TRUE) +
  labs(y="Normalised index value", x=NULL) +
  theme_classic(base_size=12) +
  theme(panel.grid.minor=element_blank(),
        strip.text=element_text(size=13.5),
        axis.title = element_text(size=13),
        strip.background=element_rect(fill="white"),
        axis.text = element_text(size=12.5))
panelC
ggsave(file.path(OUT_DIR,"figure5_bioacoustic_trajectories.png"), panelC, 
       width=11, height=5.5, dpi=250, bg="white")
cat("  \u2713 figure5_bioacoustic_trajectories.png\n")

# ══════════════════════════════════════════════════════════════════════════════
# 17. SITE-LEVEL CLUSTER MEMBERSHIP GRID (supplementary CSV used by the
#
# spectrogram cross-checks Q3b/Q3c). One row per site: the classical
# phenology cluster plus each per-index acoustic cluster.
# ══════════════════════════════════════════════════════════════════════════════
cat("\n== 17. Site-level cluster membership grid (supplementary) ==\n")

membership <- data.frame(site=names(cl_classical), Classical=as.integer(cl_classical))
for(m in METS){
  m_short <- mappa_indici[m]
  membership[[m_short]] <- as.integer(cluster_list[[m]][membership$site])
}
write.csv(membership, file.path(OUT_DIR,"bioacoustic_cluster_membership_grid.csv"), row.names=FALSE)
cat("  \u2713 bioacoustic_cluster_membership_grid.csv (full site-level detail, supplementary only)\n")


# ══════════════════════════════════════════════════════════════════════════════
# 18. FIGURE — cross-index shape concordance (adjusted Rand index matrix).
# Single panel: how similarly each pair of indices groups the 15 sites (from the
# per-index trajectory clusterings, Figure 5). Near-zero off-diagonal values =
# the six indices span nearly independent dimensions. (The former magnitude /
# Spearman panel on site totals and the per-index redundancy panel are dropped;
# redundancy with classical phenology is now summarised by a single ARI in
# Section 19.)
# ══════════════════════════════════════════════════════════════════════════════
cat("\n== 18. Figure: cross-index shape concordance (ARI matrix) ==\n")
idx_ord <- c("RMS","SFM","ACI","Hf","ZCR","Ht")

Mari <- as.matrix(ari_mat)[idx_ord, idx_ord]
d <- expand.grid(i = idx_ord, j = idx_ord, stringsAsFactors = FALSE)
d$val <- as.vector(Mari)
d$i <- factor(d$i, levels = rev(idx_ord)); d$j <- factor(d$j, levels = idx_ord)
med_abs <- median(abs(ari_mat[upper.tri(ari_mat)]), na.rm = TRUE)

p_ari <- ggplot(d, aes(j, i, fill = val)) +
  geom_tile(colour = "white", linewidth = 1.2) +
  geom_text(aes(label = sprintf("%.2f", val)), size = 3.4) +
  scale_fill_gradient2(low = "#2c7fb8", mid = "white", high = "#d7301f",
                       midpoint = 0, limits = c(-0.2, 1), name = "ARI") +
  coord_equal() +
  labs(title = "Cross-index concordance of site clusterings (adjusted Rand index)",
       subtitle = sprintf("median |off-diagonal ARI| = %.2f  —  near-orthogonal dimensions", med_abs),
       x = NULL, y = NULL) +
  theme_minimal(base_size = 12) +
  theme(panel.grid = element_blank(), axis.text = element_text(face = "bold"),
        plot.subtitle = element_text(size = 10, colour = "grey30"))
ggsave(file.path(OUT_DIR, "figure_index_concordance.png"), p_ari,
       width = 6.4, height = 5.6, dpi = 250, bg = "white")
cat(sprintf("  figure_index_concordance.png saved (ARI matrix; median |ARI| = %.2f)\n", med_abs))

# ══════════════════════════════════════════════════════════════════════════════
# 19. SYNTHESIS — MCA of the categorical acoustic typology (ordination), plus
# hierarchical clustering of the sites on the TYPOLOGY DISTANCE (1 - proportion
# of the six labels two sites share; Ward.D2, k = 4). This label-sharing
# clustering — NOT clustering in MCA space — defines the four site groups; the
# MCA is the ordination in which they are displayed. Main-text figures:
#   figure_mca_dendrogram.png  — hierarchical structure (dendrogram, k = 4)
#   figure6_mca_biplot.png     — MCA biplot, sites coloured by the same 4 groups
# The characterisation is compared to classical phenology with a SINGLE ARI
# between the four site groups and the classical phenological clustering (k = 3).
# ══════════════════════════════════════════════════════════════════════════════
cat("\n== 19. MCA ordination + typology-distance clustering (Ward.D2, k=4) ==\n")
typ_df <- site_cluster_table |> select(all_of(metric_by_domain)) |>
  mutate(across(everything(), as.factor)) |> as.data.frame()
rownames(typ_df) <- site_cluster_table$site

res_mca <- MCA(typ_df, graph = FALSE)
eig_mca <- get_eigenvalue(res_mca)
cat(sprintf("  MCA: Dim1=%.1f%%  Dim2=%.1f%%\n", eig_mca[1, 2], eig_mca[2, 2]))

# site groups from the categorical acoustic typology (proportion of the six
# index labels shared between two sites); this matches the MCA biplot grouping.
labmat <- as.matrix(site_cluster_table[, metric_by_domain]); rownames(labmat) <- site_cluster_table$site
ns_ <- nrow(labmat); simmat <- matrix(0, ns_, ns_, dimnames = list(rownames(labmat), rownames(labmat)))
for (i in 1:ns_) for (j in 1:ns_) simmat[i, j] <- mean(labmat[i, ] == labmat[j, ])
hc_mca     <- hclust(as.dist(1 - simmat), method = "ward.D2")
mca_groups <- cutree(hc_mca, k = 4)
write.csv(data.frame(site = names(mca_groups), group = mca_groups),
          file.path(OUT_DIR, "site_mca_groups.csv"), row.names = FALSE)

pal4 <- c("#5E4FA2", "#66A61E", "#E6AB02", "#E7298A")
grp_by_leaf <- unique(mca_groups[hc_mca$order])
grp_col <- setNames(pal4[seq_along(grp_by_leaf)], as.character(grp_by_leaf))

# --- dendrogram (dendextend if available, else base + rect.hclust) ---
png(file.path(OUT_DIR, "figure_mca_dendrogram.png"), width = 1800, height = 800, res = 240)
if(requireNamespace("dendextend", quietly = TRUE)){
  suppressMessages(library(dendextend))
  dend <- as.dendrogram(hc_mca)
  leaf_cl <- mca_groups[labels(dend)]; uniq_cl <- unique(leaf_cl)
  dend <- color_branches(dend, clusters = match(leaf_cl, uniq_cl),
                         col = unname(grp_col[as.character(uniq_cl)]))
  dend <- set(dend, "labels_col",
              value = unname(grp_col[as.character(mca_groups[labels(dend)])]))
  dend <- set(dend, "labels_cex", 0.95)
  dend <- set(dend, "branches_lwd", 2.2)
  par(mar = c(7, 4, 3, 1))
  plot(dend, ylab = "Distance (1 - proportion matching)",
       main = "Acoustic typology of sites - hierarchical structure (k = 4)")
} else {
  par(mar = c(7, 4, 3, 1))
  plot(hc_mca, xlab = "", sub = "", ylab = "Typology distance (1 - proportion matching)",
       main = "Acoustic typology of sites - hierarchical structure (k = 4)")
  rect.hclust(hc_mca, k = 4, border = unname(grp_col[as.character(grp_by_leaf)]))
}
dev.off()
cat("  figure_mca_dendrogram.png saved\n")

# --- MCA biplot, recoloured by the typology-distance k=4 groups ---
ind_mca <- as.data.frame(res_mca$ind$coord[, 1:2]); colnames(ind_mca) <- c("Dim1", "Dim2")
ind_mca$site  <- rownames(ind_mca)
ind_mca$group <- factor(mca_groups[ind_mca$site])
var_mca <- as.data.frame(res_mca$var$coord[, 1:2]); colnames(var_mca) <- c("Dim1", "Dim2")
var_mca$index  <- rep(metric_by_domain, times = sapply(typ_df, nlevels))
var_mca$level  <- unlist(lapply(typ_df, levels), use.names = FALSE)
var_mca$domain <- short_to_domain[var_mca$index]
var_mca$lab    <- paste0(var_mca$index, ": ", var_mca$level)
glv <- levels(ind_mca$group)
# colore delle label di categoria = lato del clustering (come in Figure 7):
# tomato   = Early risers / Seasonal / Lower values / High spring
# slateblue = Late risers / Volatile / Higher values / Low spring
red_lvl <- c("early risers", "seasonal", "lower values", "high spring")
var_mca$clus <- ifelse(var_mca$level %in% red_lvl, "tomato", "slateblue")


p_mca <- ggplot() +
  geom_hline(yintercept = 0, colour = "grey85") + geom_vline(xintercept = 0, colour = "grey85") +
  #geom_point(data = var_mca, aes(Dim1, Dim2, shape = domain), size = 3) +
  ggrepel::geom_text_repel(data = var_mca, aes(Dim1, Dim2, label = lab,colour = clus),
                           fontface = "italic", size = 5, seed = 7, max.overlaps = Inf,
                           box.padding = 0, show.legend = FALSE) +
  geom_point(data = ind_mca, aes(Dim1, Dim2, fill = group), shape = 21, size = 5,
             colour = "black", stroke = 0.5) +
  ggrepel::geom_text_repel(data = ind_mca, aes(Dim1, Dim2, label = site),
                           fontface = "bold", size = 5.5, seed = 1, max.overlaps = Inf,
                           box.padding = .5) +
  scale_colour_identity() +
  scale_shape_manual(values=c(2,3))+
  scale_fill_manual(values = setNames(unname(grp_col[glv]), glv), name = "Site group (k=4)") +
  labs(x = sprintf("Dimension 1 (%.1f%%)", eig_mca[1, 2]),
       y = sprintf("Dimension 2 (%.1f%%)", eig_mca[2, 2])) +
  theme_classic(base_size = 12) +
  theme(legend.position = "top", 
        panel.grid.minor = element_blank(),
        axis.text = element_text(size=12),
        axis.title = element_text(size=15),
        legend.text = element_text(size=15),
        legend.title = element_text(size=15))
  
ggsave(file.path(OUT_DIR, "figure6_mca_biplot.png"), p_mca, width = 9, height = 8, dpi = 250, bg = "white")
cat("  figure6_mca_biplot.png saved (recoloured by typology-distance k=4 groups)\n")

# --- single ARI: MCA site groups (k=4) vs classical phenology clustering (k=3) ---
ari_mca_classical <- adj_rand(mca_groups[sites_all], cl_classical[sites_all])
cat(sprintf("\n  ARI  (MCA site groups k=4  vs  classical phenology k=3) = %.3f\n", ari_mca_classical))
write.csv(data.frame(comparison = "MCA_site_groups_vs_classical_phenology",
                     ari = round(ari_mca_classical, 3)),
          file.path(OUT_DIR, "mca_vs_classical_ari.csv"), row.names = FALSE)

cat("\n  Site groups (typology distance, k = 4):\n")
for(g in sort(unique(mca_groups)))
  cat(sprintf("    Group %d: %s\n", g, paste(sort(names(mca_groups[mca_groups == g])), collapse = ", ")))
cat("\n✓ Q3_site_characterisation complete\n")

