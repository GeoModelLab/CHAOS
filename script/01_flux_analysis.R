# ══════════════════════════════════════════════════════════════════════════════
# CHAOS PIPELINE — Script 01: EVI phenology vs NEE phenology  [L1 baseline]
#
# Core question: does the carbon-uptake season (NEE) align with the vegetation
# season (EVI)? If not, how large is the gap, and does it vary across sites?
#
# This is the L1 baseline. The EVI–NEE offset (timing, length, phase) is the
# signal that the subsequent layers (L2 sonification, L3 dendro) will attempt
# to re-express through different representational lenses.
#
# Key outputs:
#   metriche_classiche.csv     — site-level EVI + NEE phenology + flux totals
#   NEE_EVI_SEASON plot        — NEE season mapped onto normalised EVI season
#   L1 PCA biplot              — site ordination in the EVI-NEE phenological space
# ══════════════════════════════════════════════════════════════════════════════

library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)
library(ggrepel)
library(here)
library(phenofit)

# ── CONFIGURATION ──────────────────────────────────────────────────────────────
OUT_DIR <- here("output")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

MOL_TO_GC    <- 3600 * 12e-6   # μmol CO2 m-2 s-1 x 1h -> gC m-2
GPP_DAYLIGHT <- 0.1             # μmol CO2 m-2 s-1, minimum GPP for daylight hours

MONTH_LABELS <- c("Jan","Feb","Mar","Apr","May","Jun",
                  "Jul","Aug","Sep","Oct","Nov","Dec")
MONTH_DOY    <- c(1, 32, 60, 91, 121, 152, 182, 213, 244, 274, 305, 335)

# ══════════════════════════════════════════════════════════════════════════════
# 1. DATA LOADING
# ══════════════════════════════════════════════════════════════════════════════
cat("══ DATA LOADING ══\n")

files <- list.files(here("data", "fluxes"), pattern = "\\.csv$", full.names = TRUE)
sites <- tools::file_path_sans_ext(basename(files))

wav_sites <- tools::file_path_sans_ext(
  basename(list.files(here("data", "wav"), pattern = "\\.wav$")))
if (length(wav_sites) > 0) {
  files <- files[sites %in% wav_sites]
  sites <- sites[sites %in% wav_sites]
}

#select relevant columns
df_raw <- lapply(files, function(f) {
  d <- read.csv(f, stringsAsFactors = FALSE)
  names(d) <- tolower(names(d))
  if ("pixel" %in% names(d) && !"site" %in% names(d))
    d <- rename(d, site = pixel)
  if (!"site" %in% names(d))
    d$site <- tools::file_path_sans_ext(basename(f))
  d %>% mutate(
    site    = as.character(site),
    doy     = as.integer(doy),
    hour    = as.integer(hour),
    gpp     = as.numeric(gpp_mean),
    reco    = as.numeric(reco_mean),
    nee     = as.numeric(nee_mean),
    evi     = as.numeric(evi_mean),
    evi_cv  = as.numeric(evi_cv),
    n_years = as.integer(n_anni)
  ) %>%
    dplyr::select(site, doy, hour, gpp, reco, nee, evi, evi_cv, n_years)
}) %>% bind_rows()

cat(sprintf("Rows: %d | Sites: %d | DOY range: %d-%d\n\n",
            as.integer(nrow(df_raw)), as.integer(n_distinct(df_raw$site)),
            as.integer(min(df_raw$doy)), as.integer(max(df_raw$doy))))

# ══════════════════════════════════════════════════════════════════════════════
# 2. DAILY AGGREGATION
# ══════════════════════════════════════════════════════════════════════════════
cat("══ DAILY AGGREGATION ══\n")

df_daily <- df_raw %>%
  group_by(site, doy) %>%
  summarise(
    GPPmean  = mean(gpp,  na.rm = TRUE),
    RECOmean = mean(reco, na.rm = TRUE),
    NEEmean  = mean(nee,  na.rm = TRUE),
    GPP    = sum(gpp,  na.rm = TRUE) * MOL_TO_GC,
    RECO   = sum(reco, na.rm = TRUE) * MOL_TO_GC,
    NEE    = sum(nee,  na.rm = TRUE) * MOL_TO_GC,
    EVImean         = first(evi[!is.na(evi)]),
    EVIcv         = first(evi_cv[!is.na(evi_cv)]),
    n_years         = first(n_years),
    .groups = "drop"
  )

cat(sprintf("Daily data: %d rows | Sites: %d\n\n",
            nrow(df_daily), n_distinct(df_daily$site)))

# ══════════════════════════════════════════════════════════════════════════════
# 3. PHENOFIT LOOP: EVI -> Greenup/Maturity/Senescence/Dormancy
#    + period flux metrics + annual totals + diurnal CV
# ══════════════════════════════════════════════════════════════════════════════
cat("══ PHENOFIT + FLUX METRICS (per site) ══\n")

wFUN <- "wSELF"   # weight function (wTSM, wBisquare, wChen, wSELF)
rFUN <- "smooth_wSG"

results_list <- list()


for (s in unique(df_daily$site)) {

  #s<-'JP-Api'
  thisSite <- df_daily |> filter(site == s)

  
  # ── Prepare EVI input for phenofit ────────────────────────────────────────
  dnew <- thisSite |>
    filter(!is.na(EVImean)) |>
    mutate(t       = as.Date("2000/12/31") + doy,
           w       = 1,
           QC_flag = "good") |>
    rename(y = EVImean)

  # ── phenofit pipeline ─────────────────────────────────────────────────────
  INPUT <- tryCatch(
    check_input(dnew$t, dnew$y, dnew$w, dnew$QC_flag,
                46, FALSE,
                maxgap = 46/4, alpha = 0.02, wmin = 0.2),
    error = function(e) NULL)

  brks2 <- if (!is.null(INPUT))
    tryCatch(
      season_mov(INPUT,
                 list(rFUN = rFUN, wFUN = wFUN,
                      maxExtendMonth = 6, r_min = 0.02)),
      error = function(e) NULL)
  else NULL

  fit <- if (!is.null(brks2))
    tryCatch(
      curvefits(INPUT, brks2,
                options = list(
                  methods        = c("AG", "Zhang", "Beck", "Elmore"),
                  wFUN           = wFUN,
                  maxExtendMonth = 12,minExtendMonth = 1,
                  minPercValid   = 0.2
                )),
      error = function(e) NULL)
  else NULL

  # ── Extract phenology: Elmore inflection points ───────────────────────────
  l_pheno <- if (!is.null(fit))
    tryCatch(get_pheno(fit, IsPlot = FALSE), error = function(e) NULL)
  else NULL

  pheno_df <- if (!is.null(l_pheno) && !is.null(l_pheno$doy$Beck))
    l_pheno$doy$Beck
  else NULL

  # mean across seasons if multiple rows (multi-year fits)
  SGS    <- if (!is.null(pheno_df) && "Greenup"    %in% names(pheno_df))
    mean(pheno_df$Greenup,    na.rm = TRUE) else NA_real_
  MAT   <- if (!is.null(pheno_df) && "Maturity"   %in% names(pheno_df))
    mean(pheno_df$Maturity,   na.rm = TRUE) else NA_real_
  SEN <- if (!is.null(pheno_df) && "Senescence" %in% names(pheno_df))
    mean(pheno_df$Senescence, na.rm = TRUE) else NA_real_
  EGS   <- if (!is.null(pheno_df) && "Dormancy"   %in% names(pheno_df))
    mean(pheno_df$Dormancy,   na.rm = TRUE) else NA_real_

  cat(sprintf(
    "  %-12s  Greenup=%4.0f  Maturity=%4.0f  Senescence=%4.0f  Dormancy=%4.0f\n",
    s,
    ifelse(is.na(SGS),    -999, SGS),
    ifelse(is.na(MAT),   -999, MAT),
    ifelse(is.na(SEN), -999, SEN),
    ifelse(is.na(EGS),   -999, EGS)))

  # ── phenofit on FLUX time series (GPP, RECO) ─────────────────────────────
  # Helper: run the full phenofit pipeline on a normalized daily series
  
 
  run_flux_phenofit <- function(vals, doys) {
    rng <- range(vals, na.rm = TRUE)
    if (diff(rng) < 1e-6) return(list(Greenup=NA, Maturity=NA, Senescence=NA, Dormancy=NA))
    y_norm <- (vals - rng[1]) / diff(rng)
    df_in  <- data.frame(
      t       = as.Date("2000/12/31") + doys,
      y       = y_norm,
      w       = 1,
      QC_flag = "good"
    )
    inp <- tryCatch(
      check_input(df_in$t, df_in$y, df_in$w, df_in$QC_flag,
                  365L, FALSE, maxgap = 30L, alpha = 0.02, wmin = 0.2),
      error = function(e) NULL)
    if (is.null(inp)) return(list(Greenup=NA, Maturity=NA, Senescence=NA, Dormancy=NA))
    # Try progressively lower r_min thresholds for sites with gradual/complex GPP curves
    brk <- NULL
    for (rmin in c(0.05, 0.02, 0.01)) {
      brk <- tryCatch(
        season_mov(inp, list(rFUN=rFUN, wFUN=wFUN,
                             maxExtendMonth=12, r_min=rmin)),
        error = function(e) NULL)
      if (!is.null(brk)) break
    }
    if (is.null(brk)) return(list(Greenup=NA, Maturity=NA, Senescence=NA, Dormancy=NA))
    ft  <- tryCatch(
      curvefits(inp, brk,
                options = list(methods=c("AG", "Zhang", "Beck", "Elmore"), 
                               wFUN=wFUN,
                               maxExtendMonth=12, minExtendMonth=1, 
                               minPercValid=0.1)),
      error = function(e) NULL)
    if (is.null(ft)) return(list(Greenup=NA, Maturity=NA, Senescence=NA, Dormancy=NA))
    lp <- tryCatch(get_pheno(ft, IsPlot=FALSE), error=function(e) NULL)
    pd <- if (!is.null(lp) && !is.null(lp$doy$Beck)) lp$doy$Beck else NULL
    extract <- function(nm) if (!is.null(pd) && nm %in% names(pd))
      mean(pd[[nm]], na.rm=TRUE) else NA_real_
    list(SGS    = extract("Greenup"),
         MAT   = extract("Maturity"),
         SEN = extract("Senescence"),
         EGS   = extract("Dormancy"))
  }

  d_for_flux <- thisSite |> arrange(doy)

  # Normalize NEE per site BEFORE phenofit:
  #   1. flip sign  →  uptake = positive, emission = negative
  #   2. shift + scale to [0, 1]  (min=emission peak, max=uptake peak)
  # Without this step NEE is biphasic and phenofit cannot find a clean unimodal season.
  nee_raw_vals <- -d_for_flux$NEE          # flip: uptake positive
  nee_rng      <- range(nee_raw_vals, na.rm = TRUE)
  nee_norm     <- if (diff(nee_rng) > 1e-9)
    (nee_raw_vals - nee_rng[1]) / diff(nee_rng)     # [0,1] per site
  else
    rep(0, length(nee_raw_vals))
  ph_nee <- run_flux_phenofit(nee_norm, d_for_flux$doy)
 
  cat(sprintf(
    "  %-12s  GPP-Greenup=%4.0f  GPP-Maturity=%4.0f  GPP-Senescence=%4.0f  GPP-Dormancy=%4.0f\n",
    s,
    ifelse(is.na(ph_nee$Greenup),    -999, ph_nee$Greenup),
    ifelse(is.na(ph_nee$Maturity),   -999, ph_nee$Maturity),
    ifelse(is.na(ph_nee$Senescence), -999, ph_nee$Senescence),
    ifelse(is.na(ph_nee$Dormancy),   -999, ph_nee$Dormancy)))

  # ── Period masks on daily data ─────────────────────────────────────────────
  d    <- thisSite |> arrange(doy)
  dv   <- d$doy
  gv   <- d$GPPmean
  rv   <- d$RECOmean
  # NEE normalised to [0,1]: flip sign so carbon uptake = 1, emission = 0,
  # then shift+scale to [0,1] (mirrors the normalisation inside run_flux_phenofit).
  # Raw annual total is kept separately as nee_annual (gC m-2 yr-1).
  nv_raw  <- d$NEEmean
  nv_flip <- -nv_raw                          # uptake positive, emission negative
  nv_rng  <- range(nv_flip, na.rm = TRUE)
  nv      <- if (diff(nv_rng) > 1e-9)
    (nv_flip - nv_rng[1]) / diff(nv_rng)      # [0,1]: dormancy ~ 0, plateau ~ 1
  else
    nv_flip - nv_rng[1]                        # flat series: all zeros


  gu <- SGS
  ma <- MAT
  se <- SEN
  do <- EGS

  mask_dorm  <- dv <  gu | dv >  do
  mask_grow  <- dv >= gu & dv <= ma
  mask_plate <- dv >  ma & dv <= se
  mask_decl  <- dv >  se & dv <= do

  mn <- function(x, m) { v <- x[m & is.finite(x)]; if (length(v)==0) NA_real_ else mean(v) }
  sm <- function(x, m) { v <- x[m & is.finite(x)]; if (length(v)==0) NA_real_ else sum(v) }
  rt <- function(g_mask, r_mask) {
    g <- sm(gv, g_mask); r <- sm(rv, r_mask)
    if (is.na(g) || is.na(r) || r <= 0) NA_real_ else g / r
  }

  # ── Annual totals (gC m-2 yr-1) ───────────────────────────────────────────
  gpp_annual  <- sum(d$GPP,  na.rm = TRUE)
  reco_annual <- sum(d$RECO, na.rm = TRUE)
  nee_annual  <- sum(d$NEE,  na.rm = TRUE)
  
  # ── Diurnal CV from hourly data ───────────────────────────────────────────
  hourly_s <- df_raw |> filter(site == s)
  cv_daily <- hourly_s |>
    filter(gpp >= GPP_DAYLIGHT) |>
    group_by(doy) |>
    summarise(
      gpp_cv  = sd(gpp,  na.rm = TRUE) / max(mean(gpp,  na.rm = TRUE), 1e-6),
      reco_cv = sd(reco, na.rm = TRUE) / max(mean(reco, na.rm = TRUE), 1e-6),
      n_hrs   = n(),
      .groups = "drop"
    ) |>
    filter(n_hrs >= 4)

  gpp_cv_ann  <- mean(cv_daily$gpp_cv,  na.rm = TRUE)
  reco_cv_ann <- mean(cv_daily$reco_cv, na.rm = TRUE)

  # ── Assemble result row ───────────────────────────────────────────────────
  results_list[[s]] <- data.frame(
    site               = s,
    # Phenological timing (DOY)
    SGS            = SGS,
    MAT           = MAT,
    SEN         = SEN,
    EGS           = EGS,
    # ── Flux-derived phenological dates (phenofit on GPP/RECO daily series) ──
    SGSnee        = ph_nee$SGS,
    MATnee       = ph_nee$MAT,
    SENnee     = ph_nee$SEN,
    EGSnee       = ph_nee$EGS,
    LOSevi = EGS - SGS,
    GROevi = MAT-ph_nee$SGS,
    GRDevi = SEN-ph_nee$MAT,
    DECevi = EGS - ph_nee$SEN,
    LOSnee = ph_nee$EGS-ph_nee$SGS,
    GROnee = ph_nee$MAT-ph_nee$SGS,
    GRDnee = ph_nee$SEN-ph_nee$MAT,
    DECnee = ph_nee$EGS - ph_nee$SEN,
    NEE_EVI_SEASON = ((ph_nee$EGS-ph_nee$SGS)-(EGS - SGS))/(EGS - SGS)*100,
    SGSnee_SEASONevi = (ph_nee$SGS-SGS)/(EGS - SGS)*100,
    MATnee_SEASONevi = (ph_nee$MAT-SGS)/(EGS - SGS)*100,
    SENnee_SEASONevi = (ph_nee$SEN-SGS)/(EGS - SGS)*100,
    EGSnee_SEASONevi = (ph_nee$EGS-SGS)/(EGS - SGS)*100,
    # Mean NEE per period
    NEEdor       = -mn(nv, mask_dorm),
    NEEgro         = -mn(nv, mask_grow),
    NEEgrd        = -mn(nv, mask_plate),
    NEEdec        = -mn(nv, mask_decl),
    # Annual carbon balance
    NEEseason         = -nee_annual,
    stringsAsFactors   = FALSE
  )
}

cat(sprintf("\nLoop complete: %d sites\n\n", length(results_list)))



metrics <- tibble::enframe(results_list, name = "id", value = "metrics") |>
  tidyr::unnest_wider(metrics)

lineSize <- 0.7
ggplot(df_daily,aes(x=doy)) + 
  geom_point(aes(y = EVImean*30))+
  geom_line(aes(y = -GPPmean),col="red")+
  geom_segment(data = metrics,
               aes(x = SGS, xend = SGS,y = 0, yend = Inf)) +
  geom_segment(data = metrics,
    aes(x = SGSnee, xend = SGSnee,y = 0, yend = -Inf),
    size=lineSize,col='red') +
  geom_segment(data = metrics,
               aes(x = MAT, xend = MAT,y = 0, yend = Inf),
               size=lineSize,linetype=2) +
  geom_segment(data = metrics,
               aes(x = MATnee, xend = MATnee,y = 0, yend = -Inf),
               linetype=2,
               size=lineSize,col='red') +
  geom_segment(data = metrics,
               aes(x = SEN, xend = SEN,y = 0, yend = Inf),
               size=lineSize,linetype=3) +
  geom_segment(data = metrics,
               aes(x = SENnee, xend = SENnee,y = 0, yend = -Inf),
               linetype=3,
               size=lineSize,col='red') +
  geom_segment(data = metrics,
               aes(x = EGS, xend = EGS,y = 0, yend = Inf),
               size=lineSize,linetype=4) +
  geom_segment(data = metrics,
               aes(x = EGSnee, xend = EGSnee,y = 0, yend = -Inf),
               linetype=4,
               size=lineSize,col='red') +
  theme_bw()+
  facet_wrap(~site,ncol=5)


# ══════════════════════════════════════════════════════════════════════════════
# 4. ASSEMBLE DATAFRAME
# ══════════════════════════════════════════════════════════════════════════════
site_metrics <- do.call(rbind, results_list)
rownames(site_metrics) <- NULL

cat("── Site metrics summary ──\n")
num_cols <- c("SGS","MAT","SEN","EGS",
              "NEEseason")
print(cbind(site = site_metrics$site,
            round(site_metrics[, num_cols], 1)))

# ══════════════════════════════════════════════════════════════════════════════
# 10. PCA — L1 FEATURE MATRIX FOR PROCRUSTES
# ══════════════════════════════════════════════════════════════════════════════
cat("══ PCA (L1) ══\n")

pca_features <- c("NEEseason","SGS", "MAT", "SEN", "EGS",
  "NEEdor",  "NEEgro",  "NEEgrd",  "NEEdec")

pca_feat_ok <- intersect(pca_features, names(site_metrics))
mat <- site_metrics %>% select(all_of(pca_feat_ok)) %>% as.matrix()
rownames(mat) <- site_metrics$site

mat    <- apply(mat, 2, function(x) { x[is.na(x)] <- mean(x, na.rm=TRUE); x })
var_ok <- apply(mat, 2, function(x) { v <- var(x); !is.na(v) && v > 1e-10 })
mat    <- mat[, var_ok, drop = FALSE]

protected_ok <- intersect(PCA_PROTECTED, colnames(mat))

corr_filter <- function(m, thresh = 0.85, protected = character(0)) {
  removed <- character(0)
  repeat {
    cm <- cor(m, use = "pairwise.complete.obs")
    diag(cm) <- 0
    cm[protected, ] <- 0; cm[, protected] <- 0
    if (max(abs(cm), na.rm = TRUE) <= thresh) break
    drop <- names(which.max(colMeans(abs(cm), na.rm = TRUE)))
    if (drop %in% protected) break
    removed <- c(removed, drop)
    m <- m[, colnames(m) != drop, drop = FALSE]
  }
  list(mat = m, removed = removed)
}

cf  <- corr_filter(mat, thresh = 0.9, protected = protected_ok)
mat <- cf$mat
cat(sprintf("L1 PCA: %d features retained (removed: %s)\n",
            ncol(mat),
            if (length(cf$removed)) paste(cf$removed, collapse = ", ") else "none"))

pca_l1   <- prcomp(mat, scale. = TRUE, center = TRUE)
var_e_l1 <- summary(pca_l1)$importance[2, ] * 100
for (k in seq_len(min(4L, length(var_e_l1))))
  cat(sprintf("  PC%d: %5.1f%%  cum: %5.1f%%\n", k, var_e_l1[k], cumsum(var_e_l1)[k]))

rot_l1 <- as.data.frame(pca_l1$rotation[, 1:2])
rot_l1$variable  <- rownames(rot_l1)
rot_l1$magnitude <- sqrt(rot_l1$PC1^2 + rot_l1$PC2^2)
rot_l1 <- head(rot_l1[order(rot_l1$magnitude, decreasing = TRUE), ], min(14L, nrow(rot_l1)))

scores <- as.data.frame(pca_l1$x)
scores$site <- site_metrics$site

sc_range <- max(abs(scores[, c("PC1","PC2")]), na.rm = TRUE)
ld_range <- max(abs(rot_l1[,  c("PC1","PC2")]), na.rm = TRUE)
sf_l1    <- sc_range / ld_range * 0.70
rot_l1$PC1s <- rot_l1$PC1 * sf_l1
rot_l1$PC2s <- rot_l1$PC2 * sf_l1

p_biplot_l1 <- ggplot() +
  geom_segment(data = rot_l1,
               aes(x=0, y=0, xend=PC1s, yend=PC2s),
               arrow = arrow(length=unit(0.18,"cm"), type="closed"),
               colour = "#2a9d8f", linewidth = 0.55, alpha = 0.8) +
  geom_text_repel(data = rot_l1,
                  aes(x=PC1s, y=PC2s, label=variable),
                  colour = "black", size = 3, fontface = "italic",
                  max.overlaps = 25, box.padding = 0.35) +
  geom_point(data = scores, aes(x=PC1, y=PC2),
             size = 4, colour = "#e9c46a") +
  geom_text_repel(data = scores, aes(x=PC1, y=PC2, label=site),
                  colour = "grey20", size = 3.2, fontface = "bold",
                  max.overlaps = 25, box.padding = 0.4) +
  labs(title   = "L1 PCA Biplot -- Classical Flux + EVI-Phenofit Metrics",
       subtitle = sprintf("PC1=%.1f%%  |  PC2=%.1f%%  |  top %d loadings",
                          var_e_l1[1], var_e_l1[2], nrow(rot_l1)),
       x = sprintf("PC1 (%.1f%%)", var_e_l1[1]),
       y = sprintf("PC2 (%.1f%%)", var_e_l1[2])) +
  theme_minimal(base_size = 11) + theme(panel.grid.minor = element_blank())
print(p_biplot_l1)

cat(sprintf("\nVariables in L1 PCA: %s\n\n", paste(colnames(mat), collapse = ", ")))

# ── NEE season vs EVI season (normalised timeline) ─────────────────────────
# X-axis: 0% = EVI-Greenup, 100% = EVI-Dormancy
# Green rect = EVI season; blue rect = NEE carbon-uptake season
# Vertical lines = NEE Maturity (dashed) and Senescence (dotted)
sm_nee <- site_metrics |>
  select(site, SGS, MAT, SEN, EGS,
         SGSnee_SEASONevi, MATnee_SEASONevi,
         SENnee_SEASONevi, EGSnee_SEASONevi, NEE_EVI_SEASON) |>
  mutate(
    # EVI sub-phases normalised to the same [0,100] frame
    MATevi_SEASONevi = (MAT - SGS) / (EGS - SGS) * 100,
    SENevi_SEASONevi = (SEN - SGS) / (EGS - SGS) * 100
  ) |>
  arrange(SGSnee_SEASONevi) |>
  mutate(site = factor(site, levels = rev(site)))   # top-to-bottom order

p_nee_season <- ggplot(sm_nee) +
  # ── EVI season background (0–100%) ────────────────────────────────────────
  geom_rect(aes(xmin = 0, xmax = 100,
                ymin = as.numeric(site) - 0.45,
                ymax = as.numeric(site) + 0.45),
            fill = "#2d6a4f", alpha = 0.15) +
  # ── EVI Maturity line (dark green solid) ──────────────────────────────────
  geom_segment(aes(x    = MATevi_SEASONevi, xend = MATevi_SEASONevi,
                   y    = as.numeric(site) - 0.45,
                   yend = as.numeric(site) + 0.45),
               colour = "#1a472a", linewidth = 1.0, linetype = "solid") +
  # ── EVI Senescence line (dark green dashed) ───────────────────────────────
  geom_segment(aes(x    = SENevi_SEASONevi, xend = SENevi_SEASONevi,
                   y    = as.numeric(site) - 0.45,
                   yend = as.numeric(site) + 0.45),
               colour = "#1a472a", linewidth = 1.0, linetype = "dashed") +
  # ── NEE carbon-uptake season bar (inner, narrower) ────────────────────────
  geom_rect(aes(xmin = SGSnee_SEASONevi, xmax = EGSnee_SEASONevi,
                ymin = as.numeric(site) - 0.28,
                ymax = as.numeric(site) + 0.28),
            fill = "#1d6a96", alpha = 0.70) +
  # ── NEE Maturity line (white solid) ──────────────────────────────────────
  geom_segment(aes(x    = MATnee_SEASONevi, xend = MATnee_SEASONevi,
                   y    = as.numeric(site) - 0.28,
                   yend = as.numeric(site) + 0.28),
               colour = "white", linewidth = 0.8, linetype = "solid") +
  # ── NEE Senescence line (white dashed) ───────────────────────────────────
  geom_segment(aes(x    = SENnee_SEASONevi, xend = SENnee_SEASONevi,
                   y    = as.numeric(site) - 0.28,
                   yend = as.numeric(site) + 0.28),
               colour = "white", linewidth = 0.8, linetype = "dashed") +
  # ── EVI boundary vlines ───────────────────────────────────────────────────
  geom_vline(xintercept = c(0, 100), colour = "#1a472a", linewidth = 0.7) +
  # ── % label (right margin) ───────────────────────────────────────────────
  geom_text(aes(x     = pmax(EGSnee_SEASONevi, 102),
                y     = as.numeric(site),
                label = sprintf("%+.0f%%", NEE_EVI_SEASON)),
            hjust = 0, size = 3, colour = "#1d6a96") +
  scale_y_continuous(breaks = seq_along(levels(sm_nee$site)),
                     labels = levels(sm_nee$site),
                     expand = expansion(add = 0.6)) +
  scale_x_continuous(breaks = c(0, 25, 50, 75, 100),
                     labels = c("0%\n(SGS-EVI)", "25%", "50%", "75%",
                                "100%\n(EGS-EVI)"),
                     limits = c(-5, 130)) +
  labs(
    title    = "NEE season vs EVI growing season (normalised frame)",
    subtitle = paste(
      "Green band = EVI season [0-100%]  |  Dark green solid = EVI Maturity",
      " |  Dark green dashed = EVI Senescence",
      "\nBlue band = NEE carbon-uptake season  |  White solid = NEE Maturity",
      " |  White dashed = NEE Senescence",
      "\n% label = (LOSnee - LOSevi) / LOSevi x 100"),
    x        = "Normalised position within EVI season (%)",
    y        = NULL
  ) +
  theme_minimal(base_size = 11) +
  theme(panel.grid.minor   = element_blank(),
        panel.grid.major.y = element_blank(),
        axis.text.y        = element_text(face = "bold"))

print(p_nee_season)

# Period flux summary
cat("-- EVI-period flux partitioning (phenofit Elmore+Gu) --\n")
period_cols <- intersect(
  c("site","SGSevi","MATevi","SENevi","EGSevi",
    "DORnee","GROnee","GRDnee","DECnee"),
  names(site_metrics))
prd <- site_metrics[, period_cols]
prd[, setdiff(period_cols, "site")] <- round(prd[, setdiff(period_cols, "site")], 2)
print(prd)

# ══════════════════════════════════════════════════════════════════════════════
# 11. SAVE OUTPUTS
# ══════════════════════════════════════════════════════════════════════════════
cat("══ SAVING OUTPUTS ══\n")

write.csv(site_metrics, file.path(OUT_DIR, "metriche_classiche.csv"),   row.names = FALSE)
write.csv(scores,       file.path(OUT_DIR, "pca_classiche_scores.csv"), row.names = FALSE)
write.csv(df_daily,     file.path(OUT_DIR, "dati_giornalieri.csv"),     row.names = FALSE)

cat(sprintf("metriche_classiche.csv    -- %d sites x %d metrics\n",
            nrow(site_metrics), ncol(site_metrics) - 1))
cat(sprintf("pca_classiche_scores.csv  -- %d sites x %d PCs\n",
            nrow(scores), ncol(scores) - 1))
cat(sprintf("dati_giornalieri.csv      -- %d rows\n", nrow(df_daily)))
cat("\n══ SCRIPT 01 COMPLETE ══\n")

