# ══════════════════════════════════════════════════════════════════════════════
# CHAOS PIPELINE — Script 02: Acoustic Feature Extraction (L2)
#
# Sonification encoding:
#   GPP  → 55–110 Hz   RECO → 220–330 Hz
#   NEE  → 27.5–55 Hz  EVI  → 440–880 Hz
#   60 s WAV = 1 year; 1 ring = 1 second ≈ 6.08 calendar days
#
# Phenological driver: RMS-power acoustic energy (440–880 Hz), 60 rings.
#   Phenofit extracts Greenup/Maturity/Senescence/Dormancy FROM THE WAV.
#   Period masks → band energies per period.
#   Phonophenology: phenofit repeated per band → inter-band timing lags.
#
# Structure mirrors Script 01: for loop, wBisquare, nptperyear=60,
#   l_pheno$doy$Elmore, no helper functions, list → bind_rows → PCA.
# ══════════════════════════════════════════════════════════════════════════════

library(tuneR)
library(seewave)
library(soundecology)
library(dplyr)
library(tidyr)
library(ggplot2)
library(ggrepel)
library(patchwork)
library(here)
library(phenofit)

# ── CONFIGURATION ──────────────────────────────────────────────────────────────
OUT_DIR    <- here("output")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

SR         <- 48000L
DUR        <- 60L
RINGS      <- 60L
DAYS_RING  <- 365 / RINGS      # ≈ 6.08 calendar days per ring

# Ring centre DOY (consistent with Script 03)
ring_doy   <- (seq_len(RINGS) - 0.5) * DAYS_RING   # 3.04, 9.13, 15.21 …

BANDS <- list(
  nee  = c( 27.5,  55.0),
  gpp  = c( 55.0, 110.0),
  reco = c(220.0, 330.0),
  evi  = c(440.0, 880.0)
)

# ── SIGNAL PROCESSING HELPERS (not phenological) ───────────────────────────────
band_rms <- function(wav_obj, f_low, f_high) {
  s  <- wav_obj@left / 2^(wav_obj@bit - 1)
  s[!is.finite(s)] <- 0
  sr <- wav_obj@samp.rate
  n  <- length(s)
  if (n == 0L) return(NA_real_)
  ff <- (0:(n %/% 2)) * as.numeric(sr) / n
  sp <- fft(s)[1:(n %/% 2 + 1)]
  sp[ff < f_low | ff > f_high] <- 0
  filtered <- Re(fft(c(sp, Conj(rev(sp[-c(1, length(sp))]))), inverse = TRUE)) / n
  r <- sqrt(mean(filtered^2))
  if (is.finite(r)) r else NA_real_
}

band_centroid <- function(wav_obj, f_low, f_high) {
  s  <- wav_obj@left / 2^(wav_obj@bit - 1)
  sr <- wav_obj@samp.rate
  n  <- length(s)
  ff <- (0:(n %/% 2)) * as.numeric(sr) / n
  pw <- Mod(fft(s)[1:(n %/% 2 + 1)])^2
  mask <- ff >= f_low & ff <= f_high
  if (sum(mask) == 0 || sum(pw[mask]) < 1e-20) return(NA_real_)
  sum(ff[mask] * pw[mask]) / sum(pw[mask])
}

band_am_depth <- function(wav_obj, f_low, f_high, win_ms = 50) {
  s  <- wav_obj@left / 2^(wav_obj@bit - 1)
  sr <- wav_obj@samp.rate
  n  <- length(s)
  ff <- (0:(n %/% 2)) * as.numeric(sr) / n
  sp <- fft(s)[1:(n %/% 2 + 1)]
  sp[ff < f_low | ff > f_high] <- 0
  filtered <- Re(fft(c(sp, Conj(rev(sp[-c(1, length(sp))]))), inverse = TRUE)) / n
  win <- max(1L, as.integer(win_ms / 1000 * sr))
  idx <- seq(1, length(filtered) - win + 1, by = win)
  env <- sapply(idx, function(i) sqrt(mean(filtered[i:(i + win - 1)]^2)))
  var(env, na.rm = TRUE)
}

wav_segment <- function(wav_obj, from_s, to_s) {
  sr  <- wav_obj@samp.rate
  bit <- wav_obj@bit
  i1  <- max(1L, as.integer(from_s * sr) + 1L)
  i2  <- min(length(wav_obj@left), as.integer(to_s * sr))
  Wave(wav_obj@left[i1:i2], samp.rate = sr, bit = bit)
}

# ══════════════════════════════════════════════════════════════════════════════
# 1. LOAD WAV FILES
# ══════════════════════════════════════════════════════════════════════════════
cat("══ LOADING WAV FILES ══\n")

wav_files <- list.files(here("data", "wav"), pattern = "\\.wav$", full.names = TRUE)
sites     <- tools::file_path_sans_ext(basename(wav_files))
cat(sprintf("Sites: %d — %s\n\n", length(sites), paste(sites, collapse = ", ")))

# ══════════════════════════════════════════════════════════════════════════════
# 2. PHENOFIT LOOP: WAV → Greenup/Maturity/Senescence/Dormancy (L2)
#    + per-period band energies + phonophenology + global features
# ══════════════════════════════════════════════════════════════════════════════
cat("══ PHENOFIT + ACOUSTIC METRICS (per site) ══\n")

wFUN <- "wSELF"   # weight function (wTSM, wBisquare, wChen, wSELF)
rFUN <- "smooth_wSG"

results_list_L2 <- list()
per_ring_list   <- list()   # store per-ring data for Script 03

for (s in sites) {
  
  wav_file <- wav_files[sites == s]
  cat(sprintf("  [%d/%d] %s\n", which(sites == s), length(sites), s))
  wav <- tryCatch(readWave(wav_file), error = function(e) NULL)
  if (is.null(wav)) { cat("    SKIP: cannot read WAV\n"); next }
  if (wav@stereo) wav <- mono(wav, "left")
  
  # ── Per-ring feature extraction ───────────────────────────────────────────
  e_gpp_r  <- numeric(RINGS)
  e_reco_r <- numeric(RINGS)
  e_nee_r  <- numeric(RINGS)
  e_evi_r  <- numeric(RINGS)
  rms_r    <- numeric(RINGS)
  zcr_r    <- numeric(RINGS)
  aci_r    <- numeric(RINGS)
  bi_r     <- numeric(RINGS)
  
  for (r in seq_len(RINGS)) {
    seg <- wav_segment(wav, r - 1, r)
    sv  <- seg@left / 2^(seg@bit - 1)
    sv[!is.finite(sv)] <- 0
    e_gpp_r[r]  <- band_rms(seg, BANDS$gpp[1],  BANDS$gpp[2])
    e_reco_r[r] <- band_rms(seg, BANDS$reco[1], BANDS$reco[2])
    e_nee_r[r]  <- band_rms(seg, BANDS$nee[1],  BANDS$nee[2])
    e_evi_r[r]  <- band_rms(seg, BANDS$evi[1],  BANDS$evi[2])
    rms_r[r]    <- sqrt(mean(sv^2))
    zcr_r[r]    <- sum(abs(diff(sign(sv)))) / (2 * length(sv))
  }
  
  per_ring_list[[s]] <- data.frame(
    site       = s,
    ring       = seq_len(RINGS),
    doy_approx = round(ring_doy),
    e_gpp      = e_gpp_r,
    e_reco     = e_reco_r,
    e_nee      = e_nee_r,
    e_evi      = e_evi_r,
    rms        = rms_r,
    zcr        = zcr_r,
    gpp_reco   = e_gpp_r / pmax(e_reco_r, 1e-10),
    stringsAsFactors = FALSE
  )
  
  # ── phenofit on total acoustic power (wideband RMS per ring) ─────────────
  pow_v <- rms_r
  pow_v[!is.finite(pow_v)] <- NA_real_
  dnew_L2 <- data.frame(
    t       = as.Date("2000/12/31") + round(ring_doy),
    y       = pow_v,
    w       = 1,
    QC_flag = "good"
  ) |> filter(!is.na(y))
  
  INPUT_L2 <- tryCatch(
    check_input(dnew_L2$t, dnew_L2$y, dnew_L2$w, dnew_L2$QC_flag,
                60L, FALSE, maxgap = 60L / 4L, alpha = 0.02, wmin = 0.02),
    error = function(e) NULL)
  
  brks_L2 <- if (!is.null(INPUT_L2))
    tryCatch(
      season_mov(INPUT_L2, list(rFUN = rFUN, wFUN = wFUN,
                                maxExtendMonth = 6, r_min = 0.02)),
      error = function(e) NULL)
  else NULL
  
  fit_L2 <- if (!is.null(brks_L2))
    tryCatch(
      curvefits(INPUT_L2, brks_L2,
                options = list(methods        = c("AG", "Zhang", "Beck", "Elmore"),
                               wFUN           = wFUN,
                               maxExtendMonth = 12,
                               minPercValid   = 0.2)),
      error = function(e) NULL)
  else NULL
  
  l_pheno_L2  <- if (!is.null(fit_L2))
    tryCatch(get_pheno(fit_L2, IsPlot = FALSE), error = function(e) NULL)
  else NULL
  pheno_df_L2 <- if (!is.null(l_pheno_L2) && !is.null(l_pheno_L2$doy$Beck))
    l_pheno_L2$doy$Beck else NULL
  
  extr <- function(nm) if (!is.null(pheno_df_L2) && nm %in% names(pheno_df_L2))
    mean(pheno_df_L2[[nm]], na.rm = TRUE) else NA_real_
  
  greenup_L2    <- extr("Greenup")
  maturity_L2   <- extr("Maturity")
  senescence_L2 <- extr("Senescence")
  dormancy_L2   <- extr("Dormancy")
  
  # ── Fallback: lower r_min if no phenology detected ───────────────────────
  if (!is.finite(greenup_L2) && !is.null(INPUT_L2)) {
    brks_retry <- tryCatch(
      season_mov(INPUT_L2, list(rFUN = rFUN, wFUN = wFUN,
                                maxExtendMonth = 6, r_min = 0.01)),
      error = function(e) NULL)
    fit_retry <- if (!is.null(brks_retry))
      tryCatch(
        curvefits(INPUT_L2, brks_retry,
                  options = list(methods        = c("AG", "Zhang", "Beck", "Elmore"),
                                 wFUN           = wFUN,
                                 maxExtendMonth = 12,
                                 minPercValid   = 0.1)),
        error = function(e) NULL)
    else NULL
    if (!is.null(fit_retry)) {
      lp_retry <- tryCatch(get_pheno(fit_retry, IsPlot = FALSE), error = function(e) NULL)
      df_retry <- if (!is.null(lp_retry) && !is.null(lp_retry$doy$Beck))
        lp_retry$doy$Beck else NULL
      extr2 <- function(nm) if (!is.null(df_retry) && nm %in% names(df_retry))
        mean(df_retry[[nm]], na.rm = TRUE) else NA_real_
      if (!is.finite(greenup_L2))    greenup_L2    <- extr2("Greenup")
      if (!is.finite(maturity_L2))   maturity_L2   <- extr2("Maturity")
      if (!is.finite(senescence_L2)) senescence_L2 <- extr2("Senescence")
      if (!is.finite(dormancy_L2))   dormancy_L2   <- extr2("Dormancy")
      cat("    [retry OK]\n")
    }
  }
  
  cat(sprintf(
    "    RMS-power  Greenup=%4.0f  Maturity=%4.0f  Senescence=%4.0f  Dormancy=%4.0f\n",
    ifelse(is.na(greenup_L2),    -999, greenup_L2),
    ifelse(is.na(maturity_L2),   -999, maturity_L2),
    ifelse(is.na(senescence_L2), -999, senescence_L2),
    ifelse(is.na(dormancy_L2),   -999, dormancy_L2)))
  
  # ── Period masks on ring DOY ──────────────────────────────────────────────
  rdv   <- ring_doy
  gu_L2 <- if (!is.finite(greenup_L2))    91  else greenup_L2
  ma_L2 <- if (!is.finite(maturity_L2))   152 else maturity_L2
  se_L2 <- if (!is.finite(senescence_L2)) 244 else senescence_L2
  do_L2 <- if (!is.finite(dormancy_L2))   274 else dormancy_L2
  
  mask_dorm_L2  <- rdv <  gu_L2 | rdv >  do_L2
  mask_grow_L2  <- rdv >= gu_L2 & rdv <= ma_L2
  mask_plate_L2 <- rdv >  ma_L2 & rdv <= se_L2
  mask_decl_L2  <- rdv >  se_L2 & rdv <= do_L2
  
  mn_L2 <- function(x, m) { v <- x[m & is.finite(x)]; if (length(v)==0) NA_real_ else mean(v) }
  sm_L2 <- function(x, m) { v <- x[m & is.finite(x)]; if (length(v)==0) NA_real_ else sum(v) }
  rt_L2 <- function(gm, rm) {
    g <- sm_L2(e_gpp_r, gm); r <- sm_L2(e_reco_r, rm)
    if (is.na(g) || is.na(r) || r <= 0) NA_real_ else g / r
  }
  
  # ── Global whole-file acoustic features ──────────────────────────────────
  s_full <- wav@left / 2^(wav@bit - 1)
  s_full[!is.finite(s_full)] <- 0
  
  e_gpp_tot  <- band_rms(wav, BANDS$gpp[1],  BANDS$gpp[2])
  e_reco_tot <- band_rms(wav, BANDS$reco[1], BANDS$reco[2])
  e_nee_tot  <- band_rms(wav, BANDS$nee[1],  BANDS$nee[2])
  e_evi_tot  <- band_rms(wav, BANDS$evi[1],  BANDS$evi[2])
  c_gpp      <- band_centroid(wav, BANDS$gpp[1],  BANDS$gpp[2])
  c_reco     <- band_centroid(wav, BANDS$reco[1], BANDS$reco[2])
  c_evi      <- band_centroid(wav, BANDS$evi[1],  BANDS$evi[2])
  am_gpp     <- band_am_depth(wav, BANDS$gpp[1],  BANDS$gpp[2])
  am_reco    <- band_am_depth(wav, BANDS$reco[1], BANDS$reco[2])
  am_evi     <- band_am_depth(wav, BANDS$evi[1],  BANDS$evi[2])
  
  H <- tryCatch({
    sp <- meanspec(wav, wl = 4096, plot = FALSE, norm = TRUE)
    p  <- sp[, 2]; p <- p / sum(p); p <- p[p > 1e-12]
    Hn <- -sum(p * log2(p))
    Hn / log2(length(sp[, 2]))
  }, error = function(e) NA_real_)
  
  SFM <- tryCatch({
    sp <- meanspec(wav, wl = 4096, plot = FALSE)
    pw <- sp[, 2]
    exp(mean(log(pw + 1e-20))) / (mean(pw) + 1e-20)
  }, error = function(e) NA_real_)
  
  rms_tot  <- sqrt(mean(s_full^2))
  zcr_tot  <- sum(abs(diff(sign(s_full)))) / (2 * length(s_full))
  win      <- SR %/% 10L
  idx      <- seq(1, length(s_full) - win + 1, by = win)
  temp_het <- var(sapply(idx, function(j)
    sqrt(mean(s_full[j:(j + win - 1)]^2))), na.rm = TRUE)
  
  ACI <- tryCatch({
    ac <- acoustic_complexity(wav, max_freq = 2000, j = 5)
    ac$AciTotAll_left
  }, error = function(e) NA_real_)
  
  BI <- tryCatch({
    bi <- bioacoustic_index(wav, min_freq = 2000, max_freq = 8000)
    bi$left_area
  }, error = function(e) NA_real_)
  
  # ── Assemble result row ───────────────────────────────────────────────────
  results_list_L2[[s]] <- data.frame(
    site          = s,
    SGS_L2        = greenup_L2,
    MAT_L2        = maturity_L2,
    SEN_L2        = senescence_L2,
    EGS_L2        = dormancy_L2,
    GPP_DOR_S     = mn_L2(e_gpp_r,  mask_dorm_L2),
    GPP_GRO_S     = mn_L2(e_gpp_r,  mask_grow_L2),
    GPP_GRD_S     = mn_L2(e_gpp_r,  mask_plate_L2),
    GPP_DEC_S     = mn_L2(e_gpp_r,  mask_decl_L2),
    RECO_DOR_S    = mn_L2(e_reco_r, mask_dorm_L2),
    RECO_GRO_S    = mn_L2(e_reco_r, mask_grow_L2),
    RECO_GRD_S    = mn_L2(e_reco_r, mask_plate_L2),
    RECO_DEC_S    = mn_L2(e_reco_r, mask_decl_L2),
    NEE_DOR_S     = mn_L2(e_nee_r,  mask_dorm_L2),
    NEE_GRO_S     = mn_L2(e_nee_r,  mask_grow_L2),
    NEE_GRD_S     = mn_L2(e_nee_r,  mask_plate_L2),
    NEE_DEC_S     = mn_L2(e_nee_r,  mask_decl_L2),
    rms_total     = rms_tot,
    zcr_total     = zcr_tot,
    temp_het      = temp_het,
    H_entropy     = H,
    sfm           = SFM,
    ACI           = ACI,
    BI            = BI,
    stringsAsFactors = FALSE
  )
}

cat(sprintf("\nLoop complete: %d sites\n\n", length(results_list_L2)))

# ══════════════════════════════════════════════════════════════════════════════
# 3. ASSEMBLE DATAFRAMES
# ══════════════════════════════════════════════════════════════════════════════
site_metrics_L2 <- do.call(rbind, results_list_L2)
rownames(site_metrics_L2) <- NULL

per_ring <- do.call(rbind, per_ring_list)
rownames(per_ring) <- NULL

metrics <- tibble::enframe(results_list_L2, name = "id", value = "metrics") |>
  tidyr::unnest_wider(metrics)

metrics_classic <- read.csv("output/metriche_classiche.csv") |> 
  left_join(metrics)

raw_data<-read.csv("output/dati_giornalieri.csv") |> 
  left_join(per_ring,by=c("site"="site",
                          "doy"='doy_approx'))

lineSize <- 0.7
ggplot(raw_data,aes(x=doy)) + 
  geom_point(aes(y = rms*40),col='blue')+
  geom_point(aes(y = EVImean*15))+
  geom_point(aes(y = -NEEmean),col='red')+
  geom_segment(data = metrics_classic,
               aes(x = SGS_L2, xend = SGS_L2,y = 0, yend = Inf),col='blue') +
  geom_segment(data = metrics_classic,
               aes(x = MAT_L2, xend = MAT_L2,y = 0, yend = Inf),
               size=lineSize,linetype=2,col='blue') +
  geom_segment(data = metrics_classic,
               aes(x = SEN_L2, xend = SEN_L2,y = 0, yend = Inf),
               size=lineSize,linetype=3,col='blue') +
  geom_segment(data = metrics_classic,
               aes(x = EGS_L2, xend = EGS_L2,y = 0, yend = Inf),
               size=lineSize,linetype=4,col='blue') +
  geom_segment(data = metrics_classic,
               aes(x = SGS, xend = SGS,y = 0, yend = Inf)) +
  geom_segment(data = metrics_classic,
               aes(x = SGSnee, xend = SGSnee,y = 0, yend = Inf),
               size=lineSize,col='red') +
  geom_segment(data = metrics_classic,
               aes(x = MAT, xend = MAT,y = 0, yend = Inf),
               size=lineSize,linetype=2) +
  geom_segment(data = metrics_classic,
               aes(x = MATnee, xend = MATnee,y = 0, yend = Inf),
               linetype=2,
               size=lineSize,col='red') +
  geom_segment(data = metrics_classic,
               aes(x = SEN, xend = SEN,y = 0, yend = Inf),
               size=lineSize,linetype=3) +
  geom_segment(data = metrics_classic,
               aes(x = SENnee, xend = SENnee,y = 0, yend = Inf),
               linetype=3,
               size=lineSize,col='red') +
  geom_segment(data = metrics_classic,
               aes(x = EGS, xend = EGS,y = 0, yend = Inf),
               size=lineSize,linetype=4) +
  geom_segment(data = metrics_classic,
               aes(x = EGSnee, xend = EGSnee,y = 0, yend = Inf),
               size=lineSize,linetype=4,col='red') +
  theme_bw()+
  facet_wrap(~site,ncol=5)


# ── Helper: mediana + IQR ─────────────────────────────────────────────────
med_iqr <- function(x) {
  x <- x[is.finite(x)]
  data.frame(y    = median(x),
             ymin = quantile(x, 0.25),
             ymax = quantile(x, 0.75))
}

# ── Phenological summary: mediana + Q25/Q75 inter-sito ───────────────────
pheno_long <- metrics_classic |>
  select(SGS, MAT, SEN, EGS,
         SGSnee, MATnee, SENnee,EGSnee,
         SGS_L2, MAT_L2, SEN_L2, EGS_L2) |>
  pivot_longer(everything(), names_to = "var", values_to = "doy_val") |>
  group_by(var) |>
  summarise(mu  = median(doy_val, na.rm = TRUE),
            q25 = quantile(doy_val, 0.4, na.rm = TRUE),
            q75 = quantile(doy_val, 0.6, na.rm = TRUE),
            .groups = "drop") |>
  mutate(
    col = case_when(grepl("nee", var) ~ "red",
                    grepl("_L2", var) ~ "blue",
                    TRUE              ~ "black"),
    lty = case_when(grepl("^MAT", var) ~ 2,
                    grepl("^SEN", var) ~ 3,
                    grepl("^EGS", var) ~ 4,
                    TRUE               ~ 1)
  )

lineSize <- 0.7
ggplot(raw_data, aes(x = doy)) +
  # ── IQR band per fenofase ─────────────────────────────────────────────
  geom_rect(data = pheno_long,
            aes(xmin = q25, xmax = q75, fill = col),
            ymin = 0, ymax = Inf,
            alpha = 0.08, inherit.aes = FALSE) +
  scale_fill_identity() +
  # ── Mediana fenofase ──────────────────────────────────────────────────
  geom_vline(data = pheno_long,
             aes(xintercept = mu, colour = col, linetype = factor(lty)),
             linewidth = lineSize) +
  scale_colour_identity() +
  scale_linetype_manual(values = c("1"=1,"2"=2,"3"=3,"4"=4), guide = "none") +
  # ── Dati: mediana + IQR inter-sito per ogni DOY ───────────────────────
  stat_summary(aes(y = rms * 20, group = 1), colour = "blue",
               fun.data = med_iqr, geom = "pointrange",
               size = 0.25, linewidth = 0.35, na.rm = TRUE) +
  stat_summary(aes(y = EVImean * 30, group = 1),
               fun.data = med_iqr, geom = "pointrange",
               size = 0.25, linewidth = 0.35, na.rm = TRUE) +
  stat_summary(aes(y = -NEEmean, group = 1), colour = "red",
               fun.data = med_iqr, geom = "pointrange",
               size = 0.25, linewidth = 0.35, na.rm = TRUE) +
  theme_bw()



ggplot(per_ring,aes(x=ring))+
  stat_summary(geom='ribbon',aes(y=e_gpp))+
  stat_summary(geom='ribbon',aes(y=e_reco),fill='blue')+
  stat_summary(geom='ribbon',aes(y=-e_nee*10),fill='red')+
  stat_summary(geom='ribbon',aes(y=e_evi*10),fill='green')+
  stat_summary(geom='ribbon',aes(y=zcr*10),fill='black')+
  stat_summary(geom='ribbon',aes(y=rms),fill='green')+
  stat_summary(geom='ribbon',aes(y=e_evi*10),fill='green')

# ── Time allocation: EVI season | NEE season | Acoustic RMS season ────────────
# Normalised frame: 0% = EVI Greenup (SGS), 100% = EVI Dormancy (EGS).
# Three bands per site:
#   Green  (wide)   = EVI growing season
#   Blue   (medium) = NEE carbon-uptake season  [from metriche_classiche]
#   Orange (narrow) = Acoustic RMS phenological season [L2, from phenofit on WAV]
# The orange band shows where the sonification "thinks" the growing season is.
# Offsets relative to the EVI frame reveal encoding lags or temporal distortion.

sm_three <- metrics_classic |>
  filter(!is.na(SGS) & !is.na(EGS) & (EGS - SGS) > 0) |>
  mutate(
    # EVI sub-phases (already in DOY → normalize)
    MATevi_n     = (MAT   - SGS) / (EGS - SGS) * 100,
    SENevi_n     = (SEN   - SGS) / (EGS - SGS) * 100,
    # NEE season (already normalized in metriche_classiche — keep as-is)
    # L2 acoustic RMS season
    SGSrms_n     = (SGS_L2 - SGS) / (EGS - SGS) * 100,
    MATrms_n     = (MAT_L2 - SGS) / (EGS - SGS) * 100,
    SENrms_n     = (SEN_L2 - SGS) / (EGS - SGS) * 100,
    EGSrms_n     = (EGS_L2 - SGS) / (EGS - SGS) * 100,
    RMS_EVI_pct  = ((EGS_L2 - SGS_L2) - (EGS - SGS)) / (EGS - SGS) * 100
  ) |>
  arrange(SGSnee_SEASONevi) |>
  mutate(site = factor(site, levels = rev(site)))

p_three_seasons <- ggplot(sm_three) +
  # ── EVI season background (0–100%) ────────────────────────────────────────
  geom_rect(aes(xmin = 0, xmax = 100,
                ymin = as.numeric(site) - 0.45,
                ymax = as.numeric(site) + 0.45),
            fill = "#2d6a4f", alpha = 0.15) +
  geom_segment(aes(x = MATevi_n, xend = MATevi_n,
                   y = as.numeric(site) - 0.45, yend = as.numeric(site) + 0.45),
               colour = "#1a472a", linewidth = 1.0) +
  geom_segment(aes(x = SENevi_n, xend = SENevi_n,
                   y = as.numeric(site) - 0.45, yend = as.numeric(site) + 0.45),
               colour = "#1a472a", linewidth = 1.0, linetype = "dashed") +
  # ── NEE carbon-uptake season (medium bar, blue) ────────────────────────────
  geom_rect(aes(xmin = SGSnee_SEASONevi, xmax = EGSnee_SEASONevi,
                ymin = as.numeric(site) - 0.28,
                ymax = as.numeric(site) + 0.28),
            fill = "#1d6a96", alpha = 0.65) +
  geom_segment(aes(x = MATnee_SEASONevi, xend = MATnee_SEASONevi,
                   y = as.numeric(site) - 0.28, yend = as.numeric(site) + 0.28),
               colour = "white", linewidth = 0.8) +
  geom_segment(aes(x = SENnee_SEASONevi, xend = SENnee_SEASONevi,
                   y = as.numeric(site) - 0.28, yend = as.numeric(site) + 0.28),
               colour = "white", linewidth = 0.8, linetype = "dashed") +
  # ── Acoustic RMS season (narrow bar, orange) ───────────────────────────────
  geom_rect(data = sm_three |> filter(!is.na(SGSrms_n) & !is.na(EGSrms_n)),
            aes(xmin = SGSrms_n, xmax = EGSrms_n,
                ymin = as.numeric(site) - 0.12,
                ymax = as.numeric(site) + 0.12),
            fill = "#e76f51", alpha = 0.90) +
  geom_segment(data = sm_three |> filter(!is.na(MATrms_n)),
               aes(x = MATrms_n, xend = MATrms_n,
                   y = as.numeric(site) - 0.12, yend = as.numeric(site) + 0.12),
               colour = "white", linewidth = 0.6) +
  geom_segment(data = sm_three |> filter(!is.na(SENrms_n)),
               aes(x = SENrms_n, xend = SENrms_n,
                   y = as.numeric(site) - 0.12, yend = as.numeric(site) + 0.12),
               colour = "white", linewidth = 0.6, linetype = "dashed") +
  # ── EVI boundaries ────────────────────────────────────────────────────────
  geom_vline(xintercept = c(0, 100), colour = "#1a472a", linewidth = 0.7) +
  # ── Labels right margin ───────────────────────────────────────────────────
  geom_text(aes(x     = 107,
                y     = as.numeric(site) + 0.15,
                label = sprintf("NEE %+.0f%%", NEE_EVI_SEASON)),
            hjust = 0, size = 2.6, colour = "#1d6a96") +
  geom_text(data = sm_three |> filter(!is.na(RMS_EVI_pct)),
            aes(x     = 107,
                y     = as.numeric(site) - 0.18,
                label = sprintf("RMS %+.0f%%", RMS_EVI_pct)),
            hjust = 0, size = 2.6, colour = "#e76f51") +
  scale_y_continuous(breaks = seq_along(levels(sm_three$site)),
                     labels = levels(sm_three$site),
                     expand = expansion(add = 0.6)) +
  scale_x_continuous(breaks = c(0, 25, 50, 75, 100),
                     labels = c("0%\n(SGS-EVI)", "25%", "50%", "75%",
                                "100%\n(EGS-EVI)"),
                     limits = c(-5, 145)) +
  labs(
    title    = "Time allocation: EVI | NEE | Acoustic RMS season (normalised frame)",
    subtitle = paste(
      "Green (wide)   = EVI growing season [0–100%]",
      " |  Dark green lines = EVI Maturity / Senescence",
      "\nBlue (medium)  = NEE carbon-uptake season",
      "\nOrange (narrow) = Acoustic RMS phenological season (L2 phenofit on WAV power)",
      "\n% labels: deviation from EVI season length"),
    x = "Normalised position within EVI season (%)",
    y = NULL
  ) +
  theme_minimal(base_size = 11) +
  theme(panel.grid.minor   = element_blank(),
        panel.grid.major.y = element_blank(),
        axis.text.y        = element_text(face = "bold"))

print(p_three_seasons)
ggsave(file.path(OUT_DIR, "time_allocation_three_seasons.png"),
       p_three_seasons, width = 10, height = 7, dpi = 200, bg = "white")
  


cat("── L2 site metrics summary ──\n")
num_cols_L2 <- c("SGS_L2","MAT_L2","SEN_L2","DOR_L2")

# ══════════════════════════════════════════════════════════════════════════════
# 4. PCA — L2 FEATURE MATRIX FOR PROCRUSTES
# ══════════════════════════════════════════════════════════════════════════════
cat("\n══ PCA (L2) ══\n")

# Protected features in PCA collinearity filter.
# NOTE: e_gpp_annual / e_reco_annual / e_nee_annual / e_evi_annual are kept in
# metriche_acustiche.csv for Script 04 cross-level validation (r=0.90–0.93 with
# original fluxes), but are EXCLUDED from L2 PCA because they are direct
# projections of the encoded variables — not emergent acoustic information.
# The PCA should characterise the sonification ARTIFACT, not mirror the input data.
PCA_PROTECTED_L2 <- c("rms_total", "gpp_reco_annual")

pca_features_L2 <- c(
  # ── Acoustic phenological timing (RMS-power envelope → phenofit, nptperyear=60) ──
  # Emergent: phenofit applied to the acoustic power signal, not to any single
  # encoded variable. Captures how the WAV's overall energy evolves seasonally.
  "Greenup_L2", "Maturity_L2", "Senescence_L2", "Dormancy_L2",
  "LOS_L2", "EGS_L2",
  # ── Emergent acoustic complexity — no single-variable flux equivalent ─────────
  "H_entropy",  # normalised spectral entropy: tonal vs diffuse acoustic structure
  "sfm",        # spectral flatness measure: tonal purity of the WAV artifact
  "ACI",        # acoustic complexity index (temporal variance of spectral bins)
  "BI",         # bioacoustic index (high-freq energy fraction)
  "rms_total",  # PROTECTED: total acoustic energy — metabolic activity proxy
  "zcr_total",  # zero-crossing rate — proxy of temporal signal complexity
  "temp_het",   # temporal heterogeneity of amplitude envelope (windowed RMS var)
  # ── Band amplitude modulation depth ────────────────────────────────────────────
  # am_* captures HOW STRONGLY each flux oscillates within its band across the year.
  # This is distinct from mean band energy: a site with strong GPP seasonality
  # will show high am_gpp regardless of absolute GPP magnitude.
  "am_gpp", "am_reco", "am_evi",
  # ── Spectral centroids (frequency centre of mass, not energy) ─────────────────
  "c_gpp", "c_reco",
  # ── Acoustic GPP/RECO ratio per phenological period ───────────────────────────
  # Emergent: ratio of two encoded bands, windowed by acoustic phenology.
  # Asks "what is the C-balance as expressed in the artifact during each phase?"
  # No direct flux equivalent because the windowing is acoustically derived.
  "gpp_reco_annual",   # PROTECTED: annual acoustic carbon balance ratio
  "gpp_reco_dormancy", "gpp_reco_growth", "gpp_reco_plateau", "gpp_reco_decline",
  # ── Inter-band phonophenological lags — genuinely novel ───────────────────────
  # Asks: does the GPP band reach its seasonal onset/peak/end earlier or later
  # than the RECO band in the acoustic artifact?
  # No direct flux equivalent: GPP and RECO seasonality are typically compared
  # at annual resolution, not as timing offsets within the same encoded signal.
  "lag_sos_reco_gpp", "lag_eos_reco_gpp", "lag_mat_reco_gpp"
)

feat_ok_L2 <- intersect(pca_features_L2, names(site_metrics_L2))
mat_l2 <- as.matrix(site_metrics_L2[, feat_ok_L2])
rownames(mat_l2) <- site_metrics_L2$site

# Impute column means; drop zero-variance
mat_l2 <- apply(mat_l2, 2, function(x) {
  x[!is.finite(x)] <- mean(x[is.finite(x)])
  x
})
keep_l2 <- apply(mat_l2, 2, function(x) {
  v <- var(x, na.rm = TRUE); !is.na(v) && v > 1e-10
})
mat_l2 <- mat_l2[, keep_l2, drop = FALSE]

# Collinearity filter (Dormann et al. 2013, |r| ≤ 0.85)
protected_l2 <- intersect(PCA_PROTECTED_L2, colnames(mat_l2))
removed_l2   <- character(0)
repeat {
  cm <- cor(mat_l2, use = "pairwise.complete.obs"); diag(cm) <- 0
  cm[protected_l2, ] <- 0; cm[, protected_l2] <- 0
  if (max(abs(cm), na.rm = TRUE) <= 0.85) break
  drop <- names(which.max(colMeans(abs(cm), na.rm = TRUE)))
  if (drop %in% protected_l2) break
  removed_l2 <- c(removed_l2, drop)
  mat_l2 <- mat_l2[, colnames(mat_l2) != drop, drop = FALSE]
}
cat(sprintf("Features retained: %d (removed: %s)\n",
            ncol(mat_l2),
            if (length(removed_l2)) paste(removed_l2, collapse=", ") else "none"))

pca_l2   <- prcomp(mat_l2, scale. = TRUE, center = TRUE)
var_e_l2 <- summary(pca_l2)$importance[2, ] * 100
for (k in seq_len(min(4L, length(var_e_l2))))
  cat(sprintf("  PC%d: %5.1f%%  cum: %5.1f%%\n", k, var_e_l2[k], cumsum(var_e_l2)[k]))

scores_l2 <- as.data.frame(pca_l2$x)
scores_l2$site <- site_metrics_L2$site

# Biplot
rot_l2 <- as.data.frame(pca_l2$rotation[, 1:2])
rot_l2$variable  <- rownames(rot_l2)
rot_l2$magnitude <- sqrt(rot_l2$PC1^2 + rot_l2$PC2^2)
rot_l2 <- head(rot_l2[order(rot_l2$magnitude, decreasing = TRUE), ],
               min(14L, nrow(rot_l2)))

sc_rng <- max(abs(scores_l2[, c("PC1","PC2")]), na.rm = TRUE)
ld_rng <- max(abs(rot_l2[,  c("PC1","PC2")]), na.rm = TRUE)
sf_l2  <- sc_rng / ld_rng * 0.70
rot_l2$PC1s <- rot_l2$PC1 * sf_l2
rot_l2$PC2s <- rot_l2$PC2 * sf_l2

p_biplot_l2 <- ggplot() +
  geom_segment(data = rot_l2, aes(x=0, y=0, xend=PC1s, yend=PC2s),
               arrow = arrow(length=unit(0.18,"cm"), type="closed"),
               colour = "#e76f51", linewidth = 0.55, alpha = 0.8) +
  geom_text_repel(data = rot_l2, aes(x=PC1s, y=PC2s, label=variable),
                  colour = "#e76f51", size = 2.7, fontface = "italic",
                  max.overlaps = 25, box.padding = 0.35) +
  geom_point(data = scores_l2, aes(x=PC1, y=PC2), size = 4, colour="#264653") +
  geom_text_repel(data = scores_l2, aes(x=PC1, y=PC2, label=site),
                  colour = "grey20", size = 3.2, fontface = "bold",
                  max.overlaps = 25, box.padding = 0.4) +
  labs(title    = "L2 PCA Biplot — Acoustic Metrics (WAV phenology)",
       subtitle = sprintf("PC1=%.1f%%  |  PC2=%.1f%%", var_e_l2[1], var_e_l2[2]),
       x = sprintf("PC1 (%.1f%%)", var_e_l2[1]),
       y = sprintf("PC2 (%.1f%%)", var_e_l2[2])) +
  theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank())
print(p_biplot_l2)

# ══════════════════════════════════════════════════════════════════════════════
# 5. SAVE OUTPUTS
# ══════════════════════════════════════════════════════════════════════════════
cat("\n══ SAVING OUTPUTS ══\n")
write.csv(site_metrics_L2, file.path(OUT_DIR, "metriche_acustiche.csv"),      row.names = FALSE)
write.csv(per_ring,        file.path(OUT_DIR, "per_ring_metrics.csv"),         row.names = FALSE)
write.csv(scores_l2,       file.path(OUT_DIR, "pca_acustiche_scores.csv"),     row.names = FALSE)

cat(sprintf("metriche_acustiche.csv   — %d sites × %d features\n",
            nrow(site_metrics_L2), ncol(site_metrics_L2) - 1))
cat(sprintf("per_ring_metrics.csv     — %d rows (%d sites × %d rings)\n",
            nrow(per_ring), length(sites), RINGS))
cat(sprintf("pca_acustiche_scores.csv — %d sites × %d PCs\n",
            nrow(scores_l2), ncol(scores_l2) - 1))
cat("\n══ SCRIPT 02 COMPLETE ══\n")

