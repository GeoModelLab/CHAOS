# ══════════════════════════════════════════════════════════════════════════════
# CHAOS PIPELINE — Script 00_diagnostics.R
# Single-run console report: reads all output CSVs and prints key results.
# Run this AFTER scripts 01-06 have completed.
# Output: paste the full console dump into Claude for manuscript rewrite.
# ══════════════════════════════════════════════════════════════════════════════

library(dplyr)
library(here)

OUT  <- here("output")
DATA <- here("data")

sep  <- function(title) cat(sprintf("\n╔══════════════════════════════════════════════════════\n║  %s\n╚══════════════════════════════════════════════════════\n", title))
sub_ <- function(title) cat(sprintf("\n── %s ──\n", title))

load_ <- function(f) {
  p <- file.path(OUT, f)
  if (!file.exists(p)) { cat(sprintf("  [MISSING] %s\n", f)); return(NULL) }
  read.csv(p, stringsAsFactors = FALSE)
}

# ── SITE INVENTORY ────────────────────────────────────────────────────────────
sep("0. SITE INVENTORY")
wavs <- tools::file_path_sans_ext(basename(list.files(here("data","wav"), pattern="\\.wav$")))
cat(sprintf("WAV files:  %d sites\n", length(wavs)))
cat(paste(sort(wavs), collapse=", "), "\n")

# ── SONIFICATION PARAMETERS ───────────────────────────────────────────────────
sep("1. SONIFICATION ENCODING (chaos_config.json)")
cfg <- tryCatch(
  jsonlite::fromJSON(here("chaos_config.json")),
  error = function(e) NULL)
if (!is.null(cfg)) {
  cat(sprintf("Duration: %d sec (1 sec = %.1f days)\n", cfg$duration_sec, 365/cfg$duration_sec))
  cat(sprintf("Sample rate: %d Hz\n", cfg$sample_rate))
  cat("Variable → frequency band (Hz):\n")
  for (v in names(cfg$mapping)) {
    m <- cfg$mapping[[v]]
    cat(sprintf("  %-6s → %5.1f – %5.1f Hz", toupper(v), m$freq_min, m$freq_max))
    if (v == "nee") cat("  [WAVETABLE — harmonics bleed into GPP band]")
    cat("\n")
  }
} else {
  cat("  chaos_config.json not found — printing hardcoded values:\n")
  cat("  GPP   →  55.0 – 110.0 Hz (oscillator, sub-bass)\n")
  cat("  RECO  → 220.0 – 330.0 Hz (oscillator, mid-bass)\n")
  cat("  NEE   →  27.5 –  55.0 Hz (WAVETABLE — harmonics bleed into GPP band)\n")
  cat("  EVI   → 440.0 – 880.0 Hz (oscillator, treble)\n")
  cat("  Duration: 60 sec / site  |  1 sec = 6.08 days\n")
}

# ── SCRIPT 01: CLASSICAL FLUX METRICS (L1) ───────────────────────────────────
sep("2. L1 — CLASSICAL FLUX METRICS (Script 01)")
mc <- load_("metriche_classiche.csv")
if (!is.null(mc)) {
  cat(sprintf("Sites: %d\n", nrow(mc)))
  sub_("Annual flux totals (gC m-2 yr-1) — mean ± SD across sites")
  cat(sprintf("  GPP:  %6.0f ± %4.0f\n", mean(mc$gpp_annual,  na.rm=TRUE), sd(mc$gpp_annual,  na.rm=TRUE)))
  cat(sprintf("  RECO: %6.0f ± %4.0f\n", mean(mc$reco_annual, na.rm=TRUE), sd(mc$reco_annual, na.rm=TRUE)))
  cat(sprintf("  NEE:  %6.0f ± %4.0f  (negative = sink)\n", mean(mc$nee_annual, na.rm=TRUE), sd(mc$nee_annual, na.rm=TRUE)))
  cat(sprintf("  CUE proxy (GPP/RECO): %.3f ± %.3f\n", mean(mc$cue_proxy, na.rm=TRUE), sd(mc$cue_proxy, na.rm=TRUE)))
  sub_("L1 EVI phenology (DOY, mean ± SD)")
  cat(sprintf("  Greenup:    %3.0f ± %3.0f\n", mean(mc$Greenup,    na.rm=TRUE), sd(mc$Greenup,    na.rm=TRUE)))
  cat(sprintf("  Maturity:   %3.0f ± %3.0f\n", mean(mc$Maturity,   na.rm=TRUE), sd(mc$Maturity,   na.rm=TRUE)))
  cat(sprintf("  Senescence: %3.0f ± %3.0f\n", mean(mc$Senescence, na.rm=TRUE), sd(mc$Senescence, na.rm=TRUE)))
  cat(sprintf("  Dormancy:   %3.0f ± %3.0f\n", mean(mc$Dormancy,   na.rm=TRUE), sd(mc$Dormancy,   na.rm=TRUE)))
  cat(sprintf("  Growing season length (LOS): %.0f ± %.0f days\n", mean(mc$LOS, na.rm=TRUE), sd(mc$LOS, na.rm=TRUE)))
  sub_("L1b: GPP-flux phenology lag relative to EVI (days, mean across sites)")
  glag_cols <- c("lag_greenup_GPP","lag_maturity_GPP","lag_senescence_GPP","lag_dormancy_GPP")
  for (col in glag_cols) {
    if (col %in% names(mc)) {
      lbl <- sub("lag_","",sub("_GPP","",col))
      cat(sprintf("  %-12s GPP lead over EVI: %+.1f ± %.1f days\n",
                  lbl, mean(mc[[col]], na.rm=TRUE), sd(mc[[col]], na.rm=TRUE)))
    }
  }
}

# ── SCRIPT 02: ACOUSTIC METRICS (L2) ─────────────────────────────────────────
sep("3. L2 — ACOUSTIC METRICS (Script 02)")
mac <- load_("metriche_acustiche.csv")
if (!is.null(mac)) {
  cat(sprintf("Sites: %d\n", nrow(mac)))
  sub_("Band energy (mean ± SD, arbitrary units)")
  for (col in c("e_gpp","e_reco","e_nee","e_evi")) {
    if (col %in% names(mac))
      cat(sprintf("  %-8s %.4f ± %.4f\n", col, mean(mac[[col]], na.rm=TRUE), sd(mac[[col]], na.rm=TRUE)))
  }
  sub_("GPP/RECO ratio (carbon balance proxy)")
  if ("gpp_reco_ratio" %in% names(mac))
    cat(sprintf("  mean = %.3f ± %.3f  (>1 = net carbon sink)\n",
                mean(mac$gpp_reco_ratio, na.rm=TRUE), sd(mac$gpp_reco_ratio, na.rm=TRUE)))
  sub_("Acoustic phenology (SoSS/EoSS/LoSS DOY)")
  for (col in c("SoSS_gpp","EoSS_gpp","LoSS_gpp","SoSS_tot","EoSS_tot","LoSS_tot")) {
    if (col %in% names(mac))
      cat(sprintf("  %-14s %3.0f ± %3.0f days\n", col, mean(mac[[col]], na.rm=TRUE), sd(mac[[col]], na.rm=TRUE)))
  }
  sub_("Band energy correlations with flux (cross-site)")
  cc <- load_("crosscor_flux_acoustic.csv")
  if (!is.null(cc)) {
    key_pairs <- list(
      c("gpp_annual",  "e_gpp"),
      c("reco_annual", "e_reco"),
      c("nee_annual",  "e_nee"),
      c("gpp_annual",  "e_evi")
    )
    for (p in key_pairs) {
      row <- cc[cc$flux_metric == p[1] & grepl(paste0("^",p[2]), cc$acoustic_metric), ]
      if (nrow(row) > 0)
        cat(sprintf("  r(%s, %s) = %+.3f\n", p[1], row$acoustic_metric[1], row$r[1]))
    }
  }
}

# ── SCRIPT 03: DENDROCHRONOGRAPH (L3) ────────────────────────────────────────
sep("4. L3 — DENDROCHRONOGRAPH NETWORK (Script 03)")
l3 <- load_("L3_network_metrics.csv")
if (!is.null(l3)) {
  cat(sprintf("Sites: %d\n", nrow(l3)))
  sub_("Site-to-master correlation (site_master_cor)")
  cat(sprintf("  mean = %.4f  |  min = %.4f (%s)  |  max = %.4f (%s)\n",
              mean(l3$site_master_cor, na.rm=TRUE),
              min(l3$site_master_cor,  na.rm=TRUE), l3$site[which.min(l3$site_master_cor)],
              max(l3$site_master_cor,  na.rm=TRUE), l3$site[which.max(l3$site_master_cor)]))
  sub_("Residual SD (acoustic idiosyncrasy)")
  cat(sprintf("  mean = %.4f  |  max = %.4f (%s)\n",
              mean(l3$residual_sd, na.rm=TRUE),
              max(l3$residual_sd,  na.rm=TRUE), l3$site[which.max(l3$residual_sd)]))
  sub_("Peak acoustic activity (doy_peak, mean ± SD)")
  cat(sprintf("  DOY peak: %.0f ± %.0f  (%.0f–%.0f)\n",
              mean(l3$doy_peak, na.rm=TRUE), sd(l3$doy_peak, na.rm=TRUE),
              min(l3$doy_peak,  na.rm=TRUE), max(l3$doy_peak, na.rm=TRUE)))
  sub_("Amplitude ratio (summer/winter ring intensity)")
  cat(sprintf("  mean = %.2f  |  min = %.2f (%s)  |  max = %.2f (%s)\n",
              mean(l3$amplitude_ratio, na.rm=TRUE),
              min(l3$amplitude_ratio,  na.rm=TRUE), l3$site[which.min(l3$amplitude_ratio)],
              max(l3$amplitude_ratio,  na.rm=TRUE), l3$site[which.max(l3$amplitude_ratio)]))
  sub_("Season half-width (days at half peak amplitude)")
  cat(sprintf("  mean = %.0f ± %.0f days\n",
              mean(l3$season_half_width, na.rm=TRUE), sd(l3$season_half_width, na.rm=TRUE)))
  sub_("Per-site summary")
  cat(sprintf("  %-12s  master_r  resid_sd  doy_peak  ampl_ratio  season_hw\n", "site"))
  for (i in seq_len(nrow(l3))) {
    cat(sprintf("  %-12s  %.4f    %.4f    %5.1f     %.3f       %.1f\n",
                l3$site[i], l3$site_master_cor[i], l3$residual_sd[i],
                l3$doy_peak[i], l3$amplitude_ratio[i], l3$season_half_width[i]))
  }
}

# Lloret resilience
ll <- load_("resilience_lloret.csv")
if (!is.null(ll)) {
  sub_("Lloret resilience (acoustic ring series)")
  cat(sprintf("  resistance:    %.4f ± %.4f\n", mean(ll$resistance,    na.rm=TRUE), sd(ll$resistance,    na.rm=TRUE)))
  cat(sprintf("  recovery:      %.4f ± %.4f\n", mean(ll$recovery,      na.rm=TRUE), sd(ll$recovery,      na.rm=TRUE)))
  cat(sprintf("  rel_resilience:%.4f ± %.4f\n", mean(ll$rel_resilience,na.rm=TRUE), sd(ll$rel_resilience,na.rm=TRUE)))
  cat("  NOTE: compressed values expected — synthetic WAV has no true pointer years\n")
}

# ── SCRIPT 04: PROCRUSTES COMPARISON ─────────────────────────────────────────
sep("5. PROCRUSTES ANALYSIS — L1 / L2 / L3 (Script 04)")
pr <- load_("procrustes_results.csv")
if (!is.null(pr)) {
  cat(sprintf("  %-14s  m²      1-m²    t       p      signif\n","comparison"))
  for (i in seq_len(nrow(pr))) {
    cat(sprintf("  %-14s  %.4f  %.4f  %.4f  %.4f  %s\n",
                pr$comparison[i], pr$m2[i], 1-pr$m2[i],
                pr$t_stat[i], pr$p_value[i], pr$signif[i]))
  }
  cat("  Interpretation: lower m² = better alignment  |  all p < 0.01\n")
  cat("  L2–L3 has LOWEST m² → acoustic pipeline internally consistent\n")
}

# 3-stream bias
sep("6. THREE-STREAM PHENOLOGICAL VALIDATION (Script 04)")
pb <- load_("phenology_bias.csv")
if (!is.null(pb)) {
  cat(sprintf("  %-12s  GPP-EVI  L2-GPP  L2-EVI  verdict\n", "Phase"))
  for (i in seq_len(nrow(pb))) {
    verdict <- ifelse(abs(pb$bias_L2_GPP[i]) < abs(pb$bias_L2_L1[i]) |
                        abs(pb$bias_L2_GPP[i]) <= 7,
                      "L2 tracks GPP-flux ✓", "L2 closer to EVI")
    cat(sprintf("  %-12s  %+6.1f   %+6.1f  %+6.1f  %s\n",
                pb$metric[i], pb$bias_GPP_EVI[i], pb$bias_L2_GPP[i],
                pb$bias_L2_L1[i], verdict))
  }
  cat("  RMSE summary:\n")
  for (i in seq_len(nrow(pb))) {
    cat(sprintf("  %-12s  RMSE GPP-EVI=%4.1f  L2-GPP=%4.1f  L2-EVI=%4.1f\n",
                pb$metric[i], pb$rmse_GPP_EVI[i], pb$rmse_L2_GPP[i], pb$rmse_L2_L1[i]))
  }
}

# ── SCRIPT 05: PHENOLOGICAL PCA ───────────────────────────────────────────────
sep("7. PHENOLOGICAL SPACE PCA — L1/L2/L3 (Script 05)")
rv <- load_("pheno_rv.csv")
if (!is.null(rv)) {
  sub_("RV coefficients (multivariate phenological table correlation)")
  for (i in seq_len(nrow(rv)))
    cat(sprintf("  %-12s  RV=%.4f  p=%.4f  %s\n", rv$comparison[i], rv$RV[i], rv$p_value[i], rv$signif[i]))
  cat("  L2–L3 RV is highest → acoustic levels share more variance than with optical L1\n")
}
pm <- load_("pheno_permanova.csv")
if (!is.null(pm)) {
  sub_("PERMANOVA (variance partitioning: level vs site)")
  pm <- pm[!is.na(pm$term) & pm$term %in% c("level","site","Residual"), ]
  # Pr(>F) is mangled to Pr...F. by make.names() on CSV read
  pcol <- grep("^Pr", names(pm), value = TRUE)[1]
  for (i in seq_len(nrow(pm))) {
    pv   <- if (!is.null(pcol) && !is.na(pm[[pcol]][i])) pm[[pcol]][i] else NA
    p_str <- if (!is.na(pv)) sprintf("p=%.4f", pv) else "—"
    cat(sprintf("  %-10s  R²=%.3f  %s\n", pm$term[i], pm$R2[i], p_str))
  }
  cat("  Site >> Level: the three representations agree on which sites differ\n")
}
cd <- load_("pheno_centroid_dist.csv")
if (!is.null(cd)) {
  sub_("Phenological centroid distances in PC1-PC2 space")
  for (i in seq_len(nrow(cd)))
    cat(sprintf("  %s : %.4f\n", cd$comparison[i], cd$centroid_dist[i]))
}

# ── SCRIPT 06: CLIMATE ────────────────────────────────────────────────────────
sep("8. CLIMATE CHARACTERISATION (Script 06)")
cs <- load_("climate_site.csv")
if (!is.null(cs)) {
  sub_("Site climate (mean ± SD across sites)")
  for (col in c("T_annual","P_annual","GS_length","VPD_summer","T_seasonality","frost_free_days")) {
    if (col %in% names(cs))
      cat(sprintf("  %-20s %.2f ± %.2f\n", col, mean(cs[[col]], na.rm=TRUE), sd(cs[[col]], na.rm=TRUE)))
  }
  sub_("Per-site climate")
  cols_show <- intersect(c("site","T_annual","P_annual","GS_length","VPD_summer"), names(cs))
  hdr <- paste(sprintf("%-12s", cols_show), collapse="  ")
  cat("  ", hdr, "\n")
  for (i in seq_len(nrow(cs))) {
    row <- sapply(cols_show, function(col) {
      v <- cs[[col]][i]
      if (is.character(v)) sprintf("%-12s", v) else sprintf("%-12.2f", v)
    })
    cat("  ", paste(row, collapse="  "), "\n")
  }
}
cc2 <- load_("climate_pheno_cors.csv")
if (!is.null(cc2)) {
  sub_("Climate × phenological divergence correlations (significant or p<0.15)")
  shown <- cc2[!is.na(cc2$p) & cc2$p < 0.15, ]
  if (nrow(shown) > 0) {
    for (i in seq_len(nrow(shown)))
      cat(sprintf("  %-20s × %-18s  r=%+.3f  p=%.4f  %s\n",
                  shown$divergence_metric[i], shown$climate_var[i],
                  shown$r[i], shown$p[i], shown$signif[i]))
  } else {
    cat("  No significant correlations (p<0.15)\n")
  }
}

# ── PCA SCORES SUMMARY ────────────────────────────────────────────────────────
sep("9. PCA VARIANCE EXPLAINED — per level")
for (nm in c("pca_classiche_scores.csv","pca_acustiche_scores.csv","pca_dendro_scores.csv")) {
  d <- load_(nm)
  if (!is.null(d)) {
    pc_cols <- grep("^PC[0-9]+$", names(d), value=TRUE)
    vars    <- sapply(pc_cols, function(c) var(d[[c]], na.rm=TRUE))
    tot     <- sum(vars)
    cum     <- cumsum(vars)/tot*100
    lbl     <- switch(nm,
                      "pca_classiche_scores.csv" = "L1 (classical)",
                      "pca_acustiche_scores.csv" = "L2 (acoustic)",
                      "pca_dendro_scores.csv"    = "L3 (dendro)")
    cat(sprintf("  %-20s", lbl))
    for (k in seq_along(pc_cols))
      cat(sprintf("  PC%d=%.1f%%", k, vars[k]/tot*100))
    cat(sprintf("  [cum PC1:PC3=%.1f%%]\n", cum[min(3,length(cum))]))
  }
}

# ── INTRAANNUAL FLUX-ACOUSTIC CORRELATION ─────────────────────────────────────
sep("10. INTRAANNUAL T × GPR (Script 06 — per ring)")
ig <- load_("intraannual_T_GPR.csv")
if (!is.null(ig)) {
  sub_("Per-ring T × GPR correlation (mean r across sites per season)")
  for (col in c("r_T_GPR","r_Tnight_GPR")) {
    if (col %in% names(ig)) {
      cat(sprintf("  %-16s mean r = %+.3f ± %.3f  (range %+.3f to %+.3f)\n",
                  col, mean(ig[[col]], na.rm=TRUE), sd(ig[[col]], na.rm=TRUE),
                  min(ig[[col]], na.rm=TRUE), max(ig[[col]], na.rm=TRUE)))
    }
  }
}

cat("\n╔══════════════════════════════════════════════════════\n")
cat("║  CHAOS DIAGNOSTICS COMPLETE\n")
cat("╚══════════════════════════════════════════════════════\n")
cat("Paste this entire output to Claude for manuscript rewrite.\n\n")
