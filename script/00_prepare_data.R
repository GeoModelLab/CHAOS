# ══════════════════════════════════════════════════════════════════════════════
# CHAOS PIPELINE — Script 00: Data Preparation
# "Carbon Harmonics Across Organic Signals"
#
# Purpose:
#   Load raw multi-site eddy covariance flux data, apply a two-stage quality
#   screening procedure, and produce climatological means (pixel × DOY × hour)
#   ready for sonification and downstream analysis.
#
#   Stage 1 — Year-level screening:
#     Entire site-years are excluded if they fail internal consistency checks
#     on the daytime growing-season subset (DOY 60–330, hour 6–20).
#     Criteria follow Pastorello et al. (2020) FLUXNET2015 quality framework:
#       (a) ≥ FRAC_GPP_MIN  of daytime observations have GPP  > 0
#       (b) ≥ FRAC_RECO_MIN of daytime observations have RECO > 0
#       (c) ≥ N_OBS_MIN valid paired observations per site-year
#
#   Stage 2 — Cell-level screening:
#     Within the climatological mean (one value per pixel × DOY × hour),
#     cells built from fewer than N_YEARS_CELL years are set to NA and
#     excluded from output. This prevents unreliable multi-year averages
#     driven by 1–2 anomalous site-years that survived Stage 1.
#
# Input:
#   data/df_breath.rds   — raw RDS from the BREATH model output
#                          (filter: source=="Tower", parameterization=="fix",
#                           circadian=="off")
#
# Outputs:
#   data/fluxes/<pixel>.csv          — per-site climatological means
#                                      (format expected by Script 01)
#   output/valid_years.csv           — site-years retained after Stage 1
#   data/fluxes_ranges_multisite.csv — global flux ranges for sonification
#                                      normalisation (columns: GPP/RECO/NEE
#                                      hourly+daily ranges + diurnal CVs)
#   output/data_screening_report.txt — reproducible audit trail for paper
#
# Column units in output CSVs:
#   GPP_mean, RECO_mean, NEE_mean : μmol CO₂ m⁻² s⁻¹
#   EVI_mean                      : dimensionless (MODIS MOD13Q1)
#   EVI_cv                        : inter-annual CV of EVI (SD / mean)
#   n_anni                        : number of valid years in each cell mean
#
# References:
#   Pastorello et al. (2020) Sci. Data 7:225  [FLUXNET2015 quality tiers]
#   Reichstein et al. (2005) GCB 11:1424–1439 [partitioning standards]
#   Falge et al. (2002) Agr. For. Meteorol. 113:75–90 [gap-filling policy]
#
# Usage:
#   Open CHAOS.Rproj in RStudio. Place df_breath.rds in data/.
#   Source this script before running Scripts 01–04.
# ══════════════════════════════════════════════════════════════════════════════

library(dplyr)
library(tidyr)
library(readr)
library(data.table)
library(here)

# ══════════════════════════════════════════════════════════════════════════════
# 0. CONFIGURATION
# ══════════════════════════════════════════════════════════════════════════════

# ── Stage 1: year-level quality thresholds ────────────────────────────────────
# Applied on daytime growing-season obs: DOY [GS_DOY_MIN, GS_DOY_MAX],
# hour [GS_HOUR_MIN, GS_HOUR_MAX].
# Growing season window is derived per site from the climatological EVI profile
# (White et al. 1997 RSE; Zhang et al. 2003 RSE).
# EVI_FRAC: fraction of seasonal EVI amplitude above the winter baseline
# that defines the active-photosynthesis window.
# 0.25 = 25% amplitude — inclusive threshold capturing shoulder seasons.
EVI_FRAC      <- 0.25

# Fixed fallback window used only if EVI is entirely missing for a site.
GS_DOY_FALLBACK_MIN <- 91L
GS_DOY_FALLBACK_MAX <- 273L
GS_HOUR_MIN   <- 6L     # daytime start (inclusive)
GS_HOUR_MAX   <- 20L    # daytime end   (inclusive)

FRAC_GPP_MIN  <- 0.80   # min fraction of daytime-GS obs with GPP  > 0
FRAC_RECO_MIN <- 0.95   # min fraction of daytime-GS obs with RECO > 0
N_OBS_MIN     <- 500L   # min number of paired valid obs per site-year

# ── Stage 2: cell-level threshold ─────────────────────────────────────────────
# Climatological cells (pixel × DOY × hour) built from fewer than this many
# valid years are set to NA in the output.
N_YEARS_CELL  <- 3L

# ── Minimum total valid years to retain a site ────────────────────────────────
MIN_VALID_YEARS <- 15L

# ── Input / output ────────────────────────────────────────────────────────────
RAW_RDS  <- here("data", "df_breath.rds")
FLUX_DIR <- here("data", "fluxes")
OUT_DIR  <- here("output")

dir.create(FLUX_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(OUT_DIR,  recursive = TRUE, showWarnings = FALSE)

# Open report file for paper audit trail
report_path <- file.path(OUT_DIR, "data_screening_report.txt")
rpt <- file(report_path, open = "wt")
rpt_cat <- function(...) {
  msg <- paste0(...)
  cat(msg, "\n")
  writeLines(msg, rpt)
}

rpt_cat("CHAOS — Data screening report")
rpt_cat("Generated: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S"))
rpt_cat(paste(rep("═", 60), collapse = ""))

# ══════════════════════════════════════════════════════════════════════════════
# 1. LOAD AND FILTER RAW DATA
# ══════════════════════════════════════════════════════════════════════════════

cat("══ LOADING DATA ══\n")
stopifnot(file.exists(RAW_RDS))
df_raw <- readRDS(RAW_RDS)

# Retain only the target model configuration
df_raw <- df_raw |>
  filter(
    source           == "Tower",
    parameterization == "fix",
    circadian        == "off"
  )

cat(sprintf("Raw observations after filter: %d | Sites: %d | Years: %d–%d\n",
            nrow(df_raw),
            n_distinct(df_raw$pixel),
            min(df_raw$year, na.rm = TRUE),
            max(df_raw$year, na.rm = TRUE)))

rpt_cat("\n[1] Raw data (Tower / fix / circadian-off)")
rpt_cat(sprintf("    Observations : %d", nrow(df_raw)))
rpt_cat(sprintf("    Sites        : %d", n_distinct(df_raw$pixel)))
rpt_cat(sprintf("    Years        : %d–%d",
                min(df_raw$year), max(df_raw$year)))

# ── Column selection and unit harmonisation ────────────────────────────────────
# RECO is bounded to ≥ 0 here (ecosystem respiration cannot be negative).
# GPP is left as-is at this stage; non-positive values during daytime are
# handled by the quality filter below rather than by silent truncation.
# NEE is recomputed from the quality-controlled GPP and RECO to ensure
# internal consistency: NEE = RECO − GPP.
df <- df_raw |>
  select(pixel, year, doy, hour, GPP, RECO, NEE, reference) |>
  rename(EVI = reference) |>
  mutate(
    pixel = as.character(pixel),
    year  = as.integer(year),
    doy   = as.integer(doy),
    hour  = as.integer(hour),
    GPP   = as.numeric(GPP),
    RECO  = pmax(as.numeric(RECO), 0),    # RECO ≥ 0 by definition
    EVI   = as.numeric(EVI)
  ) |>
  # Recompute NEE for internal consistency after RECO truncation
  mutate(NEE = RECO - GPP) |>
  filter(doy >= 1L, doy <= 365L)

# ══════════════════════════════════════════════════════════════════════════════
# 2. STAGE 1 — YEAR-LEVEL QUALITY SCREENING
# ══════════════════════════════════════════════════════════════════════════════

cat("══ EVI-BASED PHENOLOGICAL WINDOWS ══\n")

# Derive site-level SOS/EOS from the multi-year mean EVI seasonal profile.
# Using climatological (not year-specific) EVI prevents anomalous windows
# in years with cloud-contaminated MODIS data.
#
# Method (White et al. 1997):
#   baseline  = 5th-percentile of climatological EVI (winter minimum)
#   amplitude = max(EVI_clim) - baseline
#   threshold = baseline + EVI_FRAC * amplitude
#   SOS = first DOY (DOY < 200) where EVI_clim >= threshold
#   EOS = last  DOY (DOY > 180) where EVI_clim >= threshold

evi_clim <- df |>
  filter(!is.na(EVI)) |>
  group_by(pixel, doy) |>
  summarise(EVI_clim = mean(EVI, na.rm = TRUE), .groups = "drop")

evi_windows <- evi_clim |>
  group_by(pixel) |>
  summarise(
    EVI_base  = quantile(EVI_clim, 0.05, na.rm = TRUE),
    EVI_peak  = max(EVI_clim, na.rm = TRUE),
    EVI_thr   = EVI_base + EVI_FRAC * (EVI_peak - EVI_base),
    SOS = {
      d <- doy[EVI_clim >= EVI_thr[1] & doy < 200]
      if (length(d) > 0L) as.integer(min(d)) else GS_DOY_FALLBACK_MIN
    },
    EOS = {
      d <- doy[EVI_clim >= EVI_thr[1] & doy > 180]
      if (length(d) > 0L) as.integer(max(d)) else GS_DOY_FALLBACK_MAX
    },
    .groups = "drop"
  )

cat("  EVI-derived growing season windows (SOS–EOS):\n")
for (i in seq_len(nrow(evi_windows)))
  cat(sprintf("    %-12s  SOS=DOY %3d  EOS=DOY %3d  (length=%d days)\n",
              evi_windows$pixel[i],
              evi_windows$SOS[i], evi_windows$EOS[i],
              evi_windows$EOS[i] - evi_windows$SOS[i]))

rpt_cat(sprintf("\n[2a] EVI-derived phenological windows (EVI_FRAC = %.2f)", EVI_FRAC))
for (i in seq_len(nrow(evi_windows)))
  rpt_cat(sprintf("      %-12s  SOS=DOY %3d  EOS=DOY %3d",
                  evi_windows$pixel[i],
                  evi_windows$SOS[i], evi_windows$EOS[i]))

# Save EVI windows so downstream scripts (01–03) can load them without
# re-deriving — prevents any inconsistency between pipeline stages.
EVI_WIN_FILE <- file.path(OUT_DIR, "evi_windows.csv")
write_csv(evi_windows, EVI_WIN_FILE)
cat(sprintf("  EVI windows saved to: %s\n", EVI_WIN_FILE))

# Join windows onto the main data for use in quality screening
df <- df |> left_join(evi_windows |> select(pixel, SOS, EOS), by = "pixel")

cat("══ STAGE 1: YEAR-LEVEL SCREENING ══\n")

# Evaluate quality metrics within each site's EVI-defined active season.
# This avoids penalising boreal sites (e.g. CA-Oas) where GPP is
# legitimately zero during snow-covered shoulder months outside their
# shorter growing season.
year_quality <- df |>
  filter(
    doy  >= SOS, doy  <= EOS,
    hour >= GS_HOUR_MIN, hour <= GS_HOUR_MAX
  ) |>
  group_by(pixel, year) |>
  summarise(
    frac_gpp_pos  = mean(GPP  > 0,  na.rm = TRUE),
    frac_reco_pos = mean(RECO > 0,  na.rm = TRUE),
    n_obs         = sum(!is.na(GPP) & !is.na(RECO)),
    mean_gpp_gs   = mean(GPP[GPP > 0],  na.rm = TRUE),  # mean of valid GPP only
    mean_reco_gs  = mean(RECO, na.rm = TRUE),
    .groups = "drop"
  )

# ── Diagnostic: inspect any site at risk before applying thresholds ──────────
# Change DIAG_SITE to any pixel you want to interrogate.
DIAG_SITE <- "CA-Oas"

if (DIAG_SITE %in% year_quality$pixel) {
  cat(sprintf("\n── Diagnostic for %s ──\n", DIAG_SITE))
  diag_df <- year_quality |>
    filter(pixel == DIAG_SITE) |>
    arrange(year) |>
    mutate(
      pass_gpp  = frac_gpp_pos  >= FRAC_GPP_MIN,
      pass_reco = frac_reco_pos >= FRAC_RECO_MIN,
      pass_nobs = n_obs         >= N_OBS_MIN,
      PASS      = pass_gpp & pass_reco & pass_nobs
    )
  print(as.data.frame(diag_df), digits = 3)
  cat(sprintf(
    "  Thresholds: GPP_frac≥%.2f  RECO_frac≥%.2f  n_obs≥%d\n",
    FRAC_GPP_MIN, FRAC_RECO_MIN, N_OBS_MIN))
  cat(sprintf("  Years passing: %d / %d\n\n",
              sum(diag_df$PASS), nrow(diag_df)))
} else {
  cat(sprintf("\n[diag] %s not found in data.\n\n", DIAG_SITE))
}

# Apply thresholds
valid_years <- year_quality |>
  filter(
    frac_gpp_pos  >= FRAC_GPP_MIN,
    frac_reco_pos >= FRAC_RECO_MIN,
    n_obs         >= N_OBS_MIN
  )

excluded_years <- anti_join(year_quality, valid_years, by = c("pixel", "year"))

rpt_cat("\n[2] Stage 1 — Year-level screening")
rpt_cat(sprintf("    Criteria (site-specific EVI window, hour %d–%d):",
                GS_HOUR_MIN, GS_HOUR_MAX))
rpt_cat(sprintf("      (a) GPP  > 0 in ≥ %.0f%% of observations", FRAC_GPP_MIN  * 100))
rpt_cat(sprintf("      (b) RECO > 0 in ≥ %.0f%% of observations", FRAC_RECO_MIN * 100))
rpt_cat(sprintf("      (c) ≥ %d valid paired observations",        N_OBS_MIN))
rpt_cat(sprintf("    Site-years evaluated : %d", nrow(year_quality)))
rpt_cat(sprintf("    Site-years retained  : %d", nrow(valid_years)))
rpt_cat(sprintf("    Site-years excluded  : %d", nrow(excluded_years)))

if (nrow(excluded_years) > 0) {
  rpt_cat("\n    Excluded site-years:")
  for (i in seq_len(nrow(excluded_years))) {
    r <- excluded_years[i, ]
    rpt_cat(sprintf("      %s %d  [GPP_frac=%.2f, RECO_frac=%.2f, n_obs=%d]",
                    r$pixel, r$year,
                    r$frac_gpp_pos, r$frac_reco_pos, r$n_obs))
  }
}

# Valid years per site
valid_per_site <- valid_years |>
  count(pixel, name = "n_valid_years")

rpt_cat("\n    Valid years per site:")
for (i in seq_len(nrow(valid_per_site)))
  rpt_cat(sprintf("      %-12s %d years", valid_per_site$pixel[i],
                  valid_per_site$n_valid_years[i]))

# Sites with insufficient coverage after screening
sites_dropped <- valid_per_site |>
  filter(n_valid_years < MIN_VALID_YEARS) |>
  pull(pixel)

if (length(sites_dropped) > 0) {
  rpt_cat(sprintf("\n    Sites removed (< %d valid years): %s",
                  MIN_VALID_YEARS, paste(sites_dropped, collapse = ", ")))
  warning(sprintf("Sites removed due to insufficient valid years: %s",
                  paste(sites_dropped, collapse = ", ")))
}

# Apply filter: retain only observations from valid site-years
df_valid <- df |>
  semi_join(valid_years |> select(pixel, year), by = c("pixel", "year")) |>
  filter(!pixel %in% sites_dropped)

cat(sprintf("Observations after Stage 1: %d | Sites: %d\n",
            nrow(df_valid), n_distinct(df_valid$pixel)))

# Save valid year list for reproducibility
write_csv(valid_years, file.path(OUT_DIR, "valid_years.csv"))

# ══════════════════════════════════════════════════════════════════════════════
# 3. CLIMATOLOGICAL AVERAGING  (pixel × DOY × hour)
# ══════════════════════════════════════════════════════════════════════════════
# Each cell is the multi-year mean across valid years only.
# GPP remains untruncated here; pmax(GPP_mean, 0) is applied only in
# the sonification script to preserve negative values in diagnostic outputs.

cat("══ CLIMATOLOGICAL AVERAGING ══\n")

medie_sito <- df_valid |>
  group_by(pixel, doy, hour) |>
  summarise(
    GPP_mean  = mean(GPP,  na.rm = TRUE),
    RECO_mean = mean(RECO, na.rm = TRUE),
    NEE_mean  = mean(NEE,  na.rm = TRUE),
    EVI_mean  = mean(EVI,  na.rm = TRUE),
    # EVI_cv: inter-annual variability of EVI within each doy-hour cell
    EVI_cv    = sd(EVI, na.rm = TRUE) / abs(mean(EVI, na.rm = TRUE)),
    n_anni    = n_distinct(year),
    .groups   = "drop"
  )

# ══════════════════════════════════════════════════════════════════════════════
# 4. STAGE 2 — CELL-LEVEL SCREENING
# ══════════════════════════════════════════════════════════════════════════════
# Cells with fewer than N_YEARS_CELL valid years produce unreliable means
# (a single anomalous year can dominate). Set to NA rather than impute.

cat("══ STAGE 2: CELL-LEVEL SCREENING ══\n")

n_cells_before <- nrow(medie_sito)
n_sparse       <- sum(medie_sito$n_anni < N_YEARS_CELL)

medie_sito <- medie_sito |>
  mutate(across(
    c(GPP_mean, RECO_mean, NEE_mean, EVI_mean, EVI_cv),
    ~ if_else(n_anni < N_YEARS_CELL, NA_real_, .x)
  ))

rpt_cat("\n[3] Stage 2 — Cell-level screening")
rpt_cat(sprintf("    Min years per cell (N_YEARS_CELL) : %d", N_YEARS_CELL))
rpt_cat(sprintf("    Total pixel×DOY×hour cells        : %d", n_cells_before))
rpt_cat(sprintf("    Cells set to NA (< %d years)      : %d (%.1f%%)",
                N_YEARS_CELL, n_sparse, 100 * n_sparse / n_cells_before))

# Per-site summary of sparse cells
sparse_by_site <- medie_sito |>
  group_by(pixel) |>
  summarise(
    total_cells  = n(),
    sparse_cells = sum(n_anni < N_YEARS_CELL),
    pct_sparse   = round(100 * sparse_cells / total_cells, 1),
    .groups = "drop"
  )

rpt_cat("\n    Sparse cells by site:")
for (i in seq_len(nrow(sparse_by_site)))
  rpt_cat(sprintf("      %-12s  %d/%d cells sparse (%.1f%%)",
                  sparse_by_site$pixel[i],
                  sparse_by_site$sparse_cells[i],
                  sparse_by_site$total_cells[i],
                  sparse_by_site$pct_sparse[i]))

# ══════════════════════════════════════════════════════════════════════════════
# 5. GLOBAL RANGE SUMMARY (for sonification normalisation)
# ══════════════════════════════════════════════════════════════════════════════

cat("══ RANGE SUMMARY ══\n")

# For range computation GPP is floored to 0: negative multi-year means are
# numerical artefacts of averaging near-zero nighttime/winter values and must
# not set the sonification minimum below 0.
medie_range <- medie_sito |>
  mutate(GPP_mean = pmax(GPP_mean, 0))

# ── Hourly ranges ─────────────────────────────────────────────────────────────
range_hourly <- medie_range |>
  summarise(
    GPP_min_h  = min(GPP_mean,  na.rm = TRUE),
    GPP_max_h  = max(GPP_mean,  na.rm = TRUE),
    RECO_min_h = min(RECO_mean, na.rm = TRUE),
    RECO_max_h = max(RECO_mean, na.rm = TRUE),
    NEE_min_h  = min(NEE_mean,  na.rm = TRUE),
    NEE_max_h  = max(NEE_mean,  na.rm = TRUE)
  )

# ── Daily integrals (sum across 24 hours) ─────────────────────────────────────
df_doy <- medie_range |>
  group_by(pixel, doy) |>
  summarise(
    GPP_d  = sum(GPP_mean,  na.rm = TRUE),
    RECO_d = sum(RECO_mean, na.rm = TRUE),
    NEE_d  = sum(NEE_mean,  na.rm = TRUE),
    EVI_d  = mean(EVI_mean, na.rm = TRUE),
    .groups = "drop"
  )

range_doy <- df_doy |>
  summarise(
    GPP_min_d  = min(GPP_d,  na.rm = TRUE),
    GPP_max_d  = max(GPP_d,  na.rm = TRUE),
    RECO_min_d = min(RECO_d, na.rm = TRUE),
    RECO_max_d = max(RECO_d, na.rm = TRUE),
    NEE_min_d  = min(NEE_d,  na.rm = TRUE),
    NEE_max_d  = max(NEE_d,  na.rm = TRUE),
    EVI_min_d  = min(EVI_d,  na.rm = TRUE),
    EVI_max_d  = max(EVI_d,  na.rm = TRUE)
  )

# ── Diurnal CV per pixel-DOY, then global min/max ────────────────────────────
# cv_GPP, cv_RECO, cv_EVI = SD/|mean| across the 24 hourly values within
# each pixel-DOY. cv_NEE uses SD only (mean can be near zero, making CV
# undefined or explosive). EVI_cv is the inter-annual CV already in medie_sito.
cv_doy <- medie_range |>
  group_by(pixel, doy) |>
  summarise(
    cv_GPP  = sd(GPP_mean,  na.rm = TRUE) / abs(mean(GPP_mean,  na.rm = TRUE)),
    cv_RECO = sd(RECO_mean, na.rm = TRUE) / abs(mean(RECO_mean, na.rm = TRUE)),
    cv_NEE  = sd(NEE_mean,  na.rm = TRUE),   # SD, not ratio (NEE mean ≈ 0)
    cv_EVI  = mean(EVI_cv,  na.rm = TRUE),   # inter-annual EVI CV, averaged over hours
    .groups = "drop"
  )

range_cv <- cv_doy |>
  summarise(
    cv_GPP_min  = min(cv_GPP,  na.rm = TRUE),
    cv_GPP_max  = max(cv_GPP,  na.rm = TRUE),
    cv_RECO_min = min(cv_RECO, na.rm = TRUE),
    cv_RECO_max = max(cv_RECO, na.rm = TRUE),
    cv_NEE_min  = min(cv_NEE,  na.rm = TRUE),
    cv_NEE_max  = max(cv_NEE,  na.rm = TRUE),
    cv_EVI_min  = min(cv_EVI,  na.rm = TRUE),
    cv_EVI_max  = max(cv_EVI,  na.rm = TRUE)
  )

# ── Assemble and write ─────────────────────────────────────────────────────────
# Output goes to data/ (not output/) — this is the file consumed by the
# sonification pipeline. Column order matches fluxes_ranges_multisite.csv.
fluxes_ranges <- bind_cols(range_hourly, range_doy, range_cv)
print(fluxes_ranges)

RANGES_FILE <- here("data", "fluxes_ranges_multisite.csv")
write_csv(fluxes_ranges, RANGES_FILE)
cat(sprintf("Ranges written to: %s\n", RANGES_FILE))

# ══════════════════════════════════════════════════════════════════════════════
# 6. WRITE PER-SITE CSV FILES
# ══════════════════════════════════════════════════════════════════════════════
# One CSV per site, format expected by Script 01.
# Column order and names must not change — Scripts 01–03 depend on them.

cat("══ WRITING PER-SITE CSV FILES ══\n")

sites_out <- unique(medie_sito$pixel)

medie_sito |>
  # Rename to match Script 01 expectations (pixel, not site)
  rename(pixel = pixel) |>
  group_split(pixel) |>
  lapply(function(d) {
    px   <- unique(d$pixel)
    path <- file.path(FLUX_DIR, paste0(px, ".csv"))
    fwrite(d, path)
    invisible(path)
  })

cat(sprintf("Written %d site files to %s\n", length(sites_out), FLUX_DIR))

rpt_cat("\n[4] Output")
rpt_cat(sprintf("    Per-site CSV files : %d  →  %s", length(sites_out), FLUX_DIR))
rpt_cat(sprintf("    Sites retained     : %s", paste(sort(sites_out), collapse = ", ")))

# ══════════════════════════════════════════════════════════════════════════════
# 7. FINAL REPORT
# ══════════════════════════════════════════════════════════════════════════════

rpt_cat(paste0("\n", paste(rep("═", 60), collapse = "")))
rpt_cat("SUMMARY")
rpt_cat(sprintf("  Raw site-years evaluated  : %d", nrow(year_quality)))
rpt_cat(sprintf("  Site-years excluded (S1)  : %d", nrow(excluded_years)))
rpt_cat(sprintf("  Cell-years set to NA (S2) : %d", n_sparse))
rpt_cat(sprintf("  Sites in final output     : %d", length(sites_out)))
rpt_cat(sprintf("  Total cells in output     : %d", nrow(medie_sito)))
rpt_cat(paste0("\nThresholds used:"))
rpt_cat(sprintf("  EVI_FRAC        = %.2f  (amplitude threshold for SOS/EOS)", EVI_FRAC))
rpt_cat(sprintf("  GS_HOUR_MIN/MAX = %d–%d  (daytime hours)", GS_HOUR_MIN, GS_HOUR_MAX))
rpt_cat(sprintf("  FRAC_GPP_MIN    = %.2f", FRAC_GPP_MIN))
rpt_cat(sprintf("  FRAC_RECO_MIN   = %.2f", FRAC_RECO_MIN))
rpt_cat(sprintf("  N_OBS_MIN       = %d",   N_OBS_MIN))
rpt_cat(sprintf("  N_YEARS_CELL    = %d",   N_YEARS_CELL))
rpt_cat(sprintf("  MIN_VALID_YEARS = %d",   MIN_VALID_YEARS))

close(rpt)
cat(sprintf("\nScreening report written to: %s\n", report_path))
cat("══ DONE ══\n")
