# ══════════════════════════════════════════════════════════════════════════════
# CHAOS PIPELINE — Script 05: Acoustic Analysis & Spectrograms
# "Composite Harmonix from Organic Signals"
#
# Purpose:
#   Discipline-authentic audio analysis of the CHAOS WAV files.
#   Treats each 60-second WAV as a soundscape recording and applies standard
#   acoustic ecology and audio analysis methods.
#
# Analysis tracks:
#   1. Spectrograms   — frequency × time, colour = amplitude (dB)
#                       annotated with the 4 CHAOS frequency bands
#                       x-axis = months (5s per month = 1 year compressed)
#   2. Soundscape indices per monthly window (5 s each, 12 per WAV):
#        ACI  — Acoustic Complexity Index (Pieretti et al. 2011)
#        H    — Acoustic Entropy (Sueur et al. 2008)
#        BI   — Bioacoustic Index recalibrated to 0–880 Hz
#        Hf   — Spectral entropy per band (custom, CHAOS-adapted)
#        Ht   — Temporal entropy per band
#   3. Band temporal profiles — per-band RMS across 12 monthly windows
#      showing how each oscillator (NEE/GPP/RECO/EVI) evolves seasonally
#
# Notes on index adaptation:
#   Standard NDSI (biological 1–2kHz / technological 2–8kHz) is not applicable:
#   all CHAOS energy is below 1 kHz. ACI and H are band-agnostic and valid.
#   BI is recalibrated to the CHAOS range (200–880 Hz biological proxy band).
#
# Inputs:  data/wav/<site>.wav
# Outputs: output/spec_<site>.png          — individual spectrogram HQ
#          output/spec_COMPARATIVO.png     — 15-site panel
#          output/soundscape_monthly.csv   — monthly indices per site
#          output/band_profiles.csv        — per-band RMS × month × site
#
# Dependencies:
#   install.packages(c("tuneR","seewave","soundecology",
#                      "ggplot2","patchwork","viridis","dplyr","here"))
#
# Usage: open CHAOS.Rproj in RStudio, then source this script.
# ══════════════════════════════════════════════════════════════════════════════

library(tuneR)
library(seewave)
library(ggplot2)
library(patchwork)
library(viridis)
library(dplyr)
library(here)

# ── Parameters ────────────────────────────────────────────────────────────────
WAV_DIR   <- here("data", "wav")
OUT_DIR   <- here("output")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

N_SEC     <- 60L          # WAV duration (seconds = 1 year)
N_MON     <- 12L          # monthly windows
WIN_SEC   <- N_SEC / N_MON  # 5 seconds per window
SR_TARGET <- 48000L       # expected sample rate

# CHAOS frequency bands (Hz)  — from sonification patch
BANDS <- list(
  nee  = c(  27.5,   55.0),
  gpp  = c(  55.0,  110.0),
  reco = c( 220.0,  330.0),
  evi  = c( 440.0,  880.0)
)
BAND_COLS <- c(nee = "#7b9fc7", gpp = "#5dbf5d", reco = "#e07b3a", evi = "#e8c840")
BAND_LABS <- c(nee = "NEE\n27.5–55 Hz", gpp = "GPP\n55–110 Hz",
               reco = "RECO\n220–330 Hz", evi = "EVI\n440–880 Hz")

MONTH_LABS <- c("Jan","Feb","Mar","Apr","May","Jun",
                "Jul","Aug","Sep","Oct","Nov","Dec")

BG_SPEC <- "white"    # spectrogram background (white, as in original)

# Jet-like palette: navy → blue → cyan → green → yellow → orange → red
# Matches the original CHAOS spectrogram style
JET_PAL <- colorRampPalette(
  c("#00007F","#0000FF","#007FFF","#00FFFF",
    "#7FFF7F","#FFFF00","#FF7F00","#FF0000","#7F0000")
)(512)

# FFT parameters
WL   <- 2048L       # window length (samples): freq resolution = sr/wl = 23.4 Hz
OVLP <- 87.5        # 87.5% overlap → time resolution ≈ 0.13 s ≈ 1.3/1000 of axis
WFUN <- "hanning"   # window function

cat("══ CHAOS Script 05: Spectrograms & Soundscape Analysis ══\n\n")

# ── Read WAV files ─────────────────────────────────────────────────────────────
files <- sort(list.files(WAV_DIR, pattern = "\\.wav$",
                         full.names = TRUE, ignore.case = TRUE))
if (length(files) == 0) stop("No WAV files found in: ", WAV_DIR)
sites <- tools::file_path_sans_ext(basename(files))
cat(sprintf("Sites found: %d\n", length(sites)))
cat(paste(sites, collapse = ", "), "\n\n")

read_mono <- function(path) {
  w <- readWave(path)
  if (w@stereo) w <- mono(w, "left")
  w
}

cat("Reading WAV files...\n")
wav_list <- setNames(lapply(seq_along(files), function(i) {
  cat(sprintf("  [%02d/%02d] %s\n", i, length(files), sites[i]))
  read_mono(files[i])
}), sites)
cat("\n")

# ══════════════════════════════════════════════════════════════════════════════
# 1. SPECTROGRAMS
#
#    Style: white background · jet palette · GLOBAL amplitude normalisation
#    (all 15 sites share the same dB colour scale → cross-site comparable)
#    Y-axis: frequency in kHz (0–1)
#    X-axis: months (5 s/month = 1 compressed year, Italian labels)
#    Band markers: horizontal dashed coloured lines on LEFT side, as in original
#
#    Pipeline:
#      a) Compute STFT for every site (seewave::spectro, norm=FALSE)
#      b) Collect global dB min/max across all 15 sites
#      c) Clip to [2nd pct, 99.5th pct] globally for contrast
#      d) Plot each site with the SHARED colour scale
# ══════════════════════════════════════════════════════════════════════════════

cat("══ SPECTROGRAMS ══\n")

month_breaks <- seq(0, N_SEC, by = WIN_SEC)        # 0,5,10,...,60
month_mids   <- month_breaks[-1] - WIN_SEC / 2     # label positions

# Band reference lines (upper edge of each band = label position)
band_lines <- data.frame(
  freq_khz = c(BANDS$nee[2], BANDS$gpp[2], BANDS$reco[2], BANDS$evi[2]) / 1000,
  label    = c("NEE", "GPP", "RECO", "EVI"),
  col      = unname(BAND_COLS[c("nee","gpp","reco","evi")]),
  stringsAsFactors = FALSE
)
# also lower edges for extra dashed lines
band_all_hz <- sort(unique(unlist(BANDS)))

# ── a) Compute raw STFT matrices ─────────────────────────────────────────────
cat("Computing STFT matrices...\n")
stft_list <- setNames(lapply(sites, function(nm) {
  cat(sprintf("  %s\n", nm))
  sp <- seewave::spectro(wav_list[[nm]], wl = WL, ovlp = OVLP, wn = WFUN,
                         flog = FALSE, plot = FALSE, norm = FALSE)
  # sp$freq in kHz, sp$time in s, sp$amp matrix (freq × time) in dB
  mask_f <- sp$freq <= 1.0   # keep 0–1 kHz
  list(
    time = sp$time,
    freq = sp$freq[mask_f],          # kHz
    amp  = sp$amp[mask_f, , drop=FALSE]  # dB, freq × time
  )
}), sites)

# ── b) Global amplitude range ─────────────────────────────────────────────────
all_amp <- unlist(lapply(stft_list, `[[`, "amp"))
db_lo   <- quantile(all_amp, 0.020, na.rm = TRUE)
db_hi   <- quantile(all_amp, 0.995, na.rm = TRUE)
cat(sprintf("Global dB range [%.1f, %.1f] → clipped to [%.1f, %.1f]\n",
            min(all_amp, na.rm=TRUE), max(all_amp, na.rm=TRUE), db_lo, db_hi))
rm(all_amp)

# ── c/d) Plotting function ────────────────────────────────────────────────────
make_specplot <- function(nm, stft, db_lo, db_hi, small = FALSE) {

  # Build long data.frame, clamp to global range
  amp_cl <- pmax(db_lo, pmin(db_hi, stft$amp))
  df <- data.frame(
    time_s   = rep(stft$time, each  = length(stft$freq)),
    freq_khz = rep(stft$freq, times = length(stft$time)),
    amp      = as.vector(amp_cl)
  )

  sz_t   <- if (small) 7    else 13
  sz_ax  <- if (small) 5.5  else 9.5
  sz_bd  <- if (small) 4    else 8
  lw_bd  <- if (small) 0.35 else 0.55
  left_m <- if (small) 2    else 55   # extra left margin for band labels

  p <- ggplot(df, aes(x = time_s, y = freq_khz, fill = amp)) +
    geom_raster(interpolate = TRUE) +
    scale_fill_gradientn(
      colours  = JET_PAL,
      limits   = c(db_lo, db_hi),
      name     = "Amp. (Global\ndB norm.)",
      labels   = c("min","max"),
      breaks   = c(db_lo, db_hi),
      guide    = if (small) "none" else
        guide_colourbar(title.position = "top",
                        barwidth = 1, barheight = 7,
                        ticks = FALSE)
    ) +
    # Band boundary dashed lines (all edges)
    geom_hline(yintercept = band_all_hz / 1000,
               colour = "grey70", linewidth = lw_bd,
               linetype = "dashed") +
    # Band labels on LEFT (outside plot area) — only for full-size plots
    {if (!small) annotate(
        "text",
        x     = -WIN_SEC * 0.35,
        y     = band_lines$freq_khz,
        label = band_lines$label,
        colour = band_lines$col,
        size   = sz_bd, hjust = 1, fontface = "italic"
    )} +
    # Monthly vertical grid
    geom_vline(xintercept = month_breaks,
               colour = "grey85", linewidth = 0.25) +
    scale_x_continuous(
      breaks = month_mids,
      labels = MONTH_LABS,
      expand = c(0, 0),
      limits = c(if (small) 0 else -WIN_SEC * 0.38, N_SEC)
    ) +
    scale_y_continuous(
      breaks = c(0, 0.2, 0.4, 0.6, 0.8, 1.0),
      labels = c("0","0.2","0.4","0.6","0.8","1"),
      expand = c(0, 0)
    ) +
    coord_cartesian(ylim = c(0, 1.0), clip = "off") +
    labs(
      title    = nm,
      subtitle = if (!small) "Global Linear STFT · Multi-site Calibrated Scale" else NULL,
      x = NULL,
      y = "Frequency (kHz)"
    ) +
    theme_minimal(base_size = sz_t) +
    theme(
      panel.background  = element_rect(fill = BG_SPEC, colour = NA),
      plot.background   = element_rect(fill = BG_SPEC, colour = NA),
      panel.grid        = element_blank(),
      legend.position   = if (small) "none" else "right",
      legend.background = element_rect(fill = BG_SPEC, colour = NA),
      legend.title      = element_text(size = sz_ax, colour = "grey30",
                                       lineheight = 1.1),
      legend.text       = element_text(size = sz_ax, colour = "grey40"),
      axis.text.x       = element_text(size = sz_ax, colour = "grey40",
                                       margin = margin(t = 2)),
      axis.text.y       = element_text(size = sz_ax, colour = "grey40",
                                       margin = margin(r = 2)),
      axis.title.y      = element_text(size = sz_ax, colour = "grey30",
                                       angle = 90, margin = margin(r = 4)),
      plot.title        = element_text(size = sz_t * 1.25, face = "bold",
                                       hjust = 0.5, colour = "grey10",
                                       margin = margin(b = 2)),
      plot.subtitle     = element_text(size = sz_ax * 0.95, colour = "grey50",
                                       hjust = 0.5, margin = margin(b = 3)),
      plot.margin       = if (small) margin(4,4,4,4)
                          else margin(10, 20, 10, left_m)
    )
  p
}

# ── Individual HQ PNGs ────────────────────────────────────────────────────────
cat("\nSaving individual spectrograms (HQ)...\n")
for (nm in sites) {
  p  <- make_specplot(nm, stft_list[[nm]], db_lo, db_hi, small = FALSE)
  fn <- file.path(OUT_DIR, sprintf("spec_%s.png", nm))
  ggsave(fn, p, width = 16, height = 5.5, dpi = 300, bg = BG_SPEC)
  cat(sprintf("  Saved: spec_%s.png\n", nm))
}

# ── Comparative panel ─────────────────────────────────────────────────────────
N_COL_SP   <- 3L
n_rows_sp  <- ceiling(length(sites) / N_COL_SP)
plots_sm   <- lapply(sites, function(nm)
  make_specplot(nm, stft_list[[nm]], db_lo, db_hi, small = TRUE))
n_pad      <- N_COL_SP * n_rows_sp - length(sites)
blank      <- ggplot() + theme_void() +
  theme(plot.background = element_rect(fill = BG_SPEC, colour = NA))
plots_pad  <- c(plots_sm, rep(list(blank), n_pad))

panel <- wrap_plots(plots_pad, ncol = N_COL_SP) +
  plot_annotation(
    title    = "CHAOS · Spectrograms — 15 forest sites",
    subtitle = paste0(
      "Global Linear STFT · Multi-site Calibrated Scale  ·  ",
      "bands: NEE 27–55 Hz / GPP 55–110 Hz / RECO 220–330 Hz / EVI 440–880 Hz"
    ),
    theme = theme(
      plot.background = element_rect(fill = BG_SPEC, colour = NA),
      plot.title      = element_text(size = 20, face = "bold",
                                     hjust = 0.5, margin = margin(b = 4)),
      plot.subtitle   = element_text(size = 9, colour = "grey50",
                                     hjust = 0.5, margin = margin(b = 8))
    )
  )

fn_panel <- file.path(OUT_DIR, "spec_COMPARATIVO.png")
ggsave(fn_panel, panel,
       width  = N_COL_SP * 10,
       height = n_rows_sp * 4.0 + 1.5,
       dpi    = 250, bg = BG_SPEC)
cat(sprintf("\nSaved comparative panel: spec_COMPARATIVO.png\n"))

# ══════════════════════════════════════════════════════════════════════════════
# 2. SOUNDSCAPE INDICES — monthly windows (5 s each)
#
#    Each 60-second WAV is divided into 12 windows of 5 seconds.
#    Each window represents approximately one month of the compressed year.
#
#    ACI  (Pieretti et al. 2011, J Theor Biol): sums absolute differences
#         between adjacent spectral bins. High ACI = complex / heterogeneous
#         sound. Here: high in summer (many oscillators at varying amplitude).
#    H    (Sueur et al. 2008, Bioacoustics): product of temporal (Ht) and
#         spectral (Hf) entropy. H → 1 = energy uniformly distributed across
#         time and frequency = "white noise"-like. H → 0 = concentrated energy.
#    Hf   = spectral entropy alone (from H decomposition)
#    Ht   = temporal entropy alone
#    BI   adapted: integral of mean spectrum amplitude in 200–880 Hz
#         (the "biological" CHAOS bands; NEE omitted as sub-bass carrier)
#
#    NOTE: NDSI (Pijanowski et al.) requires 1–8 kHz bio/tech separation
#    and is not applicable to CHAOS WAVs (all energy < 1 kHz).
# ══════════════════════════════════════════════════════════════════════════════

cat("\n══ SOUNDSCAPE INDICES (monthly windows) ══\n")

# Minimum samples needed for ACI FFT window
WL_IDX <- 512L

calc_window_indices <- function(wav_obj, i_win) {
  sr    <- as.numeric(wav_obj@samp.rate)
  nsamp <- round(WIN_SEC * sr)
  i0    <- round((i_win - 1) * WIN_SEC * sr) + 1L
  i1    <- min(i0 + nsamp - 1L, length(wav_obj@left))
  if ((i1 - i0 + 1) < WL_IDX * 2) return(NULL)

  chunk <- wav_obj@left[i0:i1]
  w_chunk <- Wave(left = chunk, samp.rate = wav_obj@samp.rate,
                  bit = wav_obj@bit, pcm = TRUE)

  aci_val <- tryCatch({
    spec_m <- seewave::spectro(w_chunk, wl = WL_IDX, ovlp = 50,
                               plot = FALSE, norm = FALSE)$amp
    # ACI: sum(|D_j|) / sum(S_j) for each time step, then sum across freq
    d_mat   <- abs(diff(t(spec_m)))          # time differences
    sum(d_mat) / (sum(abs(spec_m)) + 1e-12)
  }, error = function(e) NA_real_)

  h_vals <- tryCatch({
    env_v   <- abs(seewave::hilbert(chunk, sr))
    env_v   <- env_v / (sum(env_v) + 1e-12)
    ht      <- -sum(env_v * log(env_v + 1e-12)) / log(length(env_v))
    spec_v  <- Mod(fft(chunk))[1:(length(chunk) %/% 2 + 1)]^2
    spec_v  <- spec_v / (sum(spec_v) + 1e-12)
    hf      <- -sum(spec_v * log(spec_v + 1e-12)) / log(length(spec_v))
    c(Ht = ht, Hf = hf, H = ht * hf)
  }, error = function(e) c(Ht = NA_real_, Hf = NA_real_, H = NA_real_))

  bi_val <- tryCatch({
    spec_full <- Mod(fft(chunk))[1:(length(chunk) %/% 2 + 1)]
    freqs     <- seq(0, wav_obj@samp.rate / 2,
                     length.out = length(spec_full))
    mask      <- freqs >= 200 & freqs <= 880
    mean(spec_full[mask], na.rm = TRUE)
  }, error = function(e) NA_real_)

  data.frame(ACI = aci_val, Ht = h_vals["Ht"], Hf = h_vals["Hf"],
             H = h_vals["H"], BI = bi_val)
}

idx_list <- lapply(sites, function(nm) {
  cat(sprintf("  %s\n", nm))
  wav <- wav_list[[nm]]
  res <- lapply(seq_len(N_MON), function(m) {
    r <- calc_window_indices(wav, m)
    if (is.null(r)) return(data.frame(ACI=NA, Ht=NA, Hf=NA, H=NA, BI=NA))
    r
  })
  df <- do.call(rbind, res)
  df$site  <- nm
  df$month <- seq_len(N_MON)
  df$month_lab <- MONTH_LABS
  df
})
soundscape_monthly <- do.call(rbind, idx_list)
rownames(soundscape_monthly) <- NULL
cat("\nSoundscape indices computed.\n")

# ══════════════════════════════════════════════════════════════════════════════
# 3. BAND TEMPORAL PROFILES
#    Per-band RMS in each 5-second window (monthly resolution).
#    Shows how GPP, RECO, NEE, EVI oscillator energy evolves through the year.
#    Directly comparable to monthly flux averages from flux tower data.
# ══════════════════════════════════════════════════════════════════════════════

cat("\n══ BAND TEMPORAL PROFILES ══\n")

band_rms_window <- function(wav_obj, f_low, f_high, i_win) {
  sr    <- as.numeric(wav_obj@samp.rate)
  nsamp <- round(WIN_SEC * sr)
  i0    <- round((i_win - 1) * WIN_SEC * sr) + 1L
  i1    <- min(i0 + nsamp - 1L, length(wav_obj@left))
  s     <- wav_obj@left[i0:i1] / 2^(wav_obj@bit - 1)
  n     <- length(s)
  ff    <- (0:(n %/% 2)) * sr / n
  sp    <- fft(s)[1:(n %/% 2 + 1)]
  sp[ff < f_low | ff > f_high] <- 0
  filtered <- Re(fft(c(sp, Conj(rev(sp[-c(1, length(sp))]))),
                     inverse = TRUE)) / n
  sqrt(mean(filtered^2))
}

cat("Computing band profiles...\n")
band_profiles <- do.call(rbind, lapply(sites, function(nm) {
  cat(sprintf("  %s\n", nm))
  wav <- wav_list[[nm]]
  do.call(rbind, lapply(seq_len(N_MON), function(m) {
    data.frame(
      site      = nm,
      month     = m,
      month_lab = MONTH_LABS[m],
      e_nee     = band_rms_window(wav, BANDS$nee[1],  BANDS$nee[2],  m),
      e_gpp     = band_rms_window(wav, BANDS$gpp[1],  BANDS$gpp[2],  m),
      e_reco    = band_rms_window(wav, BANDS$reco[1], BANDS$reco[2], m),
      e_evi     = band_rms_window(wav, BANDS$evi[1],  BANDS$evi[2],  m)
    )
  }))
}))

# ══════════════════════════════════════════════════════════════════════════════
# 4. FIGURES — Soundscape indices & band profiles
# ══════════════════════════════════════════════════════════════════════════════

cat("\n══ SOUNDSCAPE FIGURES ══\n")

col_sites <- setNames(
  scales::hue_pal()(length(sites)), sites)

# Fig A: ACI & H monthly profiles — all sites
p_aci <- ggplot(soundscape_monthly,
                aes(x = month, y = ACI, colour = site, group = site)) +
  geom_line(linewidth = 0.6, alpha = 0.85) +
  geom_point(size = 1.5, alpha = 0.9) +
  scale_colour_manual(values = col_sites) +
  scale_x_continuous(breaks = 1:12, labels = MONTH_LABS) +
  labs(title = "Acoustic Complexity Index (ACI) — monthly",
       subtitle = "Higher ACI = greater spectral heterogeneity within the month",
       x = NULL, y = "ACI", colour = NULL) +
  theme_minimal(base_size = 10) +
  theme(panel.grid.minor = element_blank(),
        legend.position  = "right",
        legend.text      = element_text(size = 7))

p_h <- ggplot(soundscape_monthly,
              aes(x = month, y = H, colour = site, group = site)) +
  geom_line(linewidth = 0.6, alpha = 0.85) +
  geom_point(size = 1.5, alpha = 0.9) +
  scale_colour_manual(values = col_sites) +
  scale_x_continuous(breaks = 1:12, labels = MONTH_LABS) +
  labs(title = "Acoustic Entropy (H = Ht × Hf) — monthly",
       subtitle = "H → 1: energy uniform in time & frequency | H → 0: concentrated",
       x = NULL, y = "H", colour = NULL) +
  theme_minimal(base_size = 10) +
  theme(panel.grid.minor = element_blank(),
        legend.position  = "right",
        legend.text      = element_text(size = 7))

p_bi <- ggplot(soundscape_monthly,
               aes(x = month, y = BI, colour = site, group = site)) +
  geom_line(linewidth = 0.6, alpha = 0.85) +
  geom_point(size = 1.5, alpha = 0.9) +
  scale_colour_manual(values = col_sites) +
  scale_x_continuous(breaks = 1:12, labels = MONTH_LABS) +
  labs(title = "Bioacoustic Index (BI, 200–880 Hz) — monthly",
       subtitle = "Integral of mean spectrum in CHAOS biological band",
       x = NULL, y = "BI (adapted)", colour = NULL) +
  theme_minimal(base_size = 10) +
  theme(panel.grid.minor = element_blank(),
        legend.position  = "right",
        legend.text      = element_text(size = 7))

fig_idx <- p_aci / p_h / p_bi +
  plot_annotation(
    title    = "CHAOS — Soundscape Ecology Indices (monthly)",
    subtitle = sprintf("%d sites · 12 windows × 5 s/window (1 window ≈ 1 month)",
                       length(sites))
  )
ggsave(file.path(OUT_DIR, "soundscape_indices.png"), fig_idx,
       width = 13, height = 14, dpi = 200, bg = "white")

# Fig B: Band energy profiles — all sites, facet by band
band_long <- tidyr::pivot_longer(band_profiles,
                                  cols = c(e_nee, e_gpp, e_reco, e_evi),
                                  names_to = "band", values_to = "rms")
band_long$band <- factor(band_long$band,
                          levels = c("e_nee","e_gpp","e_reco","e_evi"),
                          labels = c("NEE (27–55 Hz)","GPP (55–110 Hz)",
                                     "RECO (220–330 Hz)","EVI (440–880 Hz)"))

p_bands <- ggplot(band_long, aes(x = month, y = rms,
                                   colour = site, group = site)) +
  geom_line(linewidth = 0.55, alpha = 0.82) +
  facet_wrap(~ band, ncol = 2, scales = "free_y") +
  scale_colour_manual(values = col_sites) +
  scale_x_continuous(breaks = c(1,3,6,9,12),
                     labels = MONTH_LABS[c(1,3,6,9,12)]) +
  labs(title  = "CHAOS — Band energy profiles (monthly RMS)",
       subtitle = "Each panel = one oscillator | RMS ∝ mean flux in that month",
       x = NULL, y = "Band RMS", colour = NULL) +
  theme_minimal(base_size = 10) +
  theme(panel.grid.minor   = element_blank(),
        strip.text         = element_text(face = "bold", size = 9),
        legend.position    = "right",
        legend.text        = element_text(size = 7))

ggsave(file.path(OUT_DIR, "band_profiles.png"), p_bands,
       width = 13, height = 8, dpi = 200, bg = "white")

# Fig C: Single-site showcase — spectrogram + band profiles + ACI (for paper Fig 1)
showcase_site <- sites[which.max(sapply(sites, function(nm) {
  mean(soundscape_monthly$ACI[soundscape_monthly$site == nm], na.rm = TRUE)
}))]
cat(sprintf("\nShowcase site (highest mean ACI): %s\n", showcase_site))

sp_show <- make_specplot(showcase_site, spec_list[[showcase_site]], small = FALSE)

bp_show <- band_long %>%
  dplyr::filter(site == showcase_site) %>%
  ggplot(aes(x = month, y = rms, colour = band, group = band)) +
  geom_line(linewidth = 1.1) +
  geom_point(size = 2) +
  scale_colour_manual(
    values = c("NEE (27–55 Hz)"   = BAND_COLS["nee"],
               "GPP (55–110 Hz)"  = BAND_COLS["gpp"],
               "RECO (220–330 Hz)"= BAND_COLS["reco"],
               "EVI (440–880 Hz)" = BAND_COLS["evi"])) +
  scale_x_continuous(breaks = 1:12, labels = MONTH_LABS) +
  labs(title = sprintf("%s — Band energy profiles", showcase_site),
       x = NULL, y = "Band RMS", colour = NULL) +
  theme_minimal(base_size = 10) +
  theme(panel.grid.minor = element_blank(),
        legend.position  = "bottom")

idx_show <- soundscape_monthly %>%
  dplyr::filter(site == showcase_site) %>%
  tidyr::pivot_longer(cols = c(ACI, H, BI), names_to = "index", values_to = "val") %>%
  ggplot(aes(x = month, y = val, colour = index, group = index)) +
  geom_line(linewidth = 1.0) +
  geom_point(size = 2) +
  scale_x_continuous(breaks = 1:12, labels = MONTH_LABS) +
  scale_colour_manual(values = c(ACI = "#e07b3a", H = "#5dbf5d", BI = "#7b9fc7")) +
  facet_wrap(~ index, ncol = 3, scales = "free_y") +
  labs(title = sprintf("%s — Soundscape indices", showcase_site),
       x = NULL, y = NULL) +
  theme_minimal(base_size = 10) +
  theme(panel.grid.minor = element_blank(),
        legend.position  = "none",
        strip.text       = element_text(face = "bold"))

showcase_fig <- sp_show / (bp_show | idx_show) +
  plot_layout(heights = c(1.8, 1)) +
  plot_annotation(
    title    = sprintf("CHAOS acoustic analysis — %s", showcase_site),
    subtitle = "Top: spectrogram (frequency × time) | Bottom-left: band energy profiles | Bottom-right: soundscape indices",
    theme    = theme(
      plot.background = element_rect(fill = BG, colour = NA),
      plot.title      = element_text(colour = "#e8923a", size = 16,
                                     face = "bold", hjust = 0.5),
      plot.subtitle   = element_text(colour = "#666666", size = 9,
                                     hjust = 0.5)
    )
  )
ggsave(file.path(OUT_DIR, sprintf("showcase_%s.png", showcase_site)),
       showcase_fig, width = 16, height = 10, dpi = 300, bg = BG)

# ══════════════════════════════════════════════════════════════════════════════
# 5. SAVE CSV OUTPUTS
# ══════════════════════════════════════════════════════════════════════════════

cat("\n══ SAVING CSV OUTPUTS ══\n")
write.csv(soundscape_monthly, file.path(OUT_DIR, "soundscape_monthly.csv"),
          row.names = FALSE)
write.csv(band_profiles,      file.path(OUT_DIR, "band_profiles.csv"),
          row.names = FALSE)
cat("Saved: soundscape_monthly.csv\n")
cat("Saved: band_profiles.csv\n")

cat("\n══ SCRIPT 05 COMPLETE ══\n")
cat(sprintf("Sites:              %d\n", length(sites)))
cat(sprintf("Individual specs:   %d PNG\n", length(sites)))
cat("Comparative panel:  spec_COMPARATIVO.png\n")
cat(sprintf("Showcase:           showcase_%s.png\n", showcase_site))
cat("Soundscape indices: soundscape_indices.png\n")
cat("Band profiles:      band_profiles.png\n")
