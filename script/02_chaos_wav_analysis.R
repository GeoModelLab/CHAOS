# ══════════════════════════════════════════════════════════════════════════════
# CHAOS PIPELINE — Script 02: Analisi acustica WAV sintetici (tutti i siti)
# "Composite Harmonix from Organic Signals"
#
# Input:   ../data/wav/<sito>.wav              — 16 WAV sintetici (60 sec = 1 anno)
#          ../data/fluxes_ranges_multisite.csv — range globali per ricostruzione EVI
#
# Output (in ../output/):
#   metriche_chaos_globali.csv  — 1 riga per sito, metriche sull'intero WAV
#   metriche_chaos_mensili.csv  — metriche per finestra mensile (pivot wide)
#   sfm_giornaliera.csv         — SFM mappato su DOY 1-365 per ogni sito
#   evi_ricostruito.csv         — EVI ricostruito dalla banda 440-880 Hz
#   pca_chaos_scores.csv        — scores PCA su metriche CHAOS (per Procrustes)
#
# Metriche estratte per finestra:
#   sh     : Shannon entropy spettrale (diversità frequenziale)
#   th     : Temporal heterogeneity (variabilità temporale ampiezza)
#   H      : entropia dell'inviluppo temporale (seewave)
#   cent   : centroide spettrale (Hz medio pesato per potenza)
#   sfm    : Spectral Flatness Measure (0=tonale, 1=noise)
#   skewness, kurtosis : momenti della distribuzione spettrale
#   rms    : Root Mean Square (energia totale)
#   e_gpp, e_reco, e_nee, e_evi : energia per banda (config chaos_config.json)
#   ratio_gpp_reco : e_gpp / e_reco (bilancio fotosintesi/respirazione)
#   cent_gpp, cent_reco, cent_nee : centroide per banda
#   ACI, ADI, AEI, BI : indici bioacustici (soundecology)
#
# NOTA sulle bande:
#   GPP  → 55-110 Hz   RECO → 220-330 Hz
#   NEE  → 27.5-55 Hz  EVI  → 440-880 Hz
#   NEE è sintetizzato con wavetable: armoniche possono sovrapporsi alla banda GPP.
#   Il ratio GPP/RECO va considerato approssimazione di primo ordine.
#
# Dipendenze:
#   install.packages(c("tuneR","seewave","soundecology",
#                      "dplyr","tidyr","ggplot2","here"))
# ══════════════════════════════════════════════════════════════════════════════

library(tuneR)
library(seewave)
library(soundecology)
library(phenofit)
library(dplyr)
library(tidyr)
library(ggplot2)
library(here)

# ── PERCORSI ──────────────────────────────────────────────────────────────────
WAV_DIR    <- here("data", "wav")
RANGES_CSV <- here("data", "fluxes_ranges_multisite.csv")
OUT_DIR    <- here("output")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

MESI_LAB <- c("Gen","Feb","Mar","Apr","Mag","Giu",
               "Lug","Ago","Set","Ott","Nov","Dic")

# ── CONFIGURAZIONE BANDE (da chaos_config.json) ───────────────────────────────
BANDS <- list(
  gpp  = c(55,   110),   # GPP:  sub-bass (sine/saw oscillator)
  reco = c(220,  330),   # RECO: mid-bass
  nee  = c(27.5, 55),    # NEE:  grave (wavetable — NB: armoniche si propagano)
  evi  = c(440,  880)    # EVI:  mid (treble oscillator)
)
WIN_SEC   <- 5.0   # secondi per finestra mensile (60s / 12 mesi = 5s esatti)
N_MESI    <- 12
N_DOY     <- 365

# ── RANGE GLOBALI PER RICOSTRUZIONE EVI ──────────────────────────────────────
ranges <- read.csv(RANGES_CSV, stringsAsFactors = FALSE)
# La colonna EVI_min_d / EVI_max_d contiene il range globale di EVI multi-sito
evi_lo <- as.numeric(ranges$EVI_min_d)
evi_hi <- as.numeric(ranges$EVI_max_d)
cat(sprintf("Range EVI globale: [%.4f, %.4f]\n", evi_lo, evi_hi))

# ══════════════════════════════════════════════════════════════════════════════
# FUNZIONI DI ANALISI SPETTRALE
# ══════════════════════════════════════════════════════════════════════════════

# Energia in una banda di frequenza [f_lo, f_hi] Hz
banda_energia <- function(pwr, freqs, f_lo, f_hi) {
  msk <- freqs >= f_lo & freqs <= f_hi
  if (!any(msk)) return(0)
  sum(pwr[msk])
}

# Centroide spettrale in una banda [f_lo, f_hi]
banda_centroide <- function(pwr, freqs, f_lo, f_hi) {
  msk <- freqs >= f_lo & freqs <= f_hi
  if (!any(msk) || sum(pwr[msk]) < 1e-20) return(NA_real_)
  sum(freqs[msk] * pwr[msk]) / sum(pwr[msk])
}

# Shannon entropy della distribuzione di potenza (sh)
# -sum(p * log2(p)), normalizzata su [0,1]
shannon_entropy <- function(pwr) {
  p <- pwr / (sum(pwr) + 1e-20)
  p <- p[p > 0]
  if (length(p) == 0) return(NA_real_)
  -sum(p * log2(p)) / log2(length(pwr))
}

# Temporal Heterogeneity (th): sd dell'ampiezza nell'inviluppo
temporal_heterogeneity <- function(x) {
  env <- abs(x)
  sd(env, na.rm = TRUE) / (mean(env, na.rm = TRUE) + 1e-10)
}

# Spectral Flatness Measure: geomean/mean della potenza
sfm_calc <- function(pwr) {
  pwr <- pwr[pwr > 0]
  if (length(pwr) < 2) return(NA_real_)
  exp(mean(log(pwr))) / mean(pwr)
}

# Calcola tutte le metriche su un chunk di segnale (classe Wave o vettore+sr)
metriche_chunk <- function(chunk_sig, sr, bit = 16) {
  if (is.numeric(chunk_sig)) {
    wav <- Wave(left = as.integer(chunk_sig * (2^(bit - 1))),
                samp.rate = sr, bit = bit, pcm = TRUE)
    sig <- chunk_sig
  } else {
    wav <- chunk_sig
    sig <- wav@left / (2^(wav@bit - 1))
  }
  if (wav@stereo) wav <- tuneR::mono(wav, "left")

  n2    <- length(sig) %/% 2 + 1
  fft_v <- Mod(fft(sig))[1:n2]
  pwr   <- fft_v^2
  freqs <- seq(0, sr / 2, length.out = n2)
  e_tot <- sum(pwr)

  # Indici spettrali base
  sh_v   <- shannon_entropy(pwr)
  th_v   <- temporal_heterogeneity(sig)
  sfm_v  <- sfm_calc(pwr)
  cent_v <- if (e_tot > 1e-20) sum(freqs * pwr) / e_tot else NA_real_
  rms_v  <- sqrt(mean(sig^2))

  # Momenti spettrali: skewness e kurtosis del centroide
  p_norm <- pwr / (e_tot + 1e-20)
  mu     <- sum(freqs * p_norm)
  sigma2 <- sum((freqs - mu)^2 * p_norm)
  sigma  <- sqrt(max(sigma2, 1e-20))
  sk_v   <- sum(((freqs - mu) / sigma)^3 * p_norm)
  ku_v   <- sum(((freqs - mu) / sigma)^4 * p_norm) - 3

  # Entropia dell'inviluppo temporale (H da seewave)
  H_v <- tryCatch(H(wav), error = function(e) NA_real_)

  # Energia e centroide per banda
  e_gpp  <- banda_energia(pwr, freqs, BANDS$gpp[1],  BANDS$gpp[2])
  e_reco <- banda_energia(pwr, freqs, BANDS$reco[1], BANDS$reco[2])
  e_nee  <- banda_energia(pwr, freqs, BANDS$nee[1],  BANDS$nee[2])
  e_evi  <- banda_energia(pwr, freqs, BANDS$evi[1],  BANDS$evi[2])

  c_gpp  <- banda_centroide(pwr, freqs, BANDS$gpp[1],  BANDS$gpp[2])
  c_reco <- banda_centroide(pwr, freqs, BANDS$reco[1], BANDS$reco[2])
  c_nee  <- banda_centroide(pwr, freqs, BANDS$nee[1],  BANDS$nee[2])

  ratio_gr <- e_gpp / (e_reco + 1e-20)

  # Indici bioacustici (soundecology) — ricalibrati per segnale sintetico < 1kHz
  wl_max <- 512L
  while (wl_max * 4L > length(sig) && wl_max > 64L) wl_max <- wl_max %/% 2L
  max_f  <- min(sr / 2 * 0.9, 1000)  # segnale CHAOS < 1kHz

  ACI_v <- tryCatch(
    acoustic_complexity(wav, fft_w = wl_max)$AciTotAll_left,
    error = function(e) NA_real_)
  ADI_v <- tryCatch(
    acoustic_diversity(wav, max_freq = max_f)$adi_left,
    error = function(e) NA_real_)
  AEI_v <- tryCatch(
    acoustic_evenness(wav, max_freq = max_f)$aei_left,
    error = function(e) NA_real_)
  BI_v  <- tryCatch(
    bioacoustic_index(wav, min_freq = 0, max_freq = max_f)$left_area,
    error = function(e) NA_real_)

  data.frame(
    sh            = sh_v,
    th            = th_v,
    H             = H_v,
    cent          = cent_v,
    sfm           = sfm_v,
    skewness      = sk_v,
    kurtosis      = ku_v,
    rms           = rms_v,
    e_gpp         = e_gpp,
    e_reco        = e_reco,
    e_nee         = e_nee,
    e_evi         = e_evi,
    ratio_gpp_reco = ratio_gr,
    cent_gpp      = c_gpp,
    cent_reco     = c_reco,
    cent_nee      = c_nee,
    ACI           = ACI_v,
    ADI           = ADI_v,
    AEI           = AEI_v,
    BI            = BI_v
  )
}

# ══════════════════════════════════════════════════════════════════════════════
# MAIN: processa tutti i siti
# ══════════════════════════════════════════════════════════════════════════════

# ── WAV PHENOFIT: phenofit su serie di energia per banda (60 s → 365 DOY) ─────
# API nuova phenofit >= 0.3.7:
#   check_input(t, y, w, nptperyear, south, maxgap)       — no QC_flag, no wmin
#   season_mov(INPUT, options=list(rFUN, wFUN, iters))     — smooth_wSG + wBisquare
#   curvefits(INPUT, rough, methods, nptperyear, verbose)  — methods arg diretto
#   get_pheno(fit, methods="Gu") / fallback TRS            — no IsPlot
#
# Input:  vals = serie temporale a 365 punti (energia banda, già interpolata)
#         doys = vettore DOY corrispondente (1–365)
# Output: list con Greenup/Maturity/Senescence/Dormancy (SOS/MAT/SEN/EOS)
run_flux_phenofit <- function(vals, doys, nptperyear = 365L) {
  na_out <- list(Greenup=NA_real_, Maturity=NA_real_,
                 Senescence=NA_real_, Dormancy=NA_real_)

  # Normalizza [0,1] — rende il segnale comparabile indipendentemente dall'ampiezza
  vals  <- as.numeric(vals)
  valid <- !is.na(vals) & is.finite(vals) & vals >= 0
  if (sum(valid) < 10L || diff(range(vals[valid])) < 1e-6) return(na_out)

  rng   <- range(vals[valid])
  y_n   <- (vals - rng[1]) / diff(rng)
  y_n[!valid] <- 0

  t <- as.Date("2010-01-01") + as.integer(round(doys)) - 1L
  w <- as.numeric(valid)

  INPUT <- tryCatch(
    phenofit::check_input(t, y_n, w,
                          nptperyear = nptperyear,
                          south      = FALSE,
                          maxgap     = as.integer(nptperyear / 4L)),
    error = function(e) NULL)
  if (is.null(INPUT)) return(na_out)

  rough <- tryCatch(
    phenofit::season_mov(INPUT,
                         options = list(rFUN="smooth_wSG", wFUN="wBisquare", iters=2L)),
    error = function(e) NULL)
  if (is.null(rough) || is.null(rough$dt) || nrow(rough$dt) == 0) return(na_out)

  fit <- tryCatch(
    phenofit::curvefits(INPUT, rough,
                        methods    = c("Elmore", "Gu"),
                        nptperyear = nptperyear,
                        verbose    = FALSE),
    error = function(e) NULL)
  if (is.null(fit)) return(na_out)

  # Estrazione: prima metodo Gu, poi fallback TRS
  pheno_raw <- tryCatch(phenofit::get_pheno(fit, methods = "Gu"),  error = function(e) NULL)
  if (is.null(pheno_raw) ||
      (is.data.frame(pheno_raw) && nrow(pheno_raw) == 0) ||
      (is.list(pheno_raw)       && length(pheno_raw) == 0)) {
    pheno_raw <- tryCatch(phenofit::get_pheno(fit, TRS = c(0.25, 0.75)), error = function(e) NULL)
  }
  if (is.null(pheno_raw)) return(na_out)

  df <- if (is.data.frame(pheno_raw)) pheno_raw else
    tryCatch(do.call(rbind, lapply(pheno_raw, as.data.frame)), error = function(e) NULL)
  if (is.null(df) || nrow(df) == 0) return(na_out)

  # Estrattore robusto — nomi colonne variano tra versioni phenofit
  gc <- function(...) {
    for (p in c(...)) {
      cols <- grep(p, names(df), value=TRUE, perl=TRUE, ignore.case=TRUE)
      if (length(cols) > 0) {
        v <- mean(as.numeric(unlist(df[, cols[1L], drop=TRUE])), na.rm=TRUE)
        return(if (is.finite(v)) v else NA_real_)
      }
    }
    NA_real_
  }

  list(
    Greenup    = gc("(?i)\\bsos\\b", "TRS1\\.sos", "Gu\\.sos"),
    Maturity   = gc("(?i)\\bmat\\b", "TRS2\\.sos", "Gu\\.mat"),
    Senescence = gc("(?i)\\bsen\\b", "TRS2\\.eos", "Gu\\.sen"),
    Dormancy   = gc("(?i)\\beos\\b", "TRS1\\.eos", "Gu\\.eos")
  )
}

cat("══ LETTURA WAV ══\n")
files <- list.files(WAV_DIR, pattern = "\\.wav$",
                    full.names = TRUE, ignore.case = TRUE)
if (length(files) == 0) stop("Nessun WAV trovato in: ", WAV_DIR)

nomi <- tools::file_path_sans_ext(basename(files))
cat(sprintf("Siti: %d — %s\n\n", length(nomi), paste(nomi, collapse = ", ")))

glob_list      <- vector("list", length(nomi))
mens_list      <- vector("list", length(nomi))
sfm_list       <- vector("list", length(nomi))
evi_list       <- vector("list", length(nomi))
pheno_wav_list <- vector("list", length(nomi))

for (i in seq_along(files)) {
  nm <- nomi[i]
  cat(sprintf("[%02d/%02d] %s\n", i, length(files), nm))

  wav <- readWave(files[i])
  sr  <- wav@samp.rate
  if (wav@stereo) wav <- tuneR::mono(wav, "left")
  sig <- wav@left / (2^(wav@bit - 1))
  sig <- sig - mean(sig)
  n   <- length(sig)
  total_sec <- n / sr

  # ── PARTE A: metriche sul WAV intero ───────────────────────────────────────
  cat("  A: metriche globali...")
  full_m <- metriche_chunk(sig, sr, wav@bit)

  # Timing picco (secondo con RMS massima — proxy picco produttività)
  seg_len <- n %/% 60L
  rms_sec <- sapply(seq_len(60L), function(j) {
    idx <- ((j - 1) * seg_len + 1):(j * seg_len)
    sqrt(mean(sig[idx]^2))
  })
  pk_sec  <- which.max(rms_sec)
  pk_mese <- pmin(ceiling(pk_sec / 5), 12)

  # Asimmetria: ratio tempo_salita / tempo_discesa
  rms_cum <- cumsum(rms_sec)
  t_half  <- which(rms_cum >= rms_cum[60] / 2)[1]
  asimm   <- t_half / max(60 - t_half, 1)

  # EVI ricostruzione su intero WAV: energia banda 440-880 Hz per secondo
  n2    <- n %/% 2L + 1L
  freqs <- seq(0, sr / 2, length.out = n2)

  evi_sec <- sapply(seq_len(60L), function(j) {
    idx <- ((j - 1) * seg_len + 1):(j * seg_len)
    if (max(idx) > n) return(NA_real_)
    chunk <- sig[idx]
    fv    <- Mod(fft(chunk))[1:(length(chunk) %/% 2L + 1L)]^2
    fr    <- seq(0, sr / 2, length.out = length(fv))
    sum(fv[fr >= 440 & fr <= 880])
  })
  # Normalizza energia EVI → range originale EVI (da fluxes_ranges)
  evi_min <- min(evi_sec, na.rm = TRUE)
  evi_max <- max(evi_sec, na.rm = TRUE)
  evi_rec <- evi_lo + (evi_sec - evi_min) / (evi_max - evi_min + 1e-12) * (evi_hi - evi_lo)

  # Statistiche EVI ricostruito
  evi_doy_sec <- round(seq_len(60L) * (N_DOY / 60))
  evi_stats <- data.frame(
    evi_n       = sum(!is.na(evi_rec)),
    evi_mean    = mean(evi_rec, na.rm = TRUE),
    evi_max     = max(evi_rec,  na.rm = TRUE),
    evi_min     = min(evi_rec,  na.rm = TRUE),
    evi_range   = diff(range(evi_rec, na.rm = TRUE)),
    evi_doy_max = evi_doy_sec[which.max(evi_rec)],
    evi_sd      = sd(evi_rec,   na.rm = TRUE)
  )

  glob_list[[i]] <- data.frame(
    sito               = nm,
    picco_sec          = pk_sec,
    picco_mese         = pk_mese,
    asimmetria         = round(asimm, 3),
    energia_totale     = round(sum(sig^2) / n, 5),
    rms_globale        = round(sqrt(mean(sig^2)), 5),
    full_sh            = round(full_m$sh,       6),
    full_th            = round(full_m$th,       6),
    full_H             = round(full_m$H,        6),
    full_cent          = round(full_m$cent,     4),
    full_sfm           = round(full_m$sfm,      10),
    full_skewness      = round(full_m$skewness, 6),
    full_kurtosis      = round(full_m$kurtosis, 6),
    full_rms           = round(full_m$rms,      5),
    full_e_gpp         = round(full_m$e_gpp,    6),
    full_e_reco        = round(full_m$e_reco,   6),
    full_e_nee         = round(full_m$e_nee,    6),
    full_e_evi         = round(full_m$e_evi,    6),
    full_ratio_gpp_reco = round(full_m$ratio_gpp_reco, 6),
    full_cent_gpp      = round(full_m$cent_gpp,  4),
    full_cent_reco     = round(full_m$cent_reco, 4),
    full_cent_nee      = round(full_m$cent_nee,  4),
    full_ACI           = round(full_m$ACI,       4),
    full_ADI           = round(full_m$ADI,       6),
    full_AEI           = round(full_m$AEI,       6),
    full_BI            = round(full_m$BI,        4),
    ACI_mean           = NA_real_,   # riempito nella Parte B
    evi_stats
  )
  cat(" OK\n")

  # ── PARTE B: metriche mensili (12 finestre da 5 sec) ───────────────────────
  cat("  B: metriche mensili...")
  mens_rows <- vector("list", N_MESI)
  aci_vals  <- numeric(N_MESI)

  for (m in seq_len(N_MESI)) {
    s1    <- round((m - 1) * WIN_SEC * sr) + 1L
    s2    <- min(round(m * WIN_SEC * sr), n)
    chunk <- sig[s1:s2]
    # Padding se necessario
    n_tgt <- round(WIN_SEC * sr)
    if (length(chunk) < n_tgt)
      chunk <- c(chunk, rep(0, n_tgt - length(chunk)))

    mm <- metriche_chunk(chunk, sr, wav@bit)
    aci_vals[m] <- mm$ACI

    mens_rows[[m]] <- setNames(
      as.data.frame(mm),
      paste0(MESI_LAB[m], "_", names(mm))
    )
  }

  glob_list[[i]]$ACI_mean <- round(mean(aci_vals, na.rm = TRUE), 4)

  mens_wide <- do.call(cbind, mens_rows)
  mens_list[[i]] <- data.frame(sito = nm, mens_wide)
  cat(" OK\n")

  # ── PARTE C: SFM giornaliero (60 sec → 365 DOY per interpolazione) ─────────
  cat("  C: SFM giornaliero...")
  sfm_sec <- sapply(seq_len(60L), function(j) {
    idx <- ((j - 1) * seg_len + 1):(j * seg_len)
    if (max(idx) > n) return(NA_real_)
    chunk <- sig[idx]
    fv    <- Mod(fft(chunk))[1:(length(chunk) %/% 2L + 1L)]^2
    fv    <- fv[fv > 0]
    if (length(fv) < 2) return(NA_real_)
    exp(mean(log(fv))) / mean(fv)
  })

  # Interpolazione lineare su 365 DOY
  t_sec <- seq_len(60L) * (N_DOY / 60)
  sfm_interp <- approx(t_sec, sfm_sec, xout = seq_len(N_DOY), rule = 2)$y

  sfm_list[[i]] <- data.frame(sito    = nm,
                               doy     = seq_len(N_DOY),
                               sfm_day = round(sfm_interp, 10))
  cat(" OK\n")

  # ── PARTE D: EVI ricostruito su DOY ────────────────────────────────────────
  evi_list[[i]] <- data.frame(
    sito  = nm,
    t_sec = seq_len(60L) * (total_sec / 60L),
    doy   = evi_doy_sec,
    evi   = round(evi_rec, 10)
  )

  # ── PARTE E: phenofit sulle serie di energia per banda (60 s → 365 DOY) ────
  cat("  E: WAV phenology...")

  # Energia per secondo in ciascuna banda di flusso
  band_sec <- t(sapply(seq_len(60L), function(j) {
    idx <- ((j - 1) * seg_len + 1):(j * seg_len)
    if (max(idx) > n) return(c(gpp=NA, reco=NA, nee_b=NA, evi_b=NA))
    ch <- sig[idx]
    fv <- Mod(fft(ch))[1:(length(ch) %/% 2L + 1L)]^2
    fr <- seq(0, sr / 2, length.out = length(fv))
    c(gpp   = sum(fv[fr >= BANDS$gpp[1]  & fr <= BANDS$gpp[2]]),
      reco  = sum(fv[fr >= BANDS$reco[1] & fr <= BANDS$reco[2]]),
      nee_b = sum(fv[fr >= BANDS$nee[1]  & fr <= BANDS$nee[2]]),
      evi_b = evi_sec[j])   # already computed in Part A
  }))
  band_sec <- as.data.frame(band_sec)

  # DOY dei centroidi temporali di ciascun secondo WAV
  t_sec_doy <- round(seq(N_DOY / (2 * 60), N_DOY, length.out = 60))
  doy_seq   <- seq_len(N_DOY)

  interp365 <- function(x) {
    ok <- !is.na(x)
    if (sum(ok) < 4) return(rep(NA_real_, N_DOY))
    approx(t_sec_doy[ok], x[ok], xout = doy_seq, rule = 2)$y
  }

  ph_gpp_wav  <- run_flux_phenofit(interp365(band_sec$gpp),   doy_seq)
  ph_reco_wav <- run_flux_phenofit(interp365(band_sec$reco),  doy_seq)
  ph_nee_wav  <- run_flux_phenofit(interp365(band_sec$nee_b), doy_seq)
  ph_evi_wav  <- run_flux_phenofit(interp365(band_sec$evi_b), doy_seq)

  pheno_wav_list[[i]] <- data.frame(
    sito                    = nm,
    wav_gpp_greenup         = ph_gpp_wav$Greenup,
    wav_gpp_maturity        = ph_gpp_wav$Maturity,
    wav_gpp_senescence      = ph_gpp_wav$Senescence,
    wav_gpp_dormancy        = ph_gpp_wav$Dormancy,
    wav_reco_greenup        = ph_reco_wav$Greenup,
    wav_reco_maturity       = ph_reco_wav$Maturity,
    wav_reco_senescence     = ph_reco_wav$Senescence,
    wav_reco_dormancy       = ph_reco_wav$Dormancy,
    wav_nee_greenup         = ph_nee_wav$Greenup,
    wav_nee_maturity        = ph_nee_wav$Maturity,
    wav_nee_senescence      = ph_nee_wav$Senescence,
    wav_nee_dormancy        = ph_nee_wav$Dormancy,
    wav_evi_greenup         = ph_evi_wav$Greenup,
    wav_evi_maturity        = ph_evi_wav$Maturity,
    wav_evi_senescence      = ph_evi_wav$Senescence,
    wav_evi_dormancy        = ph_evi_wav$Dormancy
  )
  cat(" OK\n")

  cat(sprintf("  → picco mese: %s | ACI medio: %.1f | EVI medio: %.3f\n",
              MESI_LAB[pk_mese],
              glob_list[[i]]$ACI_mean,
              glob_list[[i]]$evi_mean))
}

# ══════════════════════════════════════════════════════════════════════════════
# ASSEMBLAGGIO DATASET FINALI
# ══════════════════════════════════════════════════════════════════════════════

cat("\n══ ASSEMBLAGGIO ══\n")

mch       <- do.call(rbind, glob_list)
mcm       <- do.call(rbind, mens_list)
sfm       <- do.call(rbind, sfm_list)
evi       <- do.call(rbind, evi_list)
pheno_wav <- do.call(rbind, pheno_wav_list)

cat(sprintf("metriche globali:  %d siti × %d colonne\n", nrow(mch), ncol(mch)))
cat(sprintf("metriche mensili:  %d siti × %d colonne\n", nrow(mcm), ncol(mcm)))
cat(sprintf("SFM giornaliero:   %d righe\n", nrow(sfm)))
cat(sprintf("EVI ricostruito:   %d righe\n", nrow(evi)))
cat(sprintf("WAV phenology:     %d siti × %d colonne\n", nrow(pheno_wav), ncol(pheno_wav)))

# ══════════════════════════════════════════════════════════════════════════════
# PCA METRICHE CHAOS
# Per confronto con PCA metriche classiche (Procrustes in script 04)
# ══════════════════════════════════════════════════════════════════════════════

cat("\n══ PCA METRICHE CHAOS ══\n")

feat_chaos <- c(
  "picco_mese","energia_totale",
  "full_sh","full_H","full_cent","full_sfm","full_skewness","full_kurtosis",
  "full_e_gpp","full_e_reco","full_e_nee","full_e_evi",
  "full_ratio_gpp_reco","full_cent_gpp","full_cent_reco","full_cent_nee",
  "full_ACI","full_ADI","full_AEI","full_BI","ACI_mean",
  "evi_mean","evi_range","evi_doy_max","evi_sd",
  paste0(MESI_LAB, "_sh"),
  paste0(MESI_LAB, "_H"),
  paste0(MESI_LAB, "_cent"),
  paste0(MESI_LAB, "_sfm"),
  paste0(MESI_LAB, "_ACI"),
  paste0(MESI_LAB, "_ratio_gpp_reco")
)

# Unisci globali e mensili
df_pca <- mch %>%
  left_join(mcm %>% select(sito, starts_with("Gen_"), starts_with("Feb_"),
                            starts_with("Mar_"), starts_with("Apr_"),
                            starts_with("Mag_"), starts_with("Giu_"),
                            starts_with("Lug_"), starts_with("Ago_"),
                            starts_with("Set_"), starts_with("Ott_"),
                            starts_with("Nov_"), starts_with("Dic_")),
            by = "sito")

feat_ok <- intersect(feat_chaos, names(df_pca))
mat_pca <- df_pca %>% select(all_of(feat_ok)) %>% as.matrix()
rownames(mat_pca) <- df_pca$sito

# Imputa NA con media colonna, rimuovi colonne a varianza zero
mat_pca <- apply(mat_pca, 2, function(x) {x[is.na(x)] <- mean(x, na.rm = TRUE); x})
var_ok  <- apply(mat_pca, 2, function(x) {v <- var(x, na.rm=TRUE); !is.na(v) && v > 0})
mat_pca <- mat_pca[, var_ok, drop = FALSE]

cat(sprintf("Feature usate: %d | Siti: %d\n", ncol(mat_pca), nrow(mat_pca)))

pca   <- prcomp(mat_pca, scale. = TRUE, center = TRUE)
var_e <- summary(pca)$importance[2, ] * 100
cat("Varianza spiegata:\n")
for (k in 1:min(5, length(var_e)))
  cat(sprintf("  PC%d: %.1f%%  cum: %.1f%%\n", k, var_e[k], sum(var_e[1:k])))

top1 <- names(head(sort(abs(pca$rotation[, 1]), decreasing = TRUE), 5))
top2 <- names(head(sort(abs(pca$rotation[, 2]), decreasing = TRUE), 5))
cat("PC1:", paste(top1, collapse = ", "), "\n")
cat("PC2:", paste(top2, collapse = ", "), "\n")

scores      <- as.data.frame(pca$x)
scores$sito <- rownames(scores)

# Biplot L2: siti + loadings sovrapposti
rot_l2 <- as.data.frame(pca$rotation[, 1:2])
rot_l2$variable  <- rownames(rot_l2)
rot_l2$magnitude <- sqrt(rot_l2$PC1^2 + rot_l2$PC2^2)
rot_l2 <- head(rot_l2[order(rot_l2$magnitude, decreasing = TRUE), ], 12)
sf_l2  <- max(abs(scores[, c("PC1","PC2")])) / max(abs(rot_l2[, c("PC1","PC2")])) * 0.72
rot_l2$PC1s <- rot_l2$PC1 * sf_l2
rot_l2$PC2s <- rot_l2$PC2 * sf_l2

p_biplot_L2 <- ggplot() +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey75") +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey75") +
  geom_segment(data = rot_l2,
               aes(x = 0, y = 0, xend = PC1s, yend = PC2s),
               arrow  = arrow(length = unit(0.22, "cm"), type = "closed"),
               colour = "#1D9E75", linewidth = 0.65, alpha = 0.85) +
  ggrepel::geom_text_repel(data = rot_l2,
                            aes(x = PC1s, y = PC2s, label = variable),
                            colour = "#1D9E75", size = 2.8, fontface = "italic",
                            max.overlaps = 25, box.padding = 0.35) +
  geom_point(data = scores, aes(x = PC1, y = PC2),
             size = 3.8, colour = "#ef9f27") +
  ggrepel::geom_text_repel(data = scores, aes(x = PC1, y = PC2, label = sito),
                            colour = "grey20", size = 3.2, fontface = "bold",
                            max.overlaps = 25, box.padding = 0.4) +
  labs(title    = "L2 Biplot — CHAOS Acoustic Metrics",
       subtitle = sprintf("PC1=%.1f%%  |  PC2=%.1f%%  |  top 12 loadings (scaled)",
                          var_e[1], var_e[2]),
       x = sprintf("PC1 (%.1f%%)", var_e[1]),
       y = sprintf("PC2 (%.1f%%)", var_e[2])) +
  theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank())

print(p_biplot_L2)
ggsave(file.path(OUT_DIR, "biplot_L2.png"), p_biplot_L2,
       width = 10, height = 8, dpi = 250, bg = "white")

# ══════════════════════════════════════════════════════════════════════════════
# EIGENSOUND ANALYSIS  (SoundShape protocol — Rocha 2021, Meth. Ecol. Evol.)
#
# Background: Rocha (2021) introduced the eigensound method, which samples a
# spectrogram at a regular time × frequency grid, treats the resulting amplitude
# matrix as a "morphological shape", and applies PCA across samples. Sites then
# occupy positions in a "Sound Space" whose principal axes summarise the dominant
# modes of spectrotemporal variation.
#
# Transposition to CHAOS: each 60-second WAV encodes one annual flux cycle.
# Its spectrogram is a morphological fingerprint of that site's carbon dynamics.
# Sites with similar seasonal flux regimes occupy adjacent positions in Sound Space.
# The Sound Space PCA thus provides an independent acoustic ordination of sites
# that can be compared with the classical ecological ordination (L1 PCA).
#
# Grid: ES_N_TIME time steps × ES_N_FREQ frequency bins, restricted to 0–880 Hz
#       (the CHAOS signal band). Default: 60 × 50 = 3 000 points per site.
# ══════════════════════════════════════════════════════════════════════════════

cat("\n══ EIGENSOUND ANALYSIS (Sound Space PCA) ══\n")
if (!requireNamespace("ggrepel", quietly = TRUE))
  install.packages("ggrepel", quiet = TRUE)
library(ggrepel)

ES_N_TIME <- 60L    # time steps (one per WAV second)
ES_N_FREQ <- 50L    # frequency bins within 0–880 Hz
ES_F_MAX  <- 880    # Hz — ceiling of EVI band

# Build log-power spectrogram sampled at ES_N_FREQ equidistant bins ─────────
build_eigensound <- function(path) {
  wav  <- readWave(path)
  sr   <- wav@samp.rate
  if (wav@stereo) wav <- tuneR::mono(wav, "left")
  x    <- wav@left / (2^(wav@bit - 1))
  x    <- x - mean(x)
  n    <- length(x)
  seg  <- n %/% ES_N_TIME

  # Frequency bin edges (equal spacing 0 → ES_F_MAX)
  f_edges <- seq(0, ES_F_MAX, length.out = ES_N_FREQ + 1L)

  mat <- matrix(NA_real_, nrow = ES_N_TIME, ncol = ES_N_FREQ)
  for (i in seq_len(ES_N_TIME)) {
    idx   <- ((i - 1L) * seg + 1L):(i * seg)
    if (max(idx) > n) idx <- idx[idx <= n]
    chunk <- x[idx]
    n2    <- length(chunk) %/% 2L + 1L
    pwr   <- Mod(fft(chunk))^2 / length(chunk)
    pwr   <- pwr[1:n2]
    fq    <- seq(0, sr / 2, length.out = n2)

    for (j in seq_len(ES_N_FREQ)) {
      msk        <- fq >= f_edges[j] & fq < f_edges[j + 1L]
      mat[i, j]  <- if (any(msk)) mean(pwr[msk], na.rm = TRUE) else 0
    }
  }
  # Log-transform (standard amplitude stabilisation in soundscape ecology)
  as.vector(log1p(mat))   # flatten: 60 × 50 → 3 000-element vector
}

cat("Building eigensound vectors (60 time × 50 freq bins per site)...\n")
es_list <- lapply(seq_along(files), function(i) {
  cat(sprintf("  [%02d/%02d] %s\n", i, length(files), nomi[i]))
  build_eigensound(files[i])
})

es_mat           <- do.call(rbind, es_list)
rownames(es_mat) <- nomi

# Remove silent (zero-variance) frequency bins
es_var <- apply(es_mat, 2, var)
es_mat <- es_mat[, es_var > 1e-15, drop = FALSE]
cat(sprintf("Eigensound matrix: %d sites × %d active dimensions\n",
            nrow(es_mat), ncol(es_mat)))

# PCA in Sound Space ─────────────────────────────────────────────────────────
pca_es <- prcomp(es_mat, scale. = TRUE, center = TRUE)
ve_es  <- summary(pca_es)$importance[2L, ] * 100
cat(sprintf("Sound Space PCA: SPC1=%.1f%%  SPC2=%.1f%%  SPC3=%.1f%%\n",
            ve_es[1], ve_es[2], ve_es[3]))

n_es_pc          <- min(5L, ncol(pca_es$x))
scores_es        <- as.data.frame(pca_es$x[, seq_len(n_es_pc), drop = FALSE])
colnames(scores_es) <- paste0("SPC", seq_len(n_es_pc))
scores_es$sito   <- nomi

# Sound Space biplot ─────────────────────────────────────────────────────────
p_ss <- ggplot(scores_es, aes(x = SPC1, y = SPC2, label = sito)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey70") +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey70") +
  geom_point(size = 3.5, colour = "#E15759") +
  geom_text_repel(size = 3, colour = "grey30", max.overlaps = 20) +
  labs(
    title    = "Sound Space — Eigensound PCA",
    subtitle = sprintf(
      "SPC1=%.1f%%  SPC2=%.1f%%  |  Grid: %d t × %d f  |  0–880 Hz",
      ve_es[1], ve_es[2], ES_N_TIME, ES_N_FREQ),
    x = sprintf("SPC1 (%.1f%%)", ve_es[1]),
    y = sprintf("SPC2 (%.1f%%)", ve_es[2])
  ) +
  theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank())

print(p_ss)
ggsave(file.path(OUT_DIR, "soundspace_biplot.png"), p_ss,
       width = 7, height = 6, dpi = 200)

# ══════════════════════════════════════════════════════════════════════════════
# ACOUSTIC NICHE PARTITIONING
#
# Krause (1993) Acoustic Niche Hypothesis: in a healthy soundscape each species
# occupies a unique frequency-time niche. In CHAOS each flux variable is
# encoded in a dedicated frequency band (the acoustic niche of that process).
# This section quantifies:
#   (1) Seasonal band dominance — which process "dominates" the soundscape
#       in each season (fraction of 0–880 Hz energy per band per quarter).
#   (2) Band coherence — temporal cross-correlation between bands.
#       High r(GPP ↔ RECO) = tightly coupled niches (no temporal separation).
#       Low r = niches are temporally partitioned (metabolic decoupling).
#   (3) CHAOS-NDSI — analogue of the Normalized Difference Soundscape Index
#       (Kasten et al. 2012): ratio of "productive" (GPP+EVI) to "respiratory"
#       (RECO+NEE) energy. High NDSI-chaos → photosynthetically dominated year.
# ══════════════════════════════════════════════════════════════════════════════

cat("\n══ ACOUSTIC NICHE PARTITIONING ══\n")

# Per-second energy in each acoustic niche band ──────────────────────────────
build_band_ts <- function(path) {
  wav <- readWave(path)
  sr  <- wav@samp.rate
  if (wav@stereo) wav <- tuneR::mono(wav, "left")
  x   <- wav@left / (2^(wav@bit - 1))
  x   <- x - mean(x)
  n   <- length(x)
  seg <- n %/% N_SEC

  do.call(rbind, lapply(seq_len(N_SEC), function(i) {
    idx   <- ((i - 1L) * seg + 1L):(i * seg)
    if (max(idx) > n) idx <- idx[idx <= n]
    chunk <- x[idx]
    n2    <- length(chunk) %/% 2L + 1L
    pwr   <- Mod(fft(chunk))^2
    pwr   <- pwr[1:n2]
    fq    <- seq(0, sr / 2, length.out = n2)
    c(nee_e  = sum(pwr[fq >= 27.5 & fq <=  55]),
      gpp_e  = sum(pwr[fq >= 55   & fq <= 110]),
      reco_e = sum(pwr[fq >= 220  & fq <= 330]),
      evi_e  = sum(pwr[fq >= 440  & fq <= 880]))
  }))
}

cat("Computing band energy time series...\n")
band_ts_list <- lapply(seq_along(files), function(i) {
  cat(sprintf("  [%02d/%02d] %s\n", i, length(files), nomi[i]))
  ts <- as.data.frame(build_band_ts(files[i]))
  data.frame(sito = nomi[i], second = seq_len(N_SEC), ts)
})
df_band_ts <- do.call(rbind, band_ts_list)

# Seasonal band dominance ────────────────────────────────────────────────────
# Seasons mapped to WAV seconds (60 sec = 1 year, ~5 sec/month):
#   Winter: sec 1–10 + 51–60  |  Spring: 11–25  |  Summer: 26–42  |  Autumn: 43–50
season_of <- function(s) {
  dplyr::case_when(
    s <= 10 | s >= 51 ~ "Winter",
    s <= 25            ~ "Spring",
    s <= 42            ~ "Summer",
    TRUE               ~ "Autumn"
  )
}

df_band_dom <- df_band_ts %>%
  mutate(
    season  = season_of(second),
    tot_e   = nee_e + gpp_e + reco_e + evi_e + 1e-20,
    frac_nee  = nee_e  / tot_e,
    frac_gpp  = gpp_e  / tot_e,
    frac_reco = reco_e / tot_e,
    frac_evi  = evi_e  / tot_e
  ) %>%
  group_by(sito, season) %>%
  summarise(across(starts_with("frac_"), mean, na.rm = TRUE), .groups = "drop")

# Band coherence (acoustic niche temporal overlap) ───────────────────────────
band_coherence <- do.call(rbind, lapply(nomi, function(nm) {
  ts <- df_band_ts[df_band_ts$sito == nm, ]
  # Temporal correlation between niches (Pearson)
  r_gpp_reco <- cor(ts$gpp_e,  ts$reco_e, use = "complete.obs")
  r_gpp_evi  <- cor(ts$gpp_e,  ts$evi_e,  use = "complete.obs")
  r_nee_gpp  <- cor(ts$nee_e,  ts$gpp_e,  use = "complete.obs")
  r_nee_reco <- cor(ts$nee_e,  ts$reco_e, use = "complete.obs")

  # Peak-lag between GPP niche and RECO niche (ccf at lag ±10 sec)
  cc      <- ccf(ts$gpp_e, ts$reco_e, lag.max = 10L, plot = FALSE)
  peak_lag <- cc$lag[which.max(abs(cc$acf))]

  # CHAOS-NDSI: productive (GPP+EVI high-freq) vs respiratory (NEE+RECO low-freq)
  # Analogous to NDSI = (biophony – anthrophony) / (biophony + anthrophony)
  prod_e  <- ts$gpp_e  + ts$evi_e
  resp_e  <- ts$nee_e  + ts$reco_e
  ndsi_c  <- mean((prod_e - resp_e) / (prod_e + resp_e + 1e-20), na.rm = TRUE)

  data.frame(
    sito           = nm,
    r_gpp_reco     = round(r_gpp_reco, 4),
    r_gpp_evi      = round(r_gpp_evi,  4),
    r_nee_gpp      = round(r_nee_gpp,  4),
    r_nee_reco     = round(r_nee_reco, 4),
    peak_lag_GPP_RECO = peak_lag,   # seconds; + = RECO peaks after GPP
    ndsi_chaos     = round(ndsi_c,  4)
  )
}))

cat("\n── Band coherence (acoustic niche temporal overlap) ──\n")
print(band_coherence)

# Stacked area plot: band dominance per site ─────────────────────────────────
df_dom_long <- df_band_dom %>%
  tidyr::pivot_longer(cols = starts_with("frac_"),
                      names_to  = "band",
                      values_to = "fraction") %>%
  mutate(
    band   = factor(gsub("frac_", "", band),
                    levels = c("nee","gpp","reco","evi"),
                    labels = c("NEE 28–55 Hz","GPP 55–110 Hz",
                               "RECO 220–330 Hz","EVI 440–880 Hz")),
    season = factor(season, levels = c("Winter","Spring","Summer","Autumn"))
  )

p_niche <- ggplot(df_dom_long,
                  aes(x = season, y = fraction, fill = band, group = band)) +
  geom_col(position = "stack", width = 0.8) +
  scale_fill_manual(values = c(
    "NEE 28–55 Hz"    = "#4E79A7",
    "GPP 55–110 Hz"   = "#59A14F",
    "RECO 220–330 Hz" = "#E15759",
    "EVI 440–880 Hz"  = "#F28E2B")) +
  facet_wrap(~sito, ncol = 5) +
  labs(title = "Acoustic Niche Partitioning — seasonal band dominance",
       subtitle = paste0("Fraction of total 0–880 Hz energy per flux band per season\n",
                         "Krause (1993): each flux variable occupies a distinct frequency niche"),
       x = NULL, y = "Energy fraction", fill = "Acoustic niche") +
  theme_minimal(base_size = 9) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        panel.grid.minor = element_blank(),
        legend.position  = "bottom")

print(p_niche)
ggsave(file.path(OUT_DIR, "niche_partitioning.png"), p_niche,
       width = 14, height = 10, dpi = 200)

write.csv(scores_es,     file.path(OUT_DIR, "pca_eigensound_scores.csv"), row.names = FALSE)
write.csv(df_band_dom,   file.path(OUT_DIR, "band_dominance.csv"),        row.names = FALSE)
write.csv(band_coherence,file.path(OUT_DIR, "band_coherence.csv"),        row.names = FALSE)

cat("pca_eigensound_scores.csv  —", nrow(scores_es),     "siti\n")
cat("band_dominance.csv         —", nrow(df_band_dom),   "righe\n")
cat("band_coherence.csv         —", nrow(band_coherence),"siti\n")

# ══════════════════════════════════════════════════════════════════════════════
# DIAGNOSTICA
# ══════════════════════════════════════════════════════════════════════════════

cat("\n══ DIAGNOSTICA ══\n")
cat("── Picchi stagionali ──\n")
cat(sprintf("  Picco più precoce: %-12s mese %s\n",
            mch$sito[which.min(mch$picco_mese)],
            MESI_LAB[min(mch$picco_mese)]))
cat(sprintf("  Picco più tardivo: %-12s mese %s\n",
            mch$sito[which.max(mch$picco_mese)],
            MESI_LAB[max(mch$picco_mese)]))
cat("\n── Bilancio carbonio (GPP/RECO ratio) ──\n")
cat(sprintf("  Sink più forte (ratio più alto):  %-12s %.3f\n",
            mch$sito[which.max(mch$full_ratio_gpp_reco)],
            max(mch$full_ratio_gpp_reco, na.rm = TRUE)))
cat(sprintf("  Source più forte (ratio più basso): %-12s %.3f\n",
            mch$sito[which.min(mch$full_ratio_gpp_reco)],
            min(mch$full_ratio_gpp_reco, na.rm = TRUE)))
cat("\n── Diversità acustica (Shannon) ──\n")
cat(sprintf("  Massima diversità: %-12s %.4f\n",
            mch$sito[which.max(mch$full_sh)], max(mch$full_sh, na.rm = TRUE)))
cat(sprintf("  Minima diversità:  %-12s %.4f\n",
            mch$sito[which.min(mch$full_sh)], min(mch$full_sh, na.rm = TRUE)))
cat("\n── EVI ricostruito ──\n")
cat(sprintf("  EVI medio max: %-12s %.3f\n",
            mch$sito[which.max(mch$evi_mean)], max(mch$evi_mean, na.rm = TRUE)))
cat(sprintf("  Stagionalità EVI max: %-12s %.3f\n",
            mch$sito[which.max(mch$evi_range)], max(mch$evi_range, na.rm = TRUE)))

# ══════════════════════════════════════════════════════════════════════════════
# SALVATAGGIO
# ══════════════════════════════════════════════════════════════════════════════

cat("\n══ SALVATAGGIO ══\n")
write.csv(mch,       file.path(OUT_DIR, "metriche_chaos_globali.csv"),  row.names = FALSE)
write.csv(mcm,       file.path(OUT_DIR, "metriche_chaos_mensili.csv"),  row.names = FALSE)
write.csv(sfm,       file.path(OUT_DIR, "sfm_giornaliera.csv"),         row.names = FALSE)
write.csv(evi,       file.path(OUT_DIR, "evi_ricostruito.csv"),         row.names = FALSE)
write.csv(scores,    file.path(OUT_DIR, "pca_chaos_scores.csv"),        row.names = FALSE)
write.csv(pheno_wav, file.path(OUT_DIR, "pheno_wav.csv"),               row.names = FALSE)

cat("metriche_chaos_globali.csv  —", nrow(mch), "siti ×", ncol(mch), "colonne\n")
cat("metriche_chaos_mensili.csv  —", nrow(mcm), "siti ×", ncol(mcm), "colonne\n")
cat("sfm_giornaliera.csv         —", nrow(sfm), "righe\n")
cat("evi_ricostruito.csv         —", nrow(evi), "righe\n")
cat("pca_chaos_scores.csv        —", nrow(scores), "siti\n")
cat("\n══ SCRIPT 02 COMPLETATO ══\n")
