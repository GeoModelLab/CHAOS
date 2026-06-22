# ══════════════════════════════════════════════════════════════
# build_annual_soundscape.R  — v2 unificato
#
# PARTE 1: Calcola indici bioacustici (ACI, NDSI, H, BI)
#          su WAV reali da ZIP mensili
# PARTE 2: Calcola indici su WAV sintetico CHAOS
#          (12 finestre uguali da total_sec/12)
# PARTE 3: Estrae distorsione armonica dal WAV sintetico
#          come proxy del CV giornaliero (circadiano compresso)
# PARTE 4: Confronto sistematico su tre scale:
#          a) Stagionale dekadaleTD (n=36)
#          b) Mensile con distribuzione (mediana + IQR + p10-p90)
#          c) Circadiano: distorsione WAV vs ampiezza circadiana reale
#
# Pacchetti:
# install.packages(c("tuneR","seewave","soundecology",
#                    "dplyr","tidyr","ggplot2","patchwork","lubridate"))
# ══════════════════════════════════════════════════════════════

library(tuneR)
library(seewave)
library(soundecology)
library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)
library(lubridate)

# ─────────────────────────────────────────────────────────────
#  CONFIGURAZIONE
# ─────────────────────────────────────────────────────────────

ZIP_DIR    <- r"(C:\Users\USER\OneDrive\risoux)"
OUT_DIR    <- r"(C:\Users\USER\OneDrive\risouxSampled)"
TEMP_DIR   <- r"(C:\dati\temp)"
SYNTH_WAV  <- r"(C:\progetti\CHAOS\data\wav\IT-Col.wav)"
YEAR       <- 2019
SKIP_REAL  <- FALSE   # TRUE = salta parte 1 se real_indices.csv esiste

MESI_LAB   <- c("Gen","Feb","Mar","Apr","Mag","Giu",
                "Lug","Ago","Set","Ott","Nov","Dic")

# ─────────────────────────────────────────────────────────────

dir.create(OUT_DIR,  showWarnings=FALSE, recursive=TRUE)
dir.create(TEMP_DIR, showWarnings=FALSE, recursive=TRUE)

# ── Utility: calcola indici ───────────────────────────────────
# ── Indici su WAV REALI (parametri standard letteratura) ─────
calc_indices_real <- function(wav) {
  tryCatch({
    if (wav@stereo) wav <- tuneR::mono(wav, "left")
    # Nessun downsample: 44100 Hz standard per SongMeter/AudioMoth
    # soundecology gestisce nativamente 44100 Hz
    aci  <- acoustic_complexity(wav)$AciTotAll_left
    ndsi <- ndsi(wav)$ndsi_left          # bande standard: 1-2kHz / 2-8kHz
    h    <- H(wav)
    bi   <- bioacoustic_index(wav)$left_area  # standard: 2-8kHz
    data.frame(ACI=aci, NDSI=ndsi, H=h, BI=bi)
  }, error = function(e) {
    message("calc_indices_real: ", conditionMessage(e))
    data.frame(ACI=NA, NDSI=NA, H=NA, BI=NA)
  })
}

# ── Indici su WAV SINTETICO CHAOS (bande ricalibrate sul segnale) ─
# Il segnale CHAOS arriva a max 880 Hz.
# NDSI standard (1-8 kHz) non ha senso: il segnale è tutto sotto 1kHz.
# Viene rimosso dal sintetico — verrà confrontato solo ACI, H, BI.
# BI ricalibrato su 0-1000 Hz con wl piccolo per finestre corte (~5sec).
calc_indices_synth <- function(wav) {
  tryCatch({
    if (wav@stereo) wav <- tuneR::mono(wav, "left")
    n_samp <- length(wav@left)
    wl_max <- 512
    while (wl_max * 4 > n_samp && wl_max > 64) wl_max <- wl_max %/% 2
    
    # Solo ACI e H: non dipendono da bande di frequenza e funzionano
    # su qualsiasi sr e durata. NDSI e BI non applicabili al sintetico
    # (segnale CHAOS < 880Hz, bande standard 1-8kHz sono vuote).
    aci <- acoustic_complexity(wav, fft_w=wl_max)$AciTotAll_left
    h   <- H(wav)
    
    data.frame(ACI=aci, NDSI=NA_real_, H=h, BI=NA_real_)
  }, error = function(e) {
    message("calc_indices_synth: ", conditionMessage(e))
    data.frame(ACI=NA, NDSI=NA, H=NA, BI=NA)
  })
}

parse_wav_name <- function(fname) {
  base  <- tools::file_path_sans_ext(basename(fname))
  parts <- strsplit(base, "_")[[1]]
  if (length(parts) < 3) return(NULL)
  tryCatch({
    d <- parts[2]; t <- parts[3]
    data.frame(
      year=as.integer(substr(d,1,4)), month=as.integer(substr(d,5,6)),
      day =as.integer(substr(d,7,8)), hour  =as.integer(substr(t,1,2)),
      minute=as.integer(substr(t,3,4)), second=as.integer(substr(t,5,6)),
      stringsAsFactors=FALSE)
  }, error=function(e) NULL)
}

norm01 <- function(x) {
  r <- range(x, na.rm=TRUE)
  if (diff(r) == 0) return(rep(0, length(x)))
  (x - r[1]) / diff(r)
}

# ══════════════════════════════════════════════════════════════
#  PARTE 1 — Indici sui WAV reali
# ══════════════════════════════════════════════════════════════

real_csv <- file.path(OUT_DIR, "real_indices.csv")

if (!SKIP_REAL) {
  cat("\n[PARTE 1] Indici sui WAV reali...\n")
  zip_files <- sort(list.files(ZIP_DIR, pattern="\\.zip$", full.names=TRUE))
  cat(sprintf("  ZIP: %d\n\n", length(zip_files)))
  all_rows <- list()
  
  for (zf in zip_files) {
    cat(sprintf("── %s ──\n", basename(zf)), flush=TRUE)
    members <- tryCatch(unzip(zf, list=TRUE)$Name,
                        error=function(e){cat("  ERRORE ZIP\n"); character(0)})
    wav_members <- members[grepl("\\.wav$", members, ignore.case=TRUE)]
    cat(sprintf("  %d WAV\n", length(wav_members)), flush=TRUE)
    
    for (i in seq_along(wav_members)) {
      info <- parse_wav_name(wav_members[i])
      if (is.null(info)) next
      tryCatch({
        out_path <- unzip(zf, files=wav_members[i],
                          exdir=TEMP_DIR, junkpaths=TRUE)
        idx <- calc_indices_real(readWave(out_path))
        file.remove(out_path)
        all_rows[[length(all_rows)+1]] <- cbind(info, idx)
      }, error=function(e){})
      if (i %% 100 == 0)
        cat(sprintf("  %d/%d\n", i, length(wav_members)), flush=TRUE)
    }
    if (length(all_rows) > 0)
      write.csv(bind_rows(all_rows), real_csv, row.names=FALSE)
  }
  
  real_df <- bind_rows(all_rows)
  write.csv(real_df, real_csv, row.names=FALSE)
  unlink(TEMP_DIR, recursive=TRUE)
  cat(sprintf("\n  ✓ %d file → %s\n", nrow(real_df), real_csv))
  
} else {
  cat("\n[PARTE 1] SKIP\n")
  real_df <- read.csv(real_csv)
}

# ══════════════════════════════════════════════════════════════
#  PARTE 2 — Indici sul WAV sintetico (12 finestre uguali)
# ══════════════════════════════════════════════════════════════

cat("\n[PARTE 2] Indici WAV sintetico...\n")
synth_wav <- readWave(SYNTH_WAV)
sr        <- synth_wav@samp.rate
total_sec <- length(synth_wav@left) / sr
# 5 secondi ESATTI = 240000 campioni @ 48kHz
# total_sec/12 = 4.9842s = 239240 camp → ACI crasha (soglia interna)
win_sec   <- 5.0

cat(sprintf("  sr=%dHz  durata=%.3fs  finestra=%.1fs\n",
            sr, total_sec, win_sec))

synth_rows <- list()
for (m in 1:12) {
  s1    <- (m-1) * win_sec * sr + 1
  s2    <- min(m * win_sec * sr, length(synth_wav@left))
  chunk <- as.numeric(synth_wav@left[s1:s2])
  chunk <- chunk - mean(chunk)
  # Padding con zeri se l'ultimo mese è più corto (WAV non multiplo di 5s)
  n_target <- win_sec * sr
  if (length(chunk) < n_target)
    chunk <- c(chunk, rep(0L, n_target - length(chunk)))
  win <- Wave(left=chunk, samp.rate=sr,
              bit=synth_wav@bit, pcm=synth_wav@pcm)
  idx <- calc_indices_synth(win)
  synth_rows[[m]] <- data.frame(month=m, mese=MESI_LAB[m],
                                win_sec=win_sec, n_samp=s2-s1+1, idx)
  cat(sprintf("  %s → ACI=%.1f NDSI=%.3f H=%.3f BI=%.1f\n",
              MESI_LAB[m],
              ifelse(is.na(idx$ACI),0,idx$ACI),
              ifelse(is.na(idx$NDSI),0,idx$NDSI),
              ifelse(is.na(idx$H),0,idx$H),
              ifelse(is.na(idx$BI),0,idx$BI)))
}

synth_df <- bind_rows(synth_rows)
synth_na  <- sum(is.na(synth_df[,c("ACI","NDSI","H","BI")]))

write.csv(synth_df, file.path(OUT_DIR,"synth_indices.csv"), row.names=FALSE)

# ══════════════════════════════════════════════════════════════
#  PARTE 3 — Distorsione armonica dal WAV sintetico
#             proxy del CV giornaliero (circadiano compresso)
#
#  Il WaveShaper in CHAOS è modulato dal CV giornaliero GPP/RECO:
#  alta distorsione = alta variabilità fotosintetica giornaliera
#  Misuriamo THD (Total Harmonic Distortion) ed entropia spettrale
#  per ogni secondo del WAV nelle bande degli oscillatori.
#  Questa distorsione viene poi confrontata con l'ampiezza del
#  ciclo circadiano degli indici bioacustici reali (mese per mese).
# ══════════════════════════════════════════════════════════════

cat("\n[PARTE 3] Distorsione armonica (proxy circadiano)...\n")

sig      <- synth_wav@left / (2^(synth_wav@bit-1))
sig      <- sig - mean(sig)
n_sec_w  <- 60L
seg_len  <- length(sig) %/% n_sec_w

# Funzioni di analisi spettrale in R puro
thd_banda <- function(chunk, sr, f_lo, f_hi, n_harm=4) {
  n2  <- length(chunk) %/% 2 + 1
  fv  <- Mod(fft(chunk))[1:n2]^2
  fr  <- seq(0, sr/2, length.out=n2)
  msk <- fr >= f_lo & fr <= f_hi
  if (!any(msk) || sum(fv[msk]) < 1e-20) return(NA_real_)
  fc  <- sum(fr[msk]*fv[msk]) / sum(fv[msk])   # centroide = fondamentale
  w   <- 0.15
  e1  <- sum(fv[fr>=fc*(1-w) & fr<=fc*(1+w)])
  if (e1 < 1e-20) return(NA_real_)
  e_h <- sum(sapply(2:n_harm, function(k) {
    fk <- min(fc*k, sr/2)
    sum(fv[fr>=fk*(1-w) & fr<=fk*(1+w)])
  }))
  sqrt(e_h) / (sqrt(e1) + 1e-10)
}

spectral_entropy_banda <- function(chunk, sr, f_lo, f_hi) {
  n2  <- length(chunk) %/% 2 + 1
  fv  <- Mod(fft(chunk))[1:n2]^2
  fr  <- seq(0, sr/2, length.out=n2)
  msk <- fr >= f_lo & fr <= f_hi
  if (!any(msk)) return(NA_real_)
  p   <- fv[msk]; s <- sum(p)
  if (s < 1e-20) return(NA_real_)
  p   <- p/s; p <- p[p > 0]
  -sum(p * log(p))
}

dist_rows <- vector("list", n_sec_w)
for (i in seq_len(n_sec_w)) {
  chunk <- sig[((i-1)*seg_len+1):(i*seg_len)]
  chunk <- chunk - mean(chunk)
  dist_rows[[i]] <- data.frame(
    sec      = i,
    month    = pmin(ceiling(i/5), 12),
    mese     = MESI_LAB[pmin(ceiling(i/5), 12)],
    # GPP band 55-110 Hz (invertito: più GPP = freq bassa)
    gpp_thd  = thd_banda(chunk, sr, 55,  110),
    gpp_ent  = spectral_entropy_banda(chunk, sr, 55,  110),
    # RECO band 220-330 Hz
    reco_thd = thd_banda(chunk, sr, 220, 330),
    reco_ent = spectral_entropy_banda(chunk, sr, 220, 330),
    # EVI band 440-880 Hz
    evi_thd  = thd_banda(chunk, sr, 440, 880)
  )
}
dist_df <- bind_rows(dist_rows)
cat(sprintf("  Distorsione estratta: %d secondi\n", nrow(dist_df)))
cat(sprintf("  GPP_THD range: [%.3f, %.3f]\n",
            min(dist_df$gpp_thd,na.rm=TRUE),
            max(dist_df$gpp_thd,na.rm=TRUE)))
write.csv(dist_df, file.path(OUT_DIR,"distorsione_wav.csv"), row.names=FALSE)

# ══════════════════════════════════════════════════════════════
#  PARTE 4 — Confronto sistematico
# ══════════════════════════════════════════════════════════════

cat("\n[PARTE 4] Confronto sistematico...\n")

# Preprocessing reali
real_df <- real_df %>%
  mutate(
    doy = yday(as.Date(paste(year, month, day, sep="-"))),
    dek = pmin(ceiling(doy/10), 36)
  )

# Distorsione aggregata per mese
dist_m <- dist_df %>%
  group_by(month) %>%
  summarise(
    gpp_thd  = mean(gpp_thd,  na.rm=TRUE),
    gpp_ent  = mean(gpp_ent,  na.rm=TRUE),
    reco_thd = mean(reco_thd, na.rm=TRUE),
    evi_thd  = mean(evi_thd,  na.rm=TRUE),
    .groups="drop"
  )

# ── 4a. Stagionale dekadal ──────────────────────────────────
cat("  4a: stagionale dekadal...\n")

# Dekade sintetiche (5 secondi per mese → 1 sec ~ 6 giorni)
dist_dek <- dist_df %>%
  mutate(dek = pmin(ceiling(((sec-1) * 365/60) / 10) + 1, 36)) %>%
  group_by(dek) %>%
  summarise(
    gpp_thd=mean(gpp_thd,na.rm=TRUE),
    gpp_ent=mean(gpp_ent,na.rm=TRUE),
    .groups="drop"
  )

real_dek <- real_df %>%
  group_by(dek) %>%
  summarise(
    ACI_m=mean(ACI,na.rm=TRUE),  ACI_sd=sd(ACI,na.rm=TRUE),
    NDSI_m=mean(NDSI,na.rm=TRUE),
    H_m=mean(H,na.rm=TRUE),
    BI_m=mean(BI,na.rm=TRUE),
    .groups="drop"
  )

dek_df <- left_join(real_dek, dist_dek, by="dek") %>%
  mutate(doy_mid = (dek-0.5)*10) %>%
  mutate(across(c(ACI_m,NDSI_m,H_m,BI_m,gpp_thd,gpp_ent), norm01,
                .names="{.col}_n"))

# Correlazioni
r_thd_ACI  <- cor(dek_df$gpp_thd_n, dek_df$ACI_m_n,  use="complete.obs")
r_thd_NDSI <- cor(dek_df$gpp_thd_n, dek_df$NDSI_m_n, use="complete.obs")
r_ent_H    <- cor(dek_df$gpp_ent_n, dek_df$H_m_n,    use="complete.obs")
r_ent_BI   <- cor(dek_df$gpp_ent_n, dek_df$BI_m_n,   use="complete.obs")

cat(sprintf("  r(GPP_THD, ACI)=%.3f  r(GPP_THD, NDSI)=%.3f\n",
            r_thd_ACI, r_thd_NDSI))
cat(sprintf("  r(GPP_ENT, H)=%.3f    r(GPP_ENT, BI)=%.3f\n",
            r_ent_H,   r_ent_BI))

mesi_doy <- c(1,32,60,91,121,152,182,213,244,274,305,335)

p_stag <- dek_df %>%
  select(doy_mid, ACI_m_n, NDSI_m_n, H_m_n, BI_m_n,
         gpp_thd_n, gpp_ent_n) %>%
  pivot_longer(-doy_mid, names_to="metrica", values_to="v") %>%
  mutate(
    tipo = ifelse(grepl("gpp",metrica),
                  "Sintetico (distorsione WAV)","Reale bioacustico"),
    lab  = recode(metrica,
                  ACI_m_n="ACI",  NDSI_m_n="NDSI",
                  H_m_n="H",      BI_m_n="BI",
                  gpp_thd_n="GPP THD (distorsione)",
                  gpp_ent_n="GPP Entropia spettrale")
  ) %>%
  ggplot(aes(x=doy_mid, y=v, color=lab, linetype=tipo,
             linewidth=tipo)) +
  geom_line(alpha=0.85) +
  geom_ribbon(data=dek_df,
              aes(x=doy_mid,
                  ymin=pmax(0,ACI_m_n - norm01(ACI_sd)*0.3),
                  ymax=pmin(1,ACI_m_n + norm01(ACI_sd)*0.3)),
              inherit.aes=FALSE, fill="#2E86AB", alpha=0.12) +
  scale_x_continuous(breaks=mesi_doy, labels=MESI_LAB,
                     expand=c(0.01,0)) +
  scale_linetype_manual(values=c("Reale bioacustico"="solid",
                                 "Sintetico (distorsione WAV)"="dashed")) +
  scale_linewidth_manual(values=c("Reale bioacustico"=0.85,
                                  "Sintetico (distorsione WAV)"=1.2)) +
  scale_color_manual(values=c(
    "ACI"="#2E86AB","NDSI"="#1D3557","H"="#A8DADC","BI"="#457B9D",
    "GPP THD (distorsione)"="#E84855",
    "GPP Entropia spettrale"="#FF6B6B"
  )) +
  labs(
    title    = "Confronto stagionale dekadal (n=36)",
    subtitle = paste0(
      "r(GPP_THD, ACI)=", round(r_thd_ACI,2),
      "  r(GPP_THD, NDSI)=", round(r_thd_NDSI,2),
      "  r(GPP_ENT, H)=", round(r_ent_H,2)
    ),
    x=NULL, y="Valore normalizzato [0-1]",
    color=NULL, linetype=NULL, linewidth=NULL
  ) +
  theme_minimal(base_size=11) +
  theme(legend.position="bottom",
        panel.grid.minor=element_blank())

# ── 4a2. Risoluzione piena (60 punti, ~6 giorni ciascuno) ──
cat("  4a2: risoluzione piena (60 sec WAV → 60 punti)...\n")

# Reali a risoluzione ~6 giorni: media mobile su finestre di 6 giorni
real_6d <- real_df %>%
  mutate(sec_wav = round((doy / 365) * 60)) %>%
  mutate(sec_wav = pmax(1, pmin(60, sec_wav))) %>%
  group_by(sec_wav) %>%
  summarise(
    ACI_m  = mean(ACI,  na.rm=TRUE),
    NDSI_m = mean(NDSI, na.rm=TRUE),
    H_m    = mean(H,    na.rm=TRUE),
    BI_m   = mean(BI,   na.rm=TRUE),
    .groups="drop"
  )

# Distorsione WAV a risoluzione piena (già 60 punti)
dist_full <- dist_df %>%
  select(sec, gpp_thd, gpp_ent) %>%
  left_join(real_6d, by=c("sec"="sec_wav")) %>%
  mutate(doy = (sec/60)*365) %>%
  mutate(across(c(ACI_m,NDSI_m,H_m,BI_m,gpp_thd,gpp_ent), norm01,
                .names="{.col}_n"))

r_full_thd_ACI  <- cor(dist_full$gpp_thd_n, dist_full$ACI_m_n,
                       use="complete.obs")
r_full_ent_NDSI <- cor(dist_full$gpp_ent_n, dist_full$NDSI_m_n,
                       use="complete.obs")

p_full <- dist_full %>%
  select(doy, ACI_m_n, NDSI_m_n, H_m_n, BI_m_n,
         gpp_thd_n, gpp_ent_n) %>%
  pivot_longer(-doy, names_to="metrica", values_to="v") %>%
  mutate(
    tipo = ifelse(grepl("gpp", metrica),
                  "Sintetico (distorsione WAV)", "Reale bioacustico"),
    lab  = recode(metrica,
                  ACI_m_n="ACI",   NDSI_m_n="NDSI",
                  H_m_n="H",       BI_m_n="BI",
                  gpp_thd_n="GPP THD",
                  gpp_ent_n="GPP Entropia")
  ) %>%
  ggplot(aes(x=doy, y=v, color=lab, linetype=tipo, linewidth=tipo)) +
  geom_line(alpha=0.8) +
  scale_x_continuous(breaks=mesi_doy, labels=MESI_LAB,
                     expand=c(0.01,0)) +
  scale_linetype_manual(values=c("Reale bioacustico"="solid",
                                 "Sintetico (distorsione WAV)"="dashed")) +
  scale_linewidth_manual(values=c("Reale bioacustico"=0.8,
                                  "Sintetico (distorsione WAV)"=1.1)) +
  scale_color_manual(values=c(
    "ACI"="#2E86AB","NDSI"="#1D3557","H"="#A8DADC","BI"="#457B9D",
    "GPP THD"="#E84855","GPP Entropia"="#FF6B6B"
  )) +
  labs(
    title    = "Confronto a risoluzione piena (n=60, ~6 giorni/punto)",
    subtitle = paste0(
      "r(GPP_THD, ACI)=",  round(r_full_thd_ACI,2),
      "  r(GPP_ENT, NDSI)=", round(r_full_ent_NDSI,2)
    ),
    x=NULL, y="Valore normalizzato [0-1]",
    color=NULL, linetype=NULL, linewidth=NULL
  ) +
  theme_minimal(base_size=11) +
  theme(legend.position="bottom",
        panel.grid.minor=element_blank())


cat("  4b: mensile con distribuzione...\n")

real_m <- real_df %>%
  group_by(month) %>%
  summarise(
    ACI_med=median(ACI,na.rm=TRUE),
    ACI_q25=quantile(ACI,.25,na.rm=TRUE),
    ACI_q75=quantile(ACI,.75,na.rm=TRUE),
    ACI_p10=quantile(ACI,.10,na.rm=TRUE),
    ACI_p90=quantile(ACI,.90,na.rm=TRUE),
    NDSI_med=median(NDSI,na.rm=TRUE),
    NDSI_q25=quantile(NDSI,.25,na.rm=TRUE),
    NDSI_q75=quantile(NDSI,.75,na.rm=TRUE),
    H_med=median(H,na.rm=TRUE),
    H_q25=quantile(H,.25,na.rm=TRUE),
    H_q75=quantile(H,.75,na.rm=TRUE),
    BI_med=median(BI,na.rm=TRUE),
    BI_q25=quantile(BI,.25,na.rm=TRUE),
    BI_q75=quantile(BI,.75,na.rm=TRUE),
    .groups="drop"
  )

panel_m <- function(indice, col_r, df_real, df_synth, df_dist) {
  med_col <- paste0(indice,"_med")
  q25_col <- paste0(indice,"_q25")
  q75_col <- paste0(indice,"_q75")
  
  # Scala distorsione sulla stessa gamma del reale
  rng <- range(df_real[[med_col]], na.rm=TRUE)
  
  # Scegli la proxy sintetica più correlata
  r_thd <- cor(df_dist$gpp_thd, df_real[[med_col]], use="complete.obs")
  r_ent <- cor(df_dist$gpp_ent, df_real[[med_col]], use="complete.obs")
  if (abs(r_ent) > abs(r_thd)) {
    proxy_v <- df_dist$gpp_ent; proxy_lab <- "GPP Entropia"
    r_val   <- r_ent
  } else {
    proxy_v <- df_dist$gpp_thd; proxy_lab <- "GPP THD"
    r_val   <- r_thd
  }
  proxy_sc <- (proxy_v - min(proxy_v)) / diff(range(proxy_v)) *
    diff(rng) + rng[1]
  
  df_p <- df_real %>% mutate(proxy_sc = proxy_sc)
  
  ggplot(df_p, aes(x=month)) +
    geom_ribbon(aes(ymin=.data[[q25_col]], ymax=.data[[q75_col]]),
                fill=col_r, alpha=0.35) +
    geom_line(aes(y=.data[[med_col]], color="Reale"),
              linewidth=0.9) +
    geom_point(aes(y=.data[[med_col]], color="Reale"), size=2) +
    geom_line(aes(y=proxy_sc, color="Sintetico"),
              linewidth=1.1, linetype="dashed") +
    geom_point(aes(y=proxy_sc, color="Sintetico"),
               size=2.5, shape=17) +
    scale_x_continuous(breaks=1:12, labels=MESI_LAB) +
    scale_color_manual(
      values=c("Reale"=col_r, "Sintetico"="#E84855"),
      labels=c("Reale"=paste0(indice," reale (mediana+IQR)"),
               "Sintetico"=proxy_lab)) +
    labs(title=sprintf("%s  r=%.2f", indice, r_val),
         x=NULL, y=indice, color=NULL) +
    theme_minimal(base_size=10) +
    theme(legend.position="bottom",
          panel.grid.minor=element_blank())
}

p_m_ACI  <- panel_m("ACI",  "#2E86AB", real_m, synth_df, dist_m)
p_m_NDSI <- panel_m("NDSI", "#1D3557", real_m, synth_df, dist_m)
p_m_H    <- panel_m("H",    "#457B9D", real_m, synth_df, dist_m)
p_m_BI   <- panel_m("BI",   "#A8DADC", real_m, synth_df, dist_m)

p_mensile <- (p_m_ACI | p_m_NDSI) / (p_m_H | p_m_BI) +
  plot_annotation(
    title    = "Confronto mensile: distribuzione reale vs distorsione WAV sintetico",
    subtitle = "Banda = IQR (25-75°) | Mediana continua | Triangoli = proxy sintetica scalata",
    theme    = theme(plot.title=element_text(size=13,face="bold"))
  )

# ── 4c. Circadiano compresso ────────────────────────────────
cat("  4c: circadiano compresso...\n")

# Ampiezza circadiana reale per mese = quanto oscillano gli indici
# nelle 24 ore di quel mese
circ_amp <- real_df %>%
  group_by(month, hour) %>%
  summarise(across(c(ACI,NDSI,H,BI), \(x) mean(x, na.rm=TRUE)),
            .groups="drop") %>%
  group_by(month) %>%
  summarise(
    ACI_amp  = max(ACI,na.rm=TRUE)  - min(ACI,na.rm=TRUE),
    NDSI_amp = max(NDSI,na.rm=TRUE) - min(NDSI,na.rm=TRUE),
    H_amp    = max(H,na.rm=TRUE)    - min(H,na.rm=TRUE),
    BI_amp   = max(BI,na.rm=TRUE)   - min(BI,na.rm=TRUE),
    .groups="drop"
  )

circ_df <- left_join(circ_amp, dist_m, by="month") %>%
  mutate(mese=factor(MESI_LAB[month], levels=MESI_LAB))

# Correlazioni circadiane
r_c_ACI  <- cor(circ_df$gpp_ent, circ_df$ACI_amp,  use="complete.obs")
r_c_NDSI <- cor(circ_df$gpp_ent, circ_df$NDSI_amp, use="complete.obs")
r_c_H    <- cor(circ_df$gpp_ent, circ_df$H_amp,    use="complete.obs")
r_c_BI   <- cor(circ_df$gpp_ent, circ_df$BI_amp,   use="complete.obs")

cat(sprintf("  r(GPP_ENT, ACI_amp)=%.3f  r(GPP_ENT, NDSI_amp)=%.3f\n",
            r_c_ACI, r_c_NDSI))
cat(sprintf("  r(GPP_ENT, H_amp)=%.3f    r(GPP_ENT, BI_amp)=%.3f\n",
            r_c_H,   r_c_BI))

# Grafico scatter mese per mese
p_circ <- circ_df %>%
  select(month, mese, gpp_ent, ACI_amp, NDSI_amp, H_amp, BI_amp) %>%
  pivot_longer(c(ACI_amp,NDSI_amp,H_amp,BI_amp),
               names_to="indice", values_to="amp") %>%
  mutate(indice=gsub("_amp","",indice)) %>%
  ggplot(aes(x=gpp_ent, y=amp, color=mese, label=mese)) +
  geom_point(size=3.5, alpha=0.9) +
  geom_smooth(method="lm", se=TRUE, color="gray50",
              linewidth=0.7, alpha=0.15) +
  ggrepel::geom_text_repel(size=2.8, color="gray30",
                           max.overlaps=20) +
  facet_wrap(~indice, scales="free_y", ncol=2) +
  scale_color_manual(values=setNames(
    colorRampPalette(c("#2E86AB","#E84855","#FF9F1C","#1D3557"))(12),
    MESI_LAB)) +
  labs(
    title    = "Circadiano compresso: entropia GPP (WAV) vs ampiezza circadiana reale",
    subtitle = paste0(
      "r(ACI_amp)=",  round(r_c_ACI,2),
      "  r(NDSI_amp)=",round(r_c_NDSI,2),
      "  r(H_amp)=",  round(r_c_H,2),
      "  r(BI_amp)=", round(r_c_BI,2)
    ),
    x="GPP Entropia spettrale (distorsione WAV sintetico)",
    y="Ampiezza ciclo circadiano (max-min su 24h)",
    color=NULL
  ) +
  theme_minimal(base_size=10) +
  theme(legend.position="none",
        strip.text=element_text(face="bold"),
        panel.grid.minor=element_blank())

# Profilo circadiano reale per stagione (solo reale)
real_circ_stag <- real_df %>%
  mutate(stagione=case_when(
    month %in% c(12,1,2) ~ "Inverno",
    month %in% c(3,4,5)  ~ "Primavera",
    month %in% c(6,7,8)  ~ "Estate",
    TRUE                  ~ "Autunno"
  )) %>%
  group_by(stagione, hour) %>%
  summarise(across(c(ACI,NDSI,H,BI), \(x) mean(x, na.rm=TRUE)),
            .groups="drop") %>%
  mutate(stagione=factor(stagione,
                         levels=c("Inverno","Primavera",
                                  "Estate","Autunno")))

p_circ_stag <- real_circ_stag %>%
  pivot_longer(c(ACI,NDSI,H,BI),
               names_to="indice", values_to="v") %>%
  group_by(indice) %>%
  mutate(v_n=norm01(v)) %>%
  ungroup() %>%
  ggplot(aes(x=hour, y=v_n, color=stagione)) +
  geom_line(linewidth=0.9, alpha=0.85) +
  scale_x_continuous(breaks=seq(0,23,6),
                     labels=paste0(seq(0,23,6),"h")) +
  scale_color_manual(values=c(
    "Inverno"="#4A90D9","Primavera"="#7BC67E",
    "Estate"="#E84855","Autunno"="#FF9F1C")) +
  facet_wrap(~indice, scales="free_y", ncol=2) +
  labs(
    title    = "Profilo circadiano reale per stagione",
    subtitle = "La variabilità di questo ciclo è codificata come distorsione nel WAV sintetico",
    x="Ora", y="Valore normalizzato", color=NULL
  ) +
  theme_minimal(base_size=10) +
  theme(legend.position="bottom",
        strip.text=element_text(face="bold"),
        panel.grid.minor=element_blank())

# ── SALVA ─────────────────────────────────────────────────────
cat("\nSalvo output...\n")

ggsave(file.path(OUT_DIR,"01_stagionale_dekadal.png"),
       p_stag,      width=14, height=6,  dpi=200)
ggsave(file.path(OUT_DIR,"01b_risoluzione_piena.png"),
       p_full,      width=14, height=6,  dpi=200)
ggsave(file.path(OUT_DIR,"02_mensile_distribuzione.png"),
       p_mensile,   width=14, height=10, dpi=200)
ggsave(file.path(OUT_DIR,"03_circadiano_compresso.png"),
       p_circ,      width=12, height=10, dpi=200)
ggsave(file.path(OUT_DIR,"04_circadiano_stagioni.png"),
       p_circ_stag, width=12, height=8,  dpi=200)

# Tabella correlazioni riepilogativa
cors_tab <- data.frame(
  scala    = c(rep("Dekadal (n=36)",4), rep("Circadiano (n=12)",4)),
  proxy    = c("GPP_THD","GPP_THD","GPP_ENT","GPP_ENT",
               rep("GPP_ENT",4)),
  indice   = c("ACI","NDSI","H","BI","ACI_amp","NDSI_amp","H_amp","BI_amp"),
  r        = round(c(r_thd_ACI,r_thd_NDSI,r_ent_H,r_ent_BI,
                     r_c_ACI,r_c_NDSI,r_c_H,r_c_BI), 3)
)
write.csv(cors_tab, file.path(OUT_DIR,"correlazioni.csv"), row.names=FALSE)

cat("\n══ CORRELAZIONI RIEPILOGATIVE ══\n")
print(cors_tab)

cat("\n✓ Pipeline completata. Output:\n")
cat("  real_indices.csv\n")
cat("  synth_indices.csv\n")
cat("  distorsione_wav.csv\n")
cat("  01_stagionale_dekadal.png\n")
cat("  01b_risoluzione_piena.png\n")
cat("  02_mensile_distribuzione.png\n")
cat("  03_circadiano_compresso.png\n")
cat("  04_circadiano_stagioni.png\n")
cat("  correlazioni.csv\n")

# ══════════════════════════════════════════════════════════════
#  DIAGNOSTICHE — copia questo output e mandamelo per commento
# ══════════════════════════════════════════════════════════════

cat("\n")
cat("╔══════════════════════════════════════════════════════╗\n")
cat("║            DIAGNOSTICHE CHAOS — CONFRONTO           ║\n")
cat("╚══════════════════════════════════════════════════════╝\n\n")

# ── D1. Qualità dati reali ──────────────────────────────────
cat("── D1. INDICI REALI (", nrow(real_df), "file, 2019) ──\n")
cat(sprintf("  Copertura: %d giorni su 365\n",
            n_distinct(real_df$doy)))
cat(sprintf("  File per mese: min=%d  max=%d  media=%.0f\n",
            min(table(real_df$month)),
            max(table(real_df$month)),
            mean(table(real_df$month))))
cat(sprintf("  ACI:  [%.1f – %.1f]  media=%.1f  sd=%.1f\n",
            min(real_df$ACI,na.rm=TRUE), max(real_df$ACI,na.rm=TRUE),
            mean(real_df$ACI,na.rm=TRUE), sd(real_df$ACI,na.rm=TRUE)))
cat(sprintf("  NDSI: [%.3f – %.3f]  media=%.3f  sd=%.3f\n",
            min(real_df$NDSI,na.rm=TRUE), max(real_df$NDSI,na.rm=TRUE),
            mean(real_df$NDSI,na.rm=TRUE), sd(real_df$NDSI,na.rm=TRUE)))
cat(sprintf("  H:    [%.3f – %.3f]  media=%.3f  sd=%.3f\n",
            min(real_df$H,na.rm=TRUE), max(real_df$H,na.rm=TRUE),
            mean(real_df$H,na.rm=TRUE), sd(real_df$H,na.rm=TRUE)))
cat(sprintf("  BI:   [%.3f – %.3f]  media=%.3f  sd=%.3f\n",
            min(real_df$BI,na.rm=TRUE), max(real_df$BI,na.rm=TRUE),
            mean(real_df$BI,na.rm=TRUE), sd(real_df$BI,na.rm=TRUE)))

# ── D2. Qualità dati sintetici ─────────────────────────────
cat("\n── D2. INDICI SINTETICI (WAV CHAOS, 12 finestre) ──\n")
print(synth_df[, c("mese","win_sec","n_samp","ACI","H")])

# ── D3. Distorsione WAV ─────────────────────────────────────
cat("\n── D3. DISTORSIONE WAV (60 secondi) ──\n")
cat(sprintf("  GPP_THD:  [%.3f – %.3f]  media=%.3f\n",
            min(dist_df$gpp_thd,na.rm=TRUE),
            max(dist_df$gpp_thd,na.rm=TRUE),
            mean(dist_df$gpp_thd,na.rm=TRUE)))
cat(sprintf("  GPP_ENT:  [%.3f – %.3f]  media=%.3f\n",
            min(dist_df$gpp_ent,na.rm=TRUE),
            max(dist_df$gpp_ent,na.rm=TRUE),
            mean(dist_df$gpp_ent,na.rm=TRUE)))
cat(sprintf("  RECO_THD: [%.3f – %.3f]  media=%.3f\n",
            min(dist_df$reco_thd,na.rm=TRUE),
            max(dist_df$reco_thd,na.rm=TRUE),
            mean(dist_df$reco_thd,na.rm=TRUE)))
cat(sprintf("  Picco GPP_THD: sec=%d (%s)  Picco GPP_ENT: sec=%d (%s)\n",
            dist_df$sec[which.max(dist_df$gpp_thd)],
            dist_df$mese[which.max(dist_df$gpp_thd)],
            dist_df$sec[which.max(dist_df$gpp_ent)],
            dist_df$mese[which.max(dist_df$gpp_ent)]))

# ── D4. Correlazioni per scala ──────────────────────────────
cat("\n── D4. CORRELAZIONI RIEPILOGATIVE ──\n")
cat("\n  Scala 1: Risoluzione piena (~6 giorni/punto, n=60)\n")
cat(sprintf("    r(GPP_THD, ACI)  = %+.3f\n", r_full_thd_ACI))
cat(sprintf("    r(GPP_ENT, NDSI) = %+.3f\n", r_full_ent_NDSI))

cat("\n  Scala 2: Dekadal (~10 giorni, n=36)\n")
cat(sprintf("    r(GPP_THD, ACI)  = %+.3f\n", r_thd_ACI))
cat(sprintf("    r(GPP_THD, NDSI) = %+.3f\n", r_thd_NDSI))
cat(sprintf("    r(GPP_ENT, H)    = %+.3f\n", r_ent_H))
cat(sprintf("    r(GPP_ENT, BI)   = %+.3f\n", r_ent_BI))

cat("\n  Scala 3: Circadiano compresso (ampiezza 24h, n=12)\n")
cat(sprintf("    r(GPP_ENT, ACI_amp)  = %+.3f\n", r_c_ACI))
cat(sprintf("    r(GPP_ENT, NDSI_amp) = %+.3f\n", r_c_NDSI))
cat(sprintf("    r(GPP_ENT, H_amp)    = %+.3f\n", r_c_H))
cat(sprintf("    r(GPP_ENT, BI_amp)   = %+.3f\n", r_c_BI))

# ── D5. Ampiezza circadiana reale per mese ──────────────────
cat("\n── D5. AMPIEZZA CIRCADIANA REALE (max-min su 24h) ──\n")
print(circ_amp %>%
        mutate(mese=MESI_LAB[month]) %>%
        select(mese, ACI_amp, NDSI_amp, H_amp, BI_amp) %>%
        mutate(across(where(is.numeric), \(x) round(x,3))))

# ── D6. Pattern stagionale distorsione ─────────────────────
cat("\n── D6. DISTORSIONE PER MESE (proxy CV giornaliero) ──\n")
print(dist_m %>%
        mutate(mese=MESI_LAB[month]) %>%
        select(mese, gpp_thd, gpp_ent, reco_thd, evi_thd) %>%
        mutate(across(where(is.numeric), \(x) round(x,3))))

cat("\n── D7. INDICI REALI MENSILI (mediana) ──\n")
print(real_m %>%
        mutate(mese=MESI_LAB[month]) %>%
        select(mese, ACI_med, NDSI_med, H_med, BI_med) %>%
        mutate(across(where(is.numeric), \(x) round(x,3))))

cat("\n╔══════════════════════════════════════════════════════╗\n")
cat("║              FINE DIAGNOSTICHE                      ║\n")
cat("╚══════════════════════════════════════════════════════╝\n")

