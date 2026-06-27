# ══════════════════════════════════════════════════════════════════════════════
# CHAOS PIPELINE — Script 03: WAV → Digital Dendrochronograph
# "Composite Harmonix from Organic Signals"
#
# Input:   ../data/wav/<site>.wav  (15 files, 60 sec = 1 year)
# Output:  ../output/dendro_<site>.png         — individual PNGs
#          ../output/dendro_COMPARATIVO.png    — comparative panel (4 per row)
#          ../output/rwl_*.csv                 — ring-width lists for dplR
#          ../output/pca_dendro.csv            — seasonal PCA scores (60 rows)
#          ../output/pca_dendro_scores.csv     — site-level PCA scores (15 rows, L3 for Procrustes)
#          ../output/mean_sensitivity.csv      — mean sensitivity per site
#          ../output/interseries_cor.csv       — inter-site correlation matrix
#
# CODIFICA DEGLI ANELLI (narrativa paper):
#   Larghezza  ∝ RMS        — attività metabolica totale (GPP+RECO)
#   Colore     ∝ GPP/RECO   — bilancio carbonio: caldo=sink, freddo=source
#   Forma      ∝ ZCR        — variabilità del ciclo circadiano
#
# La corrispondenza con la dendrocronologia classica è intenzionale:
#   - anello largo + caldo  = anno produttivo, sink forte (come legno estivo)
#   - anello stretto + freddo = dormienza, source (come legno tardivo invernale)
#   - distorsione elevata = ciclo circadiano instabile (stress, transizione)
#
# Dipendenze: tuneR, ggplot2, patchwork, dplR, dplyr, tidyr, here
#   install.packages(c("tuneR","ggplot2","patchwork","dplR",
#                      "dplyr","tidyr","here"))
#
# Uso: apri CHAOS.Rproj in RStudio, poi esegui questo script.
#      Tutti i percorsi sono relativi alla root del progetto.
# ══════════════════════════════════════════════════════════════════════════════

library(tuneR)
library(ggplot2)
library(patchwork)
library(dplR)
library(dplyr)
library(tidyr)
library(here)

# Optional packages — installed on demand
for (pkg in c("pointRes", "DendroSync", "ggrepel", "phenofit")) {
  if (!requireNamespace(pkg, quietly = TRUE))
    install.packages(pkg, quiet = TRUE)
}
library(pointRes)
library(DendroSync)
library(ggrepel)
library(phenofit)

# ── PARAMETRI ─────────────────────────────────────────────────────────────────
WAV_DIR   <- here("data", "wav")
OUT_DIR   <- here("output")
PAL_SPAZI <- "turbo"    # palette viridis: "magma"|"plasma"|"viridis"|"inferno"
N_COL     <- 4          # dendrocronografi per riga nella tavola comparativa
N_SEC     <- 60         # secondi per WAV (= 1 anno, ~6 giorni/secondo)

dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

# ── PALETTE ───────────────────────────────────────────────────────────────────
# Sfondo bianco per massima leggibilità dei colori (specialmente toni freddi)
BG        <- "white"
COL_RING  <- "#44444460"  # grigio scuro semitrasparente per linee anelli
COL_DASH  <- "#00000030"  # grigio chiaro per linea 1 gennaio
COL_TICK  <- "#66666680"  # grigio per tick mensili
COL_LAB   <- "#444444"    # grigio scuro per etichette mesi
COL_STAT  <- "#666666"    # grigio per testo statistiche
COL_TITLE <- "#333333"    # quasi-nero per titolo sito
COL_BORDO <- "#222222"    # bordo cerchio

# Palette 7 colori GPR log₂(GPP/RECO)
# blu scuro=source forte, verde=transizione, giallo=equilibrio, rosso=sink forte
GPR_COLS   <- c("#023e8a", "#0077b6", "#48cae4", "#52b788", "#ffd60a", "#f48c06", "#d62828")

GPR_LOG2_LIMITS <- c(-3, 1.0)   # GPR da 0.125 a 2.0
GPR_LOG2_BREAKS <- scales::rescale(
  c(-3.0, -1.8, -0.8, -0.2, 0.2, 0.6, 1.0),
  from = GPR_LOG2_LIMITS
)
GPR_TICK_X   <- c(-3.0, -1.8, -0.8, -0.2, 0.2, 0.6, 1.0)
GPR_TICK_LAB <- c("0.13", "0.29", "0.57", "0.87", "1.15", "1.52", "2.0")

# Alias per retrocompatibilità con sezioni che usano CENT_*
CENT_COLS   <- GPR_COLS
CENT_LIMITS <- GPR_LOG2_LIMITS
CENT_BREAKS <- GPR_LOG2_BREAKS

# ══════════════════════════════════════════════════════════════════════════════
# 1. ANALISI WAV — estrae RMS, ZCR e ratio GPP/RECO per ogni secondo
# ══════════════════════════════════════════════════════════════════════════════
#
# Tre dimensioni acustiche per anello:
#   rms  : radice media quadratica = energia totale del segnale nel secondo i
#   zcr  : zero-crossing rate = proxy della complessità/variabilità circadiana
#   gpp_reco : ratio potenza banda GPP (55-110 Hz) / banda RECO (220-330 Hz)
#              > 1 → fotosintesi domina (sink)
#              < 1 → respirazione domina (source)
#
# Le bande corrispondono alla configurazione del sonificatore (chaos_config.json):
#   GPP  → 55-110 Hz  (oscillatore sub-bass)
#   RECO → 220-330 Hz (oscillatore mid-bass)
#   NEE  → 27.5-55 Hz (oscillatore grave)
#   EVI  → 440-880 Hz (oscillatore treble)
# ──────────────────────────────────────────────────────────────────────────────

analizza_wav <- function(path, n_sec = N_SEC) {
  wav <- readWave(path)
  sr  <- wav@samp.rate
  x   <- wav@left
  if (wav@bit == 16) x <- x / 32768
  if (wav@bit == 32) x <- x / 2147483648

  out <- data.frame(
    secondo  = seq_len(n_sec),
    rms      = NA_real_,
    zcr      = NA_real_,
    gpp_reco = NA_real_,  # ratio energia banda GPP / banda RECO
    centroid = NA_real_,  # centroide spettrale (Hz) — baricentro frequenziale
    evi_band = NA_real_   # energia banda EVI (440-880 Hz) — indice vegetazione stagionale
  )

  for (i in seq_len(n_sec)) {
    idx <- ((i - 1) * sr + 1):(i * sr)
    if (max(idx) > length(x)) next
    chunk <- x[idx]

    n2    <- length(chunk) %/% 2 + 1
    fft_v <- Mod(fft(chunk))[1:n2]
    pwr   <- fft_v^2
    freqs <- seq(0, sr / 2, length.out = n2)

    # RMS: energia totale del secondo
    out$rms[i] <- sqrt(mean(chunk^2))

    # ZCR: frequenza di cambio segno — proxy della variabilità circadiana
    out$zcr[i] <- sum(abs(diff(sign(chunk)))) / (2 * length(chunk))

    # Energia per banda (da chaos_config.json: GPP=55-110Hz, RECO=220-330Hz)
    # NOTA: NEE è sintetizzato con un wavetable (27.5-55 Hz fondamentale),
    # le cui armoniche si propagano nella banda GPP (55-110 Hz).
    # Questo introduce una sovrapposizione spettrale che va quantificata
    # nella pipeline definitiva (TODO: separazione spettrale con filtro adattivo).
    # Per ora il ratio GPP/RECO è un'approssimazione di primo ordine.
    e_gpp  <- sum(pwr[freqs >= 55  & freqs <= 110])
    e_reco <- sum(pwr[freqs >= 220 & freqs <= 330])
    out$gpp_reco[i] <- e_gpp / (e_reco + 1e-12)

    # Centroide spettrale — baricentro frequenziale in Hz
    out$centroid[i] <- sum(freqs * pwr) / (sum(pwr) + 1e-12)

    # Energia banda EVI (440-880 Hz) — oscillatore treble del sonificatore
    # Zero in inverno (EVI basso, oscillatore silente) → massimo in estate (picco EVI)
    # Non soffre del bleeding NEE→GPP (la banda 440-880 Hz è oltre le armoniche NEE)
    out$evi_band[i] <- sum(pwr[freqs >= 440 & freqs <= 880])
  }

  # fill NA (ultimo secondo eventualmente più corto)
  fill_na <- function(v) {
    for (i in seq_along(v)) {
      if (is.na(v[i])) {
        nxt <- which(!is.na(v[i:length(v)]))[1]
        if (!is.na(nxt)) v[i] <- v[i + nxt - 1]
      }
    }
    for (i in rev(seq_along(v))) {
      if (is.na(v[i])) {
        prv <- which(!is.na(v[1:i]))
        if (length(prv) > 0) v[i] <- v[tail(prv, 1)]
      }
    }
    v
  }
  out$rms      <- fill_na(out$rms)
  out$zcr      <- fill_na(out$zcr)
  out$gpp_reco <- fill_na(out$gpp_reco)
  out$centroid <- fill_na(out$centroid)
  out$evi_band <- fill_na(out$evi_band)
  out
}

cat("══ LETTURA WAV ══\n")
files <- list.files(WAV_DIR, pattern = "\\.wav$",
                    full.names = TRUE, ignore.case = TRUE)
if (length(files) == 0) stop("Nessun WAV trovato in: ", WAV_DIR)

nomi <- tools::file_path_sans_ext(basename(files))
cat(sprintf("Siti trovati: %d\n", length(nomi)))
cat(paste(nomi, collapse = ", "), "\n\n")

cat("Analisi WAV per sito...\n")
raw_list <- lapply(seq_along(files), function(i) {
  cat(sprintf("  [%02d/%02d] %s\n", i, length(files), nomi[i]))
  analizza_wav(files[i])
})
names(raw_list) <- nomi

# ══════════════════════════════════════════════════════════════════════════════
# 2. NORMALIZZAZIONE GLOBALE CROSS-SITO
#    Tutti i siti condividono la stessa scala — i colori sono comparabili
# ══════════════════════════════════════════════════════════════════════════════

all_rms      <- unlist(lapply(raw_list, `[[`, "rms"))
all_zcr      <- unlist(lapply(raw_list, `[[`, "zcr"))
all_gpp_reco <- unlist(lapply(raw_list, `[[`, "gpp_reco"))
all_centroid <- unlist(lapply(raw_list, `[[`, "centroid"))

rg <- list(
  rms      = range(all_rms,      na.rm = TRUE),
  zcr      = range(all_zcr,      na.rm = TRUE),
  gpp_reco = range(all_gpp_reco, na.rm = TRUE),
  centroid = range(all_centroid, na.rm = TRUE),
  # log2(GPR) con limiti ROBUSTI (5°–95° percentile globale):
  # evita che outlier come IT-Col mangino tutta la scala; valori fuori → squish
  log_gpr  = quantile(log2(pmax(all_gpp_reco, 0.01)), c(0.05, 0.95), na.rm = TRUE)
)
cat(sprintf("GPR log2 robusto: [%.2f, %.2f]  (5°–95° pct globale)\n",
            rg$log_gpr[1], rg$log_gpr[2]))

cat(sprintf("Centroide spettrale: min=%.1f Hz  max=%.1f Hz  range=%.1f Hz\n",
            rg$centroid[1], rg$centroid[2], diff(rg$centroid)))

# gnorm: normalizza [lo, hi] → [0, 1] con gamma opzionale
gnorm <- function(x, lo, hi, g = 1)
  pmax(0, pmin(1, (x - lo) / (hi - lo + 1e-12)))^g

# Scala ASSOLUTA log2(GPR) — semanticamente significativa:
#   giallo = GPR = 1.0 = equilibrio metabolico (GPP = RECO)
#   blu    = GPR < 1.0 = source (RECO > GPP)
#   rosso  = GPR > 1.0 = sink   (GPP > RECO)
# Breakpoints ecologici (log2 GPR):
#   -4   → blu scuro  : dormancy profonda  (GPR ≈ 0.06)
#   -2.5 → blu        : inverno            (GPR ≈ 0.18)
#   -1.0 → verde-ciano : primavera/autunno  (GPR ≈ 0.50)
#    0   → giallo      : equilibrio         (GPR = 1.00) ← ancora visivo
#   +0.8 → arancio     : sink moderato      (GPR ≈ 1.74)
#   +1.6 → rosso       : sink forte         (GPR ≈ 3.03)
GPR_LOG2_LIMITS  <- c(-4, 1.6)
GPR_LOG2_BREAKS  <- scales::rescale(c(-4, -2.5, -1.0, 0, 0.8, 1.6),
                                    from = GPR_LOG2_LIMITS)

# ══════════════════════════════════════════════════════════════════════════════
# 3. PREPARA DATI PER SITO
#    - rms_n   : larghezza anello (0-1, normalizzato globalmente)
#    - zcr_n   : distorsione forma anello (0-1)
#    - centroid_n : colore spazio tra anelli (0=inverno/basso, 1=estate/alto) — centroide spettrale
#    - r       : raggio cumulativo = posizione radiale dell'anello
#    - r_max   : diametro del tronco ∝ RMS medio del sito
# ══════════════════════════════════════════════════════════════════════════════

# Diametro tronco proporzionale all'RMS medio (attività metabolica media del sito)
rms_med    <- sapply(raw_list, function(d) mean(d$rms, na.rm = TRUE))
R_MIN      <- 0.68; R_MAX <- 0.92
rms_med_lo <- min(rms_med); rms_med_hi <- max(rms_med)
r_max_sito <- R_MIN + (rms_med - rms_med_lo) /
  (rms_med_hi - rms_med_lo + 1e-12) * (R_MAX - R_MIN)

cat("\n══ DIAMETRI TRONCO (∝ RMS medio = attività metabolica) ══\n")
for (nm in nomi)
  cat(sprintf("  %-12s  RMS medio=%.4f  r_max=%.3f\n",
              nm, rms_med[nm], r_max_sito[nm]))
cat("\n")

prepara <- function(nm) {
  d  <- raw_list[[nm]]
  n  <- nrow(d)
  df <- data.frame(sito    = nm,
                   secondo = seq_len(n),
                   rms     = d$rms,
                   zcr     = d$zcr,
                   gpp_reco = d$gpp_reco,
                   centroid = d$centroid,
                   evi_band = d$evi_band)

  # Normalizzazione: larghezza, forma e colore tutti GLOBALI.
  # La normalizzazione globale garantisce comparabilità cross-sito:
  # il colore di un anello ha lo stesso significato in tutti i siti.
  df$rms_n      <- gnorm(df$rms,      rg$rms[1],      rg$rms[2])
  df$zcr_n      <- gnorm(df$zcr,      rg$zcr[1],      rg$zcr[2],  g = 0.5)
  df$gpp_reco_n <- gnorm(df$gpp_reco, rg$gpp_reco[1], rg$gpp_reco[2])
  df$centroid_n <- gnorm(df$centroid, rg$centroid[1], rg$centroid[2])

  # gpr_n: log2(GPP/RECO) normalizzato GLOBALMENTE su percentili robusti [0-1]
  # log2: comprime la coda destra (outlier sink come IT-Col) e espande la coda sinistra
  # Percentili 5°–95°: outlier clippati (squish) ma non distorcono la scala degli altri
  # No smoothing: variabilità anello per anello preservata
  df$gpr_n <- gnorm(log2(pmax(df$gpp_reco, 0.01)), rg$log_gpr[1], rg$log_gpr[2])

  # evi_n: energia banda EVI (440-880 Hz) normalizzata PER SITO
  # Il segnale EVI grezzo è quasi bimodale (vicino a zero in inverno, saturato in estate),
  # quindi lo smoothiamo fortemente per ottenere una curva fenologica continua:
  #   - finestra 20 ring (≈120 giorni) con circular=TRUE per gestire i bordi Jan/Dic
  #   - gamma=0.45 per espandere la zona buia (transizioni primavera/autunno) →
  #     tutti e 7 i colori della palette diventano visibili
  w       <- 20L
  evi_s   <- as.numeric(stats::filter(df$evi_band, rep(1/w, w), sides = 2, circular = TRUE))
  evi_lo  <- quantile(evi_s, 0.01, na.rm = TRUE)
  evi_hi  <- quantile(evi_s, 0.99, na.rm = TRUE)
  df$evi_n <- gnorm(evi_s, evi_lo, evi_hi)^0.45   # gamma<1 → espande le zone scure

  # Spaziatura: anelli più larghi = RMS più alto = metabolismo più intenso
  sp <- 0.013 + df$rms_n * 0.065
  sp[is.na(sp)] <- 0.013
  rc <- cumsum(sp)
  df$r <- rc / max(rc) * r_max_sito[nm]
  df
}

dati_list <- setNames(lapply(nomi, prepara), nomi)

# ══════════════════════════════════════════════════════════════════════════════
# 4. GEOMETRIA DEGLI ANELLI
#    Ogni anello è una curva chiusa deformata:
#      - ellisse principale modulata da ZCR locale e medio del sito
#      - zigzag fini (texture corteccia) modulati da RMS locale
#      - fase che deriva lentamente tra un anello e l'altro (organicità)
# ══════════════════════════════════════════════════════════════════════════════

N        <- 1440   # punti per anello (risoluzione angolare)
ANG_SEAM <- -pi / 2
theta    <- seq(ANG_SEAM, ANG_SEAM + 2 * pi, length.out = N + 1)[-(N + 1)]

PHASE_DRIFT <- pi / 90   # rotazione lenta della fase tra anelli consecutivi
DIST        <- 0.025     # ampiezza deformazione ellittica base
ZIGZAG      <- 0.004     # ampiezza zigzag fini (texture)
ZIGZAG_FREQ <- 40        # frequenza zigzag (n. lobi)

cat("Pre-calcolo geometria degli anelli...\n")

rv_all <- lapply(nomi, function(nm) {
  dati <- dati_list[[nm]]
  n    <- nrow(dati)

  set.seed(which(nomi == nm) * 7 + 42)
  fa_start <- runif(1, 0, 2 * pi)
  fb_start <- runif(1, 0, 2 * pi)

  fa <- fa_start + PHASE_DRIFT * seq_len(n) + cumsum(dati$zcr_n * 0.08)
  fb <- fb_start + PHASE_DRIFT * 0.7 * seq_len(n) + cumsum(dati$zcr_n * 0.05)

  zcr_med   <- mean(dati$zcr_n, na.rm = TRUE)
  rms_med_n <- mean(dati$rms_n, na.rm = TRUE)
  DIST_sito  <- DIST   * (0.6 + 0.8 * zcr_med)
  ZIGZAG_sito <- ZIGZAG * (0.4 + 1.2 * rms_med_n)

  lapply(seq_len(n), function(i) {
    z <- dati$zcr_n[i]
    r <- dati$rms_n[i]
    dati$r[i] * (1
      + DIST_sito * z       * sin(5  * theta + fa[i])
      + DIST_sito * z * 0.5 * sin(8  * theta + fb[i])
      + DIST_sito * z * 0.3 * cos(11 * theta + fa[i] + fb[i])
      + ZIGZAG_sito * r     * sin(ZIGZAG_FREQ       * theta + fa[i] * 1.3)
      + ZIGZAG_sito * r * 0.5 * cos(ZIGZAG_FREQ * 1.5 * theta + fb[i] * 0.9))
  })
})
names(rv_all) <- nomi

build_geom <- function(nm) {
  dati <- dati_list[[nm]]
  rv   <- rv_all[[nm]]
  n    <- nrow(dati)

  # Spazi (poligoni tra anelli consecutivi) — colore = gpr_n (log2 GPR normalizzato per sito)
  spazi <- do.call(rbind, lapply(seq_len(n - 1), function(i) {
    xi  <- rv[[i]]     * cos(theta); yi  <- rv[[i]]     * sin(theta)
    xi1 <- rv[[i + 1]] * cos(theta); yi1 <- rv[[i + 1]] * sin(theta)
    data.frame(anno = i,
               x    = c(xi, rev(xi1)),
               y    = c(yi, rev(yi1)),
               gpr_n = dati$gpr_n[i])
  }))

  # Anelli (linee di confine) — spessore = RMS
  anelli <- do.call(rbind, lapply(seq_len(n), function(i) {
    data.frame(anno  = dati$secondo[i], theta = theta,
               x     = rv[[i]] * cos(theta),
               y     = rv[[i]] * sin(theta),
               lw    = pmin(0.70, 0.20 + dati$rms_n[i] * 0.80))
  }))

  list(anelli = anelli, spazi = spazi, r_max = max(dati$r, na.rm = TRUE))
}

cat("Calcolo geometria...\n")
geom_list <- setNames(lapply(nomi, function(nm) {
  cat(sprintf("  %s\n", nm)); build_geom(nm)
}), nomi)

# ══════════════════════════════════════════════════════════════════════════════
# 5. LABEL MENSILI
#    Ogni mese corrisponde a 5 secondi del WAV (60 sec / 12 mesi)
#    Le etichette sono posizionate sul raggio esterno alla posizione -π/2 (ore 6)
# ══════════════════════════════════════════════════════════════════════════════

giorni_mese <- c(31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31)
# Mesi in inglese — posizionati FUORI dal cerchio su raggio fisso
nomi_mesi   <- c("Jan","Feb","Mar","Apr","May","Jun",
                 "Jul","Aug","Sep","Oct","Nov","Dec")
fraz_ini    <- cumsum(c(0, giorni_mese[-12])) / 365                       # inizio mese (DOY frazionario)
fraz_mid    <- (cumsum(c(0, giorni_mese[-12])) + giorni_mese / 2) / 365  # centro mese
# Angolo di partenza: 1 gennaio in alto (ore 12) = -π/2, senso orario
ang_mesi    <- -pi/2 + fraz_mid * 2 * pi
R_LABEL_OFF <- 0.06   # distanza oltre il bordo del cerchio per le etichette

build_labels <- function(nm) {
  # Etichette mesi lungo il RAGGIO della linea di gennaio (dal centro verso l'esterno)
  # Linea Gen: angolo = -pi/2 → direzione (0, -1) = verso il basso nel plot
  # Jan (centro) → Dec (bordo): scala temporale radiale
  dati <- dati_list[[nm]]
  n    <- nrow(dati)

  # Ring index per il punto medio di ogni mese (60 ring = 365 giorni)
  days_lo   <- c(0, cumsum(giorni_mese[-12]))
  days_hi   <- cumsum(giorni_mese)
  days_mid  <- (days_lo + days_hi) / 2
  ring_mid  <- pmax(1L, pmin(n, round(days_mid / 365 * n)))

  # Ring index per i confini tra mesi (tick marks)
  ring_bound <- pmax(1L, pmin(n, round(days_lo / 365 * n)))

  # Raggi corrispondenti
  r_mid   <- dati$r[ring_mid]
  r_bound <- dati$r[ring_bound]

  # Alterna sinistra/destra rispetto alla linea verticale di Gen
  # (la linea punta verso y = -r, cioè in basso)
  side  <- ifelse(seq_along(nomi_mesi) %% 2 == 0, 1L, -1L)
  x_off <- side * 0.065   # offset orizzontale

  data.frame(
    mese  = nomi_mesi,
    r_mid = r_mid,
    x_lab = x_off,          # posizione X: alternata sx/dx dalla linea Jan
    y_lab = -r_mid,         # posizione Y: lungo la linea Jan (negativo = verso il basso)
    x_t0  = -0.022,         # tick orizzontale: da sinistra...
    y_t0  = -r_bound,       # ... al confine di ogni mese
    x_t1  =  0.022,
    y_t1  = -r_bound,
    stringsAsFactors = FALSE
  )
}
label_list <- setNames(lapply(nomi, build_labels), nomi)

# ══════════════════════════════════════════════════════════════════════════════
# 6. PLOT DENDROCRONOGRAFO
#    - Sfondo bianco
#    - Spazi colorati con palette 6-step (blu scuro→blu→verde→giallo→arancio→rosso)
#      basata sul rango percentile ECDF globale del log2(GPR)
#    - Colorbar orizzontale integrata in ogni plot
#    - Linee grigie semitrasparenti = confini degli anelli
#    - Linea tratteggiata = 1 gennaio
# ══════════════════════════════════════════════════════════════════════════════

# LIM tiene conto dello spazio per le etichette mensili esterne
LIM <- R_MAX + R_LABEL_OFF + 0.12

plot_dendro <- function(nm, piccolo = FALSE) {
  dati   <- dati_list[[nm]]
  geom   <- geom_list[[nm]]
  labels <- label_list[[nm]]

  # Dimensioni testo
  sz_m  <- if (piccolo) 1.8 else 3.2   # mesi
  sz_st <- if (piccolo) 1.6 else 2.8   # statistiche
  sz_t  <- if (piccolo) 8   else 14    # titolo (moltiplicato per 5 sotto)

  r_bordo <- geom$r_max + 0.02
  theta_b <- seq(0, 2 * pi, length.out = 361)
  bordo   <- data.frame(x = r_bordo * cos(theta_b),
                        y = r_bordo * sin(theta_b))
  # linea 1 gennaio: dall'alto (ore 12 = angolo -π/2)
  ang_jan <- -pi / 2
  linea   <- data.frame(x = c(0, r_bordo * cos(ang_jan)),
                        y = c(0, r_bordo * sin(ang_jan)))

  # Statistiche GPR + RMS (solo versione full) — poste FUORI dal cerchio
  gr_med <- round(mean(dati$gpp_reco, na.rm = TRUE), 3)
  gr_max <- round(max(dati$gpp_reco,  na.rm = TRUE), 2)
  pk_rms <- round(which.max(dati$rms_n) * (365 / N_SEC))
  r_stat <- r_bordo + R_LABEL_OFF + 0.04   # fuori dalle etichette mesi

  ggplot() +
    # spazi: colore = gpr_n — log2(GPP/RECO) normalizzato per sito [0-1]
    geom_polygon(data = geom$spazi,
                 aes(x = x, y = y, group = anno, fill = gpr_n),
                 color = NA, alpha = 0.97) +
    scale_fill_gradientn(
      colours = GPR_COLS,
      limits  = c(0, 1),
      oob     = scales::squish,
      guide   = "none") +
    # linee anelli: grigio semitrasparente, spessore ∝ RMS
    geom_path(data = geom$anelli,
              aes(x = x, y = y, group = anno, linewidth = I(lw)),
              color = COL_RING, lineend = "round") +
    # linea 1 gennaio (tratteggiata)
    geom_path(data = linea, aes(x = x, y = y),
              color = COL_DASH, linewidth = 0.7, linetype = "dashed") +
    # bordo esterno cerchio
    geom_path(data = bordo, aes(x = x, y = y),
              color = COL_BORDO, linewidth = 0.5) +
    # Etichette mesi: SOLO tronchi grandi, lungo il raggio Jan (vertical, verso il basso)
    # Tick orizzontali ai confini tra mesi; label alternate sx/dx
    {if (!piccolo) list(
      geom_segment(data = labels,
                   aes(x = x_t0, y = y_t0, xend = x_t1, yend = y_t1),
                   color = "white", linewidth = 0.7),
      geom_text(data = labels,
                aes(x = x_lab, y = y_lab, label = mese),
                color = "white", size = sz_m, fontface = "bold",
                hjust = 0.5, vjust = 0.5)
    )} +
    annotate("point", x = 0, y = 0, color = "#888888", size = 0.6) +
    # Statistiche FUORI dal cerchio (solo full, testo piccolo a dx in basso)
    {if (!piccolo) list(
      annotate("text",
               x =  LIM * 0.98, y = -LIM * 0.70, hjust = 1, vjust = 1,
               size = sz_st, color = "#555555",
               label = paste0("GPP/RECO  avg ", gr_med, "  max ", gr_max,
                              "\nRMS peak  day ", pk_rms))
    )} +
    coord_equal(xlim = c(-LIM, LIM), ylim = c(-LIM, LIM), expand = FALSE) +
    theme_void() +
    theme(
      panel.background = element_rect(fill = BG, color = NA),
      plot.background  = element_rect(fill = BG, color = NA),
      plot.title  = element_text(color = COL_TITLE, size = sz_t * 4,
                                 hjust = 0.5, face = "bold",
                                 margin = margin(b = 2)),
      plot.margin = margin(1, 1, 1, 1)
    ) +
    labs(title = nm)
}

# ── PNG singoli ───────────────────────────────────────────────────────────────
cat("\n══ SALVATAGGIO PNG SINGOLI ══\n")
plots_full <- setNames(lapply(nomi, function(nm) {
  cat(sprintf("  %s\n", nm))
  plot_dendro(nm, piccolo = FALSE)
}), nomi)

for (nm in nomi) {
  fn <- file.path(OUT_DIR, paste0("dendro_", nm, ".png"))
  ggsave(fn, plots_full[[nm]], width = 11, height = 11,
         dpi = 300, bg = BG)
}
cat(sprintf("Salvati %d PNG singoli\n", length(nomi)))

# ── Tavola comparativa ────────────────────────────────────────────────────────
cat(sprintf("\n══ TAVOLA COMPARATIVA (%d siti per riga) ══\n", N_COL))

plots_small <- setNames(lapply(nomi, function(nm)
  plot_dendro(nm, piccolo = TRUE)), nomi)

n_siti  <- length(nomi)
n_righe <- ceiling(n_siti / N_COL)
n_pad   <- N_COL * n_righe - n_siti

plot_vuoto <- ggplot() +
  theme_void() +
  theme(plot.background = element_rect(fill = BG, color = NA))

plots_padded <- c(plots_small,
                  if (n_pad > 0) rep(list(plot_vuoto), n_pad) else list())

# ── Legenda globale — tutte e tre le dimensioni visive ────────────────────────
make_global_legend <- function() {
  # ── Singola riga: barra colore | icone RMS | icona ZCR ────────────────────
  theta_c <- seq(0, 2 * pi, length.out = 200)
  pal100  <- colorRampPalette(GPR_COLS)(100)

  make_mini_circle <- function(r, cx, cy, zcr_amp = 0, fill_idx = 75) {
    re <- r * (1 + zcr_amp * sin(theta_c * 8))
    list(poly = data.frame(x = cx + re * cos(theta_c),
                           y = cy + re * sin(theta_c)),
         fill = pal100[fill_idx])
  }
  # due cerchi RMS: piccolo (low metabolic activity) e grande (high)
  c_sm <- make_mini_circle(0.28, cx = -3.0, cy = 0, fill_idx = 55)
  c_lg <- make_mini_circle(0.55, cx = -1.9, cy = 0, fill_idx = 75)
  # cerchio ZCR: ondulato con ampiezza leggera
  c_zr <- make_mini_circle(0.40, cx = -0.8, cy = 0, zcr_amp = 0.12, fill_idx = 65)

  # barra colore GPR normalizzato per sito
  n_c  <- 300
  x_lo <- 0.5;  x_hi <- 5.5
  df_c <- data.frame(
    x    = seq(x_lo, x_hi, length.out = n_c),
    y    = 0,
    fill = seq(0, 1, length.out = n_c)
  )
  ticks_n    <- c(0, 0.25, 0.5, 0.75, 1.0)
  ticks_x    <- scales::rescale(ticks_n, from = c(0, 1), to = c(x_lo, x_hi))
  ticks_seas <- c("min GPR\n(dormancy)", "low GPR\n(winter)", "mid GPR\n(spring/autumn)",
                  "high GPR\n(summer)", "max GPR\n(peak season)")

  ggplot() +
    # ── icone sinistra ────────────────────────────────────────────────────
    geom_polygon(data = c_sm$poly, aes(x, y), fill = c_sm$fill,
                 color = "grey50", linewidth = 0.4) +
    geom_polygon(data = c_lg$poly, aes(x, y), fill = c_lg$fill,
                 color = "grey50", linewidth = 0.4) +
    geom_polygon(data = c_zr$poly, aes(x, y), fill = c_zr$fill,
                 color = "grey50", linewidth = 0.4) +
    annotate("text", x = c(-3.0, -1.9), y = c(-0.50, -0.80),
             label = c("low RMS", "high RMS"), color = "#333333",
             size = 4.5, hjust = 0.5, vjust = 1) +
    annotate("text", x = -0.8, y = -0.67,
             label = "high ZCR\n(wavy rings)", color = "#333333",
             size = 4.5, hjust = 0.5, vjust = 1, lineheight = 1.1) +
    annotate("text", x = c(-3.0, -1.9, -0.8), y = c(0.45, 0.72, 0.58),
             label = c("SIZE", "SIZE", "SHAPE"), color = "#555555",
             size = 3.5, hjust = 0.5, fontface = "bold") +
    # ── barra colore ──────────────────────────────────────────────────────
    geom_tile(data = df_c, aes(x = x, y = y, fill = fill), height = 0.55) +
    scale_fill_gradientn(colours = GPR_COLS, limits = c(0, 1),
                         oob = scales::squish, guide = "none") +
    annotate("segment", x = ticks_x, xend = ticks_x, y = 0.28, yend = 0.44,
             color = "white", linewidth = 0.8) +
    annotate("text", x = ticks_x, y = -0.80, label = ticks_seas,
             color = "#555555", size = 3.8, hjust = 0.5, lineheight = 1.1) +
    annotate("text", x = x_lo, y = 0.70,
             label = "◀ low GPR  (RECO-dominated)", color = "#0077b6",
             size = 5, hjust = 0, fontface = "bold") +
    annotate("text", x = x_hi, y = 0.70,
             label = "high GPR  (GPP-dominated) ▶", color = "#d62828",
             size = 5, hjust = 1, fontface = "bold") +
    annotate("text", x = (x_lo + x_hi) / 2, y = 1.10,
             label = "COLOR  ·  GPP/RECO ratio, globally normalized  =  acoustic carbon balance",
             color = "#111111", size = 5.5, hjust = 0.5, fontface = "bold") +
    # separatore verticale tra icone e barra
    annotate("segment", x = 0.15, xend = 0.15, y = -1.2, yend = 1.3,
             color = "#dddddd", linewidth = 0.8) +
    coord_cartesian(xlim = c(-3.7, 5.8), ylim = c(-1.5, 1.4), expand = FALSE) +
    theme_void() +
    theme(plot.background = element_rect(fill = BG, color = NA),
          plot.margin = margin(8, 20, 8, 20))
}

tavola <- wrap_plots(plots_padded, ncol = N_COL) +
  plot_annotation(
    title    = "CHAOS  ·  dendrocronografi sonori comparativi",
    subtitle = paste0(
      "DIMENSIONE = RMS (metabolismo totale)  ·  ",
      "COLORE = GPP/RECO normalizzato globalmente [blu=source, rosso=sink]  ·  ",
      "FORMA = ZCR (ritmo circadiano)\n",
      "Colore = traiettoria stagionale relativa; comparabilità cross-sito via dimensione e forma"
    ),
    theme = theme(
      plot.background = element_rect(fill = BG, color = NA),
      plot.margin     = margin(8, 8, 0, 8),
      plot.title      = element_text(color = "#333333", size = 26,
                                     hjust = 0.5, face = "bold",
                                     margin = margin(b = 6)),
      plot.subtitle   = element_text(color = "#666666", size = 12,
                                     hjust = 0.5, lineheight = 1.4,
                                     margin = margin(b = 10))
    )
  )

# Aggiungi legenda globale sotto la tavola
leg_glob <- make_global_legend()
tavola_finale <- tavola / leg_glob + plot_layout(heights = c(n_righe, 0.9))

fn_tav <- file.path(OUT_DIR, "dendro_COMPARATIVO.png")
ggsave(fn_tav, tavola_finale,
       width  = N_COL * 8.5,
       height = n_righe * 8.5 + 3.5,
       dpi    = 250, bg = BG)
cat("Salvato:", fn_tav, "\n")

# ── Layout 3 pannelli: A=comparativo  B+C=i due siti più distanti ─────────
# Identifica i due siti con GPR mediano più distante (massima diversità globale)
gpr_med_site <- sapply(nomi, function(nm) median(raw_list[[nm]]$gpp_reco, na.rm=TRUE))
site_lo <- names(which.min(gpr_med_site))  # più source
site_hi <- names(which.max(gpr_med_site))  # più sink
cat(sprintf("Pannelli B/C: %s (source) vs %s (sink)\n", site_lo, site_hi))

p_B <- plot_dendro(site_lo, piccolo = FALSE)
p_C <- plot_dendro(site_hi, piccolo = FALSE)

# Tavola senza padding (senza plot_annotation per il triptych)
tavola_small <- wrap_plots(plots_padded, ncol = N_COL) +
  plot_annotation(
    theme = theme(plot.background = element_rect(fill = BG, color = NA),
                  plot.margin = margin(4, 4, 4, 4))
  )

triptych <- (tavola_small | (p_B / p_C)) +
  plot_layout(widths = c(2, 1)) +
  plot_annotation(
    title    = "CHAOS  ·  acoustic dendrochronographs — seasonal metabolic carbon balance",
    subtitle = paste0(
      "SIZE = RMS (acoustic energy / ecosystem metabolism)  ·  ",
      "COLOR = GPP/RECO globally normalized [blue=source, red=sink]  ·  ",
      "SHAPE = ZCR (circadian rhythm)\n",
      "A: all 16 sites (global normalization)  ·  ",
      sprintf("B: %s (lowest GPR — source-dominated)  ·  ", site_lo),
      sprintf("C: %s (highest GPR — sink-dominated)", site_hi)
    ),
    theme = theme(
      plot.background = element_rect(fill = BG, color = NA),
      plot.margin     = margin(8, 8, 4, 8),
      plot.title    = element_text(color = "#222222", size = 22, hjust = 0.5,
                                   face = "bold", margin = margin(b = 4)),
      plot.subtitle = element_text(color = "#555555", size = 11, hjust = 0.5,
                                   lineheight = 1.4, margin = margin(b = 8))
    )
  )

# legenda sotto il triptych
triptych_leg <- triptych / leg_glob + plot_layout(heights = c(10, 1))

fn_tri <- file.path(OUT_DIR, "dendro_TRIPTYCH.png")
ggsave(fn_tri, triptych_leg,
       width  = N_COL * 8.5,
       height = N_COL * 8.5 * 0.72 + 3.0,
       dpi    = 250, bg = BG)
cat("Salvato:", fn_tri, "\n")
cat("Salvato:", fn_tav, "\n")

# ══════════════════════════════════════════════════════════════════════════════
# 7. ANALISI DENDROCRONOLOGICA (dplR)
#
# I 60 anelli per sito vengono trattati come una "serie di larghezza" nel
# senso dendrocronologico: ogni "anno" (anello i) = ~6 giorni di dati reali.
# L'obiettivo non è il crossdating temporale classico (anni solari) ma
# l'identificazione di "pointer periods" — periodi dell'anno in cui tutti
# i siti mostrano pattern concordi o discordi (firme ecosistemiche comuni).
#
# Tre serie per sito:
#   rwl_sp   : spaziatura (proxy larghezza anello, ∝ RMS)
#   rwl_zcr  : ZCR normalizzato (distorsione forma)
#   rwl_gpr  : GPP/RECO ratio normalizzato (bilancio carbonio)
# ══════════════════════════════════════════════════════════════════════════════

cat("\n══ ANALISI DENDROCRONOLOGICA ══\n\n")

# Costruisce una rwl da una variabile del dati_list
make_rwl <- function(varname) {
  lst <- lapply(nomi, function(nm) dati_list[[nm]][[varname]])
  names(lst) <- nomi
  df         <- as.data.frame(lst)
  rownames(df) <- seq_len(N_SEC)
  as.rwl(df)
}

# Spaziatura (larghezza anello): 0.013 + rms_n * 0.065
sp_df <- as.data.frame(lapply(nomi, function(nm) {
  d <- dati_list[[nm]]
  sp <- 0.013 + d$rms_n * 0.065
  sp[is.na(sp)] <- 0.013
  sp
}))
names(sp_df)    <- nomi
rownames(sp_df) <- seq_len(N_SEC)
rwl_sp  <- as.rwl(sp_df)

rwl_zcr <- make_rwl("zcr_n")
rwl_gpr <- make_rwl("gpp_reco_n")

cat("rwl: ", nrow(rwl_sp), "anelli ×", ncol(rwl_sp), "siti\n")
cat("Siti: ", paste(names(rwl_sp), collapse = ", "), "\n\n")

# Statistiche descrittive
cat("── Statistiche descrittive (larghezza RMS) ──\n")
print(rwl.stats(rwl_sp))

# Detrending (spline 20 periodi = ~120 giorni reali)
cat("\n── Detrending Spline (nyrs=20) ──\n")
rwi_sp  <- detrend(rwl_sp,  method = "Spline", nyrs = 20)
rwi_zcr <- detrend(rwl_zcr, method = "Spline", nyrs = 20)
rwi_gpr <- detrend(rwl_gpr, method = "Spline", nyrs = 20)
cat("Completato\n")

# Cronologia media
chron_rms <- chron(rwi_sp, prefix = "RMS", prewhiten = TRUE)

# EPS e Rbar: coerenza tra siti
cat("\n── EPS e Rbar (coerenza inter-sito) ──\n")
eps_rms <- rwi.stats(rwi_sp)
cols_ok <- intersect(
  c("n.trees","mean.sens","std.dev","ar1",
    "mean.inter","r.inter","eps","rbar.tot","rbar.bt","rbar.wt"),
  names(eps_rms))
print(eps_rms[, cols_ok, drop = FALSE])

# Correlazione interseries
cat("\n── Correlazione interseries (larghezza RMS) ──\n")
ic_rms <- interseries.cor(rwi_sp, method = "pearson")
print(round(ic_rms, 3))

cat("\n── Correlazione interseries (GPP/RECO ratio) ──\n")
ic_gpr <- interseries.cor(rwi_gpr, method = "pearson")
print(round(ic_gpr, 3))

# Running correlation (finestra 15 anelli = ~90 giorni)
# Use actual column names present in rwi_sp (may differ from nomi if dplR
# applied make.names() converting hyphens to dots).
nm_dot <- gsub("-", ".", nomi)
nm_ok  <- names(rwi_sp)[names(rwi_sp) %in% nm_dot | names(rwi_sp) %in% nomi]
win    <- 15
prs    <- if (length(nm_ok) >= 2) combn(nm_ok, 2, simplify = FALSE) else list()

cat(sprintf("\n── Running correlation (finestra %d anelli, ~%d giorni) ──\n",
            win, round(win * 365 / N_SEC)))

df_run <- if (length(prs) > 0) {
  do.call(rbind, Filter(Negate(is.null), lapply(prs, function(p) {
    s1 <- as.numeric(rwi_sp[[p[1]]]); s2 <- as.numeric(rwi_sp[[p[2]]])
    if (length(s1) < win + 2 || length(s2) < win + 2) return(NULL)
    n_c    <- min(length(s1), length(s2), N_SEC)
    r_vals <- sapply((win + 1):n_c, function(t) {
      tryCatch(cor(s1[(t - win):t], s2[(t - win):t], use = "complete.obs"),
               error = function(e) NA_real_)
    })
    data.frame(coppia = paste(gsub("[.]", "-", p), collapse = " vs "),
               anno   = (win + 1):n_c, r = r_vals)
  })))
} else NULL

if (!is.null(df_run) && nrow(df_run) > 0) {
  rc_med <- sort(tapply(df_run$r, df_run$coppia, mean, na.rm = TRUE),
                 decreasing = TRUE)
  cat("Top 10 coppie più correlate:\n")
  print(round(head(rc_med, 10), 3))
} else {
  rc_med <- numeric(0)
  cat("  Nessuna coppia disponibile\n")
}

# Mean sensitivity
# sens1() is called column-by-column on the rwl object.
# We resolve actual column names by trying both hyphen and dot forms,
# since as.rwl() may call make.names() internally converting "CA-Oas" → "CA.Oas".
resolve_nm <- function(rwl_obj, nm) {
  variants <- c(nm, gsub("-", ".", nm), gsub("\\.", "-", nm))
  for (v in variants)
    if (!is.null(rwl_obj[[v]])) return(v)
  NULL
}

safe_sens1 <- function(rwl_obj, nm) {
  actual <- resolve_nm(rwl_obj, nm)
  if (is.null(actual)) return(NA_real_)
  v <- as.numeric(rwl_obj[[actual]])
  if (all(is.na(v))) return(NA_real_)
  tryCatch(sens1(v), error = function(e) NA_real_)
}

ms_tab <- data.frame(
  site       = nomi,
  ms_rms     = round(sapply(nomi, function(nm) safe_sens1(rwl_sp,  nm)), 4),
  ms_zcr     = round(sapply(nomi, function(nm) safe_sens1(rwl_zcr, nm)), 4),
  ms_gpr     = round(sapply(nomi, function(nm) safe_sens1(rwl_gpr, nm)), 4),
  rms_medio  = round(rms_med, 4),
  r_max      = round(r_max_sito, 4)
)
ms_tab$complacency <- round(1 - ms_tab$ms_rms, 4)
cat("\n── Mean sensitivity (ms_rms = seasonal variability, complacency = stability) ──\n")
print(ms_tab[order(ms_tab$ms_rms, decreasing = TRUE), ])

# Pointer periods: periodi (~6 giorni) in cui tutti i siti concordano
cat("\n── Pointer periods (concordanza cross-sito) ──\n")
py <- tryCatch(
  pointer(rwi_sp, threshold = 75, method = "Cropper"),
  error = function(e) tryCatch(
    pointer(rwi_sp, threshold = 75),
    error = function(e2) tryCatch(
      pointer(rwi_sp),
      error = function(e3) NULL)))

if (!is.null(py) && nrow(py) > 0) {
  py$giorno_reale <- round(as.numeric(rownames(py)) * (365 / N_SEC))
  py$mese <- nomi_mesi[pmax(1, pmin(12, round(as.numeric(rownames(py)) / 5)))]
  py_sig  <- py[py$Perc.pos >= 50 | py$Perc.neg >= 50, ]
  if (nrow(py_sig) > 0) print(py_sig) else cat("Nessun pointer period ≥50%\n")
} else {
  q75     <- apply(rwi_sp, 2, quantile, 0.75, na.rm = TRUE)
  q25     <- apply(rwi_sp, 2, quantile, 0.25, na.rm = TRUE)
  pct_pos <- apply(rwi_sp, 1, function(r) mean(r > q75, na.rm = TRUE))
  pct_neg <- apply(rwi_sp, 1, function(r) mean(r < q25, na.rm = TRUE))
  py_man  <- data.frame(
    anello       = seq_len(N_SEC),
    giorno_reale = round(seq_len(N_SEC) * (365 / N_SEC)),
    mese         = nomi_mesi[pmax(1, pmin(12, round(seq_len(N_SEC) / 5)))],
    pct_pos      = round(pct_pos, 2),
    pct_neg      = round(pct_neg, 2)
  )
  cat("Periodi con >50% siti in fase positiva (alta attività):\n")
  print(py_man[py_man$pct_pos > 0.5, ])
  cat("Periodi con >50% siti in fase negativa (bassa attività):\n")
  print(py_man[py_man$pct_neg > 0.5, ])
}

# Cluster gerarchico
cat("\n── Cluster siti (UPGMA su correlazione RMS) ──\n")
cor_mat  <- cor(rwi_sp, use = "pairwise.complete.obs")
dist_mat <- as.dist(1 - cor_mat)
hc       <- hclust(dist_mat, method = "average")
cat("Ordine (siti vicini = pattern stagionale simile):\n")
cat(hc$labels[hc$order], "\n\n")

# ══════════════════════════════════════════════════════════════════════════════
# POINTER PERIODS & RESILIENCE  (pointRes — van der Maaten-Theunissen et al. 2015)
#
# Background: pointer years are years in which ≥ a given percentage of
# chronologies show an anomalously high or low growth value, indicating a
# widespread ecological forcing event (drought, cold summer, phenological shift).
#
# In CHAOS, a "pointer period" is a 6-day window where ≥ 75% of the 15 sites
# simultaneously show anomalous acoustic ring width (RMS), indicating a globally
# synchronous carbon-cycle perturbation. Pointer period analysis also provides
# resilience metrics (resistance, recovery, relative resilience) following
# Lloret et al. (2011).
#
# Method: pointer.norm() normalises series in a 5-ring window (≈ 30 days),
# then applies the Cropper threshold (|Z| ≥ 1.28) to flag pointer rings.
# pointRes version 2.0 also provides resilience components per event.
# ══════════════════════════════════════════════════════════════════════════════

cat("\n══ POINTER PERIODS (pointRes) ══\n")

# pointRes works with rwl objects; each column = one site, rows = ring index.
ptr_result <- tryCatch(
  pointer.norm(rwl_sp,
               period      = c(1, N_SEC),
               window      = 5,
               method.thresh = "Cropper",
               make.plot   = FALSE),
  error = function(e) {
    cat("  pointer.norm failed:", conditionMessage(e), "\n")
    NULL
  }
)

if (!is.null(ptr_result)) {
  ptr_df <- ptr_result$out
  cat(sprintf("Pointer periods detected: %d (of %d rings)\n",
              sum(ptr_df$pointer.year, na.rm = TRUE), N_SEC))
  ptr_pos <- ptr_df[!is.na(ptr_df$pointer.year) & ptr_df$pointer.year == 1 &
                      !is.na(ptr_df$perc.pos) & ptr_df$perc.pos >= 50, ]
  ptr_neg <- ptr_df[!is.na(ptr_df$pointer.year) & ptr_df$pointer.year == 1 &
                      !is.na(ptr_df$perc.neg) & ptr_df$perc.neg >= 50, ]
  if (nrow(ptr_pos) > 0) {
    ptr_pos$doy  <- round(as.numeric(rownames(ptr_pos)) * (365 / N_SEC))
    ptr_pos$mese <- nomi_mesi[pmax(1, pmin(12, ceiling(ptr_pos$doy / (365 / 12))))]
    cat("Positive pointer periods (≥50% sites above threshold):\n"); print(ptr_pos)
  }
  if (nrow(ptr_neg) > 0) {
    ptr_neg$doy  <- round(as.numeric(rownames(ptr_neg)) * (365 / N_SEC))
    ptr_neg$mese <- nomi_mesi[pmax(1, pmin(12, ceiling(ptr_neg$doy / (365 / 12))))]
    cat("Negative pointer periods (≥50% sites below threshold):\n"); print(ptr_neg)
  }
  write.csv(ptr_df, file.path(OUT_DIR, "pointer_periods.csv"), row.names = TRUE)
  cat("pointer_periods.csv saved\n")
} else {
  ptr_df <- NULL
}

# Resilience components (Lloret et al. 2011) via pointRes::res.comp() ──────────
# res.comp() returns a list of matrices (sites as columns, rings as rows):
#   $resist, $recov, $resil, $rel.resil
# We summarise by column mean across all rings to get one value per site.
cat("\n── Resilience components (Lloret et al. 2011) ──\n")

res_summary <- NULL   # initialise so the later join block is safe even if res.comp() fails
res_result <- tryCatch(
  res.comp(as.data.frame(rwl_sp), nb.yrs = c(4, 4), max.yrs.rec = 10),
  error = function(e) {
    cat("  res.comp() failed:", conditionMessage(e), "\n")
    NULL
  }
)

if (!is.null(res_result)) {
  # Each component is a matrix: rows = rings, cols = sites.
  # colMeans → one value per site.
  site_nms <- colnames(res_result$resist)
  if (!is.null(site_nms) && length(site_nms) > 0) {
    res_summary <- data.frame(
      series         = gsub("\\.", "-", site_nms),   # restore hyphens from make.names()
      resistance     = colMeans(res_result$resist,    na.rm = TRUE),
      recovery       = colMeans(res_result$recov,     na.rm = TRUE),
      rel_resilience = colMeans(res_result$rel.resil, na.rm = TRUE),
      row.names = NULL
    )
    cat("Mean resilience per site (Lloret et al. 2011):\n")
    print(round(res_summary[, -1], 3))
    write.csv(res_summary, file.path(OUT_DIR, "resilience_lloret.csv"), row.names = FALSE)
  }
}

# ══════════════════════════════════════════════════════════════════════════════
# SPATIAL SYNCHRONY  (DendroSync — Alday et al. 2018)
#
# Background: DendroSync quantifies the degree to which tree-ring chronologies
# from different sites share a common signal over time, using variance-covariance
# mixed models. High Rbar across the network indicates a strong "common signal"
# — in classical dendrochronology, typically a regional climate driver.
#
# In CHAOS, the common signal in the acoustic ring series (RMS, GPP/RECO) is
# the synchrony of the Northern Hemisphere phenological cycle: sites whose
# seasonal carbon patterns co-vary strongly share a common climate forcing.
# The moving-window algorithm reveals whether this synchrony is stable across
# the annual cycle or season-specific.
# ══════════════════════════════════════════════════════════════════════════════

cat("\n══ SPATIAL SYNCHRONY (DendroSync) ══\n")

# DendroSync v0.1.5 API:
#   Step 1: dendro.varcov(trait ~ individual, varTime, varGroup, data, homoscedastic)
#           fits a set of variance-covariance mixed models.
#   Step 2: sync(modelList, modname) extracts within- and between-group synchrony.
#
# Data format: long data.frame with one row per (site × ring).
#   rms    → trait (acoustic ring width proxy)
#   series → individual identifier (one per site)
#   year   → time index (ring 1–60)
#   group  → single dummy group ("CHAOS") → all sites in one group →
#             within-group synchrony = network-wide Rbt (what we want)
df_sync_rms <- do.call(rbind, lapply(names(rwl_sp), function(nm) {
  data.frame(
    series = nm,
    year   = seq_len(N_SEC),
    rms    = as.numeric(rwl_sp[[nm]]),
    group  = "CHAOS"
  )
}))
df_sync_rms$year <- as.integer(df_sync_rms$year)

sync_models <- tryCatch(
  dendro.varcov(rms ~ series, varTime = "year", varGroup = "group",
                data = df_sync_rms, homoscedastic = TRUE),
  error = function(e) {
    cat("  dendro.varcov() failed:", conditionMessage(e), "\n"); NULL
  }
)

sync_result <- if (!is.null(sync_models))
  tryCatch(
    sync(sync_models, modname = "mBE"),
    error = function(e) { cat("  sync() failed:", conditionMessage(e), "\n"); NULL })else NULL

if (!is.null(sync_result)) {
  wi <- sync_result$within
  cat("Spatial synchrony (DendroSync mBE):\n")
  print(wi)
  rbt_val <- if ("a_Group" %in% names(wi)) wi$a_Group[1] else NA_real_
  cat(sprintf("  Within-network synchrony (Rbt): %.3f\n", rbt_val))

  # Temporal trend via sync.trend() — wide format (sites as columns)
  rwl_wide <- as.data.frame(rwl_sp)
  names(rwl_wide) <- gsub("-", ".", names(rwl_wide))  # make.names() style
  rownames(rwl_wide) <- seq_len(N_SEC)

  sync_trend_result <- tryCatch(
    sync.trend(rwl_wide, window = 15),
    error = function(e) { cat("  sync.trend() failed:", conditionMessage(e), "\n"); NULL }
  )

  if (!is.null(sync_trend_result)) {
    # sync.trend returns a list; the data.frame element name varies by version
    trend_df <- if (is.data.frame(sync_trend_result))
      sync_trend_result
    else if (!is.null(sync_trend_result$out))
      sync_trend_result$out
    else NULL

    if (!is.null(trend_df)) {
      write.csv(trend_df, file.path(OUT_DIR, "synchrony_dendrosync.csv"), row.names = FALSE)
      cat("synchrony_dendrosync.csv saved\n")

      # Detect time and synchrony columns
      x_col <- intersect(c("window.start", "year", "window"), names(trend_df))[1]
      y_col <- intersect(c("Rbt", "synchrony", "a_Group"), names(trend_df))[1]

      if (!is.na(x_col) && !is.na(y_col)) {
        p_sync <- ggplot(trend_df, aes_string(x = x_col, y = y_col)) +
          geom_line(colour = "#4E79A7", linewidth = 0.8) +
          geom_hline(yintercept = 0, linetype = "dashed", colour = "grey60") +
          scale_x_continuous(breaks = round(seq(1, N_SEC, length.out = 12)),
                             labels = nomi_mesi) +
          labs(title    = "Temporal trend in spatial synchrony (DendroSync)",
               subtitle = paste0("Moving window Rbt  |  window = 15 rings ≈ 90 days\n",
                                 "High Rbt = strong common phenological signal across all sites"),
               x = NULL, y = "Rbt (within-network synchrony)") +
          theme_minimal(base_size = 11) +
          theme(panel.grid.minor = element_blank())

        print(p_sync)
        ggsave(file.path(OUT_DIR, "synchrony_temporal.png"), p_sync,
               width = 8, height = 5, dpi = 200)
      }
    }
  }

  # Save overall synchrony scalar
  write.csv(wi, file.path(OUT_DIR, "synchrony_overall.csv"), row.names = FALSE)
}

# PCA stagionale: ogni punto = 1 anello (~6 giorni)
# La traiettoria PC1-PC2 descrive il "percorso stagionale" del sistema
mat_pca  <- cbind(as.matrix(rwi_sp),
                  as.matrix(rwi_zcr),
                  as.matrix(rwi_gpr))
colnames(mat_pca) <- c(paste0(nomi, "_rms"),
                        paste0(nomi, "_zcr"),
                        paste0(nomi, "_gpr"))
mat_pca[is.na(mat_pca)] <- 1
pca_d  <- prcomp(mat_pca, scale. = TRUE, center = TRUE)
var_e  <- summary(pca_d)$importance[2, ] * 100
pca_df <- data.frame(anno      = seq_len(N_SEC),
                     giorno    = round(seq_len(N_SEC) * 365 / N_SEC),
                     PC1       = pca_d$x[, 1],
                     PC2       = pca_d$x[, 2])
pca_df$stagione <- cut(pca_df$anno,
                       breaks = c(0, 10, 25, 42, 52, 60),
                       labels = c("Inverno","Primavera","Estate","Autunno","Inverno2"))
cat(sprintf("PCA stagionale: PC1=%.1f%% | PC2=%.1f%%\n", var_e[1], var_e[2]))

# ── GRAFICI ANALISI DENDRO ────────────────────────────────────────────────────

col_siti <- setNames(scales::hue_pal()(length(nomi)), nomi)

df_raw <- do.call(rbind, lapply(nomi, function(nm)
  data.frame(sito   = nm,
             anno   = seq_len(N_SEC),
             giorno = round(seq_len(N_SEC) * 365 / N_SEC),
             rms    = raw_list[[nm]]$rms,
             zcr    = raw_list[[nm]]$zcr,
             gpp_reco = raw_list[[nm]]$gpp_reco)))

# Siti presenti dopo detrending
nomi_ok <- nomi[gsub("-", ".", nomi) %in% names(rwi_sp)]

df_rwi <- do.call(rbind, lapply(nomi, function(nm) {
  nm2 <- gsub("-", ".", nm)
  get_v <- function(obj) {
    v <- obj[[nm2]]
    if (is.null(v)) return(rep(NA_real_, N_SEC))
    v <- as.numeric(v); length(v) <- N_SEC; v
  }
  data.frame(sito   = nm,
             anno   = seq_len(N_SEC),
             giorno = round(seq_len(N_SEC) * 365 / N_SEC),
             rms_i  = get_v(rwi_sp),
             zcr_i  = get_v(rwi_zcr),
             gpr_i  = get_v(rwi_gpr))
}))

p_raw <- ggplot(df_raw, aes(x = giorno, y = rms, color = sito)) +
  geom_line(linewidth = 0.5, alpha = 0.8) +
  scale_x_continuous(breaks = round(fraz_ini * 365)[seq(1, 12, 3)],
                     labels = nomi_mesi[seq(1, 12, 3)]) +
  scale_color_manual(values = col_siti) +
  labs(title = "RMS grezzo per sito", x = NULL, y = "RMS", color = NULL) +
  theme_minimal(base_size = 10) +
  theme(legend.position = "right", legend.text = element_text(size = 7),
        panel.grid.minor = element_blank())

p_gpr <- ggplot(df_raw, aes(x = giorno, y = gpp_reco, color = sito)) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "gray60") +
  geom_line(linewidth = 0.5, alpha = 0.8) +
  scale_x_continuous(breaks = round(fraz_ini * 365)[seq(1, 12, 3)],
                     labels = nomi_mesi[seq(1, 12, 3)]) +
  scale_color_manual(values = col_siti) +
  labs(title = "GPP/RECO ratio per sito (>1=sink, <1=source)",
       x = NULL, y = "GPP/RECO", color = NULL) +
  theme_minimal(base_size = 10) +
  theme(legend.position = "right", legend.text = element_text(size = 7),
        panel.grid.minor = element_blank())

p_rwi <- ggplot(df_rwi, aes(x = giorno, y = rms_i, color = sito)) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "gray60") +
  geom_line(linewidth = 0.5, alpha = 0.8) +
  scale_x_continuous(breaks = round(fraz_ini * 365)[seq(1, 12, 3)],
                     labels = nomi_mesi[seq(1, 12, 3)]) +
  scale_color_manual(values = col_siti) +
  labs(title = "Indici detrended (RMS)", x = NULL, y = "Indice", color = NULL) +
  theme_minimal(base_size = 10) +
  theme(legend.position = "right", legend.text = element_text(size = 7),
        panel.grid.minor = element_blank())

top_coppie <- if (length(rc_med) > 0) names(head(rc_med, 5)) else character(0)

p_run <- if (!is.null(df_run) && nrow(df_run) > 0 && length(top_coppie) > 0) {
  df_run |>
    dplyr::filter(coppia %in% top_coppie) |>
    ggplot(aes(x = anno, y = r, color = coppia)) +
    geom_hline(yintercept = c(-0.5, 0, 0.5),
               linetype = c("dotted","dashed","dotted"), color = "gray70") +
    geom_line(linewidth = 0.6, alpha = 0.85) +
    scale_x_continuous(breaks = seq(10, N_SEC, by = 10),
                       labels = paste0("R", seq(10, N_SEC, by = 10))) +
    ylim(-1, 1) +
    labs(title = "Running correlation — top 5 coppie più simili",
         x = NULL, y = "r Pearson", color = NULL) +
    theme_minimal(base_size = 10) +
    theme(legend.position = "right", legend.text = element_text(size = 7),
          panel.grid.minor = element_blank())
} else {
  ggplot() +
    annotate("text", x = 0.5, y = 0.5,
             label = "Running correlation\nnon disponibile",
             size = 4, color = "gray50") +
    theme_void()
}

p_pca <- ggplot(pca_df, aes(x = PC1, y = PC2, color = stagione)) +
  geom_path(color = "gray70", linewidth = 0.4, alpha = 0.5) +
  geom_point(size = 2, alpha = 0.9) +
  scale_color_manual(values = c(
    "Inverno"="#4466cc","Primavera"="#44aa44",
    "Estate"="#dd6622","Autunno"="#aa8833","Inverno2"="#4466cc")) +
  geom_text(data = pca_df[round(seq(1, N_SEC, length.out = 12)), ],
            aes(label = nomi_mesi), size = 2.8, vjust = -0.8, color = "gray40") +
  labs(title  = sprintf("PCA stagionale — PC1=%.0f%% | PC2=%.0f%%",
                        var_e[1], var_e[2]),
       x      = sprintf("PC1 (%.0f%%)", var_e[1]),
       y      = sprintf("PC2 (%.0f%%)", var_e[2]),
       color  = NULL) +
  theme_minimal(base_size = 10) +
  theme(legend.position = "bottom", panel.grid.minor = element_blank())

# ── BIPLOT v2: frecce composite + ellissi + frecce direzionali sul percorso ───
#
# Problema della v1: N_siti frecce per tipo convergono quasi parallele → rumore.
# Soluzione: UNA freccia composita per tipo (media vettoriale dei loadings),
# con punti individuali per sito alla punta → si vede la direzione comune E
# la dispersione interna al gruppo.
# Ellissi (95% CI) per stagione invece di hull → più leggibili.
# Frecce direzionali sul percorso: 6 frecce colorate per stagione.

rot_pca <- as.data.frame(pca_d$rotation[, 1:2])
rot_pca$variable   <- rownames(rot_pca)
rot_pca$metric     <- dplyr::case_when(
  grepl("_rms$", rot_pca$variable) ~ "RMS",
  grepl("_zcr$", rot_pca$variable) ~ "ZCR",
  grepl("_gpr$", rot_pca$variable) ~ "GPR",
  TRUE ~ "altro"
)
rot_pca$site_label <- gsub("_(rms|zcr|gpr)$", "", rot_pca$variable)
rot_pca$magnitude  <- sqrt(rot_pca$PC1^2 + rot_pca$PC2^2)

# ── Frecce composite (una per tipo, media vettoriale) ─────────────────────────
sc_scores <- max(abs(pca_df[, c("PC1","PC2")])) * 0.72
rot_comp <- rot_pca %>%
  filter(metric != "altro") %>%
  group_by(metric) %>%
  summarise(PC1m = mean(PC1), PC2m = mean(PC2), .groups = "drop") %>%
  mutate(
    mag  = sqrt(PC1m^2 + PC2m^2),
    PC1s = PC1m / max(mag) * sc_scores,
    PC2s = PC2m / max(mag) * sc_scores
  )

# ── Posizione siti alla punta della freccia composita del loro tipo ───────────
# (mostra la dispersione interna senza disegnare N frecce)
sf_site <- sc_scores / max(rot_pca$magnitude[rot_pca$metric != "altro"])
rot_sites <- rot_pca %>%
  filter(metric != "altro") %>%
  mutate(PC1t = PC1 * sf_site, PC2t = PC2 * sf_site)

# ── Label automatica degli assi ───────────────────────────────────────────────
pc1_top <- rot_pca %>%
  filter(metric != "altro") %>%
  arrange(desc(abs(PC1))) %>% slice(1:3) %>%
  mutate(dir = ifelse(PC1 > 0, "+", "−")) %>%
  summarise(lab = paste0(dir, metric, "[", site_label, "]", collapse = "  ")) %>%
  pull(lab)
pc2_top <- rot_pca %>%
  filter(metric != "altro") %>%
  arrange(desc(abs(PC2))) %>% slice(1:3) %>%
  mutate(dir = ifelse(PC2 > 0, "+", "−")) %>%
  summarise(lab = paste0(dir, metric, "[", site_label, "]", collapse = "  ")) %>%
  pull(lab)

# ── Frecce direzionali sul percorso (6 punti distribuiti sull'anno) ───────────
idx_dir <- round(seq(4, N_SEC - 4, length.out = 6))
dir_segs <- data.frame(
  x        = pca_df$PC1[idx_dir],
  y        = pca_df$PC2[idx_dir],
  xend     = pca_df$PC1[pmin(idx_dir + 3, N_SEC)],
  yend     = pca_df$PC2[pmin(idx_dir + 3, N_SEC)],
  stagione = pca_df$stagione[idx_dir]
)

# ── Centroidi stagionali (per label) ─────────────────────────────────────────
cent_stag <- pca_df %>%
  group_by(stagione) %>%
  summarise(PC1 = mean(PC1), PC2 = mean(PC2), .groups = "drop")

# ── Palette ──────────────────────────────────────────────────────────────────
COL_STAGIONE <- c(
  "Inverno"   = "#4466cc", "Primavera" = "#44aa44",
  "Estate"    = "#dd6622", "Autunno"   = "#aa8833",
  "Inverno2"  = "#7799ee")
COL_METRIC <- c("RMS" = "#c0392b", "ZCR" = "#2471a3", "GPR" = "#1e8449")

# ── Mesi chiave (5 transizioni fondamentali) ──────────────────────────────────
KEY_RINGS <- c(1, 10, 20, 28, 42, 52, 60)
key_lab   <- pca_df[KEY_RINGS[KEY_RINGS <= N_SEC], ]
key_lab$label <- nomi_mesi[pmax(1L, round(key_lab$giorno * 12 / 365))]

p_biplot_stagionale <- ggplot() +

  # ── 1. Ellissi per stagione (background) ───────────────────────────────────
  stat_ellipse(data = pca_df, aes(x = PC1, y = PC2, fill = stagione),
               geom = "polygon", type = "norm", level = 0.80,
               alpha = 0.10, colour = NA) +
  stat_ellipse(data = pca_df, aes(x = PC1, y = PC2, colour = stagione),
               type = "norm", level = 0.80,
               linewidth = 0.4, alpha = 0.5, linetype = "dashed") +

  # ── 2. Assi al centro ──────────────────────────────────────────────────────
  geom_hline(yintercept = 0, colour = "grey82", linewidth = 0.25) +
  geom_vline(xintercept = 0, colour = "grey82", linewidth = 0.25) +

  # ── 3. Dispersione siti alla punta della freccia composita ─────────────────
  # (punti trasparenti: si vede quanto i siti si disperdono attorno alla media)
  geom_point(data = rot_sites,
             aes(x = PC1t, y = PC2t, colour = metric),
             size = 1.8, alpha = 0.35, shape = 16) +

  # ── 4. Frecce composite (una per tipo) ─────────────────────────────────────
  geom_segment(data = rot_comp,
               aes(x = 0, y = 0, xend = PC1s, yend = PC2s, colour = metric),
               linewidth = 2.2, alpha = 0.92,
               arrow = arrow(length = unit(0.32, "cm"), type = "closed")) +

  # ── 5. Label frecce composite ──────────────────────────────────────────────
  ggrepel::geom_label_repel(
    data = rot_comp,
    aes(x = PC1s * 1.18, y = PC2s * 1.18, label = metric, colour = metric),
    size = 4, fontface = "bold", fill = "white", label.size = 0.3,
    box.padding = 0.4, max.overlaps = 10) +

  # ── 6. Traiettoria stagionale ───────────────────────────────────────────────
  geom_path(data = pca_df, aes(x = PC1, y = PC2),
            colour = "grey40", linewidth = 0.7, alpha = 0.5) +

  # ── 7. Frecce direzionali sul percorso (colorate per stagione) ─────────────
  geom_segment(data = dir_segs,
               aes(x = x, y = y, xend = xend, yend = yend,
                   colour = stagione),
               linewidth = 1.1,
               arrow = arrow(length = unit(0.22, "cm"), type = "closed")) +

  # ── 8. Punti anelli (colorati per stagione) ─────────────────────────────────
  geom_point(data = pca_df,
             aes(x = PC1, y = PC2, fill = stagione),
             shape = 21, size = 2.5, colour = "white",
             stroke = 0.3, alpha = 0.88) +

  # ── 9. Label mesi chiave ───────────────────────────────────────────────────
  ggrepel::geom_text_repel(
    data = key_lab,
    aes(x = PC1, y = PC2, label = label),
    size = 3.3, colour = "grey15", fontface = "bold",
    box.padding = 0.5, max.overlaps = 12,
    segment.size = 0.3, min.segment.length = 0.2) +

  # ── 10. Centroidi stagionali ───────────────────────────────────────────────
  geom_point(data = cent_stag, aes(x = PC1, y = PC2, colour = stagione),
             shape = 18, size = 5, alpha = 0.7) +

  # ── Scale ─────────────────────────────────────────────────────────────────
  scale_fill_manual(values = COL_STAGIONE, name = "Stagione") +
  scale_colour_manual(
    values = c(COL_METRIC, COL_STAGIONE),
    breaks = names(COL_METRIC),
    labels = c(
      "RMS — ampiezza acustica (direzione media)",
      "ZCR — complessità spettrale (direzione media)",
      "GPR — bilancio C, GPP/RECO (direzione media)"
    ),
    name = "Variabile composita"
  ) +
  guides(
    fill   = guide_legend(order = 1,
                          override.aes = list(size = 4.5, alpha = 0.7)),
    colour = guide_legend(order = 2,
                          override.aes = list(linewidth = 1.8, alpha = 1,
                                              shape = NA))
  ) +
  labs(
    title    = sprintf(
      "CHAOS — Spazio fenologico acustico della rete  (PC1=%.0f%% | PC2=%.0f%%)",
      var_e[1], var_e[2]),
    subtitle = sprintf(
      "Ogni punto = 1 anello ≈ 6 gg  ·  frecce = direzione media del loading per tipo di variabile\nPC1: %s\nPC2: %s",
      pc1_top, pc2_top),
    x = sprintf("PC1 (%.0f%%)", var_e[1]),
    y = sprintf("PC2 (%.0f%%)", var_e[2])
  ) +
  theme_minimal(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(colour = "grey94", linewidth = 0.3),
    legend.position  = "right",
    legend.box       = "vertical",
    legend.text      = element_text(size = 8.5),
    plot.title       = element_text(face = "bold", size = 12),
    plot.subtitle    = element_text(size = 8, colour = "grey35",
                                    family = "mono", lineheight = 1.35)
  )

print(p_biplot_stagionale)
ggsave(file.path(OUT_DIR, "pca_stagionale_biplot.png"), p_biplot_stagionale,
       width = 13, height = 9, dpi = 250, bg = "white")
cat("pca_stagionale_biplot.png saved\n")

tavola_dendro <- (p_raw + p_gpr) / (p_rwi + p_run) / (p_pca + plot_spacer()) +
  plot_annotation(
    title    = "CHAOS — Analisi Dendrocronologica",
    subtitle = sprintf(
      "%d siti  ·  %d anelli (= 1 anno)  ·  1 anello ≈ %.0f giorni",
      length(nomi), N_SEC, 365 / N_SEC)
  )

print(tavola_dendro)

ggsave(file.path(OUT_DIR, "analisi_dendro.png"), tavola_dendro,
       width = 16, height = 18, dpi = 200, bg = "white")

# ══════════════════════════════════════════════════════════════════════════════
# 8. SITE-LEVEL PCA (L3) — for three-way Procrustes comparison with L1 and L2
#
# One row per site (15 total), using:
#   - Mean sensitivity per variable (ms_rms, ms_zcr, ms_gpr)
#   - Metabolic activity proxies (rms_medio, r_max, complacency)
#   - Inter-series correlations (ic_rms_mean, ic_gpr_mean)
#   - Seasonal detrended-index means: RMS and GPP/RECO for 4 seasons
#     (5 rings/month → winter=rings 1-10+51-60, spring=11-25, summer=26-42, autumn=43-50)
#
# Variable selection: iterative pairwise collinearity filter
# (Dormann et al. 2013, |r| ≤ 0.85), identical to Scripts 01 and 02.
# Output: pca_dendro_scores.csv — 15 rows × PC columns + site column
# ══════════════════════════════════════════════════════════════════════════════

cat("\n══ SITE-LEVEL PCA (L3 for Procrustes) ══\n")

# Iterative collinearity filter (Dormann et al. 2013, |r| ≤ 0.85)
corr_filter <- function(mat, threshold = 0.85) {
  repeat {
    cm    <- abs(cor(mat, use = "pairwise.complete.obs"))
    diag(cm) <- NA
    max_r <- max(cm, na.rm = TRUE)
    if (max_r <= threshold || ncol(mat) <= 2) break
    mean_r <- colMeans(cm, na.rm = TRUE)
    mat    <- mat[, -which.max(mean_r), drop = FALSE]
  }
  mat
}

# ── EVI-derived active/dormant ring windows ───────────────────────────────────
# Load evi_windows.csv produced by Script 00 (SOS and EOS in DOY units).
# Convert DOY → ring index: ring k covers DOY (k-0.5)*DAYS_RING.
# active_idx  = rings from SOS_ring to EOS_ring (growing season)
# dormant_idx = remaining rings (winter/shoulder dormancy)
# This replaces the fixed season_idx list (winter/spring/summer/autumn)
# with site-specific windows, ensuring L3 is fully coherent with L1 and L2.
DAYS_RING <- 365 / N_SEC   # ≈ 6.08 days per ring (N_SEC = 60, defined above)

evi_win_file <- here("output", "evi_windows.csv")
if (file.exists(evi_win_file)) {
  evi_win <- read.csv(evi_win_file, stringsAsFactors = FALSE)
  cat(sprintf("  EVI windows loaded for %d sites\n", nrow(evi_win)))
} else {
  warning("output/evi_windows.csv not found — run Script 00 first. Using fallback SOS=91, EOS=273.")
  evi_win <- data.frame(pixel = nomi, SOS = 91L, EOS = 273L, stringsAsFactors = FALSE)
}

doy_to_ring <- function(d) as.integer(pmin(pmax(ceiling(d / DAYS_RING), 1L), N_SEC))

# Print ring window diagnostics
cat("\n  EVI-derived ring windows per site (L3 seasonal decomposition):\n")
for (s in nomi) {
  row <- evi_win[evi_win$pixel == s, ]
  if (nrow(row) == 0) row <- data.frame(SOS = 91L, EOS = 273L)
  sos_r <- doy_to_ring(row$SOS); eos_r <- doy_to_ring(row$EOS)
  cat(sprintf("    %-12s  EVI SOS=DOY%3d→ring%2d  EOS=DOY%3d→ring%2d  active=%d rings  dormant=%d rings\n",
              s, row$SOS, sos_r, row$EOS, eos_r,
              eos_r - sos_r + 1L, N_SEC - (eos_r - sos_r + 1L)))
}

# Build site-level feature matrix
# Active/dormant ring means use RAW values (not detrended) to avoid
# the detrending method affecting inter-site seasonal variance.
feat_dendro <- do.call(rbind, lapply(nomi, function(nm) {
  raw   <- raw_list[[nm]]
  rms_v <- raw$rms                    # raw RMS per ring
  gpr_v <- log1p(raw$gpp_reco)       # log1p to compress outlier ratios

  # EVI-derived active/dormant ring indices for this site
  row    <- evi_win[evi_win$pixel == nm, ]
  if (nrow(row) == 0) row <- data.frame(SOS = 91L, EOS = 273L)
  sos_r  <- doy_to_ring(row$SOS)
  eos_r  <- doy_to_ring(row$EOS)
  act_idx <- seq(sos_r, eos_r)
  dor_idx <- setdiff(seq_len(N_SEC), act_idx)

  sm <- function(v, idx) mean(v[idx[idx <= length(v)]], na.rm = TRUE)

  # Identify peak ring (maximum RMS — analogous to maximum growth ring)
  peak_ring <- which.max(rms_v)

  # rownames(ic_rms) use original site names with hyphens — match directly
  ic_rms_v <- if (!is.null(ic_rms) && nm %in% rownames(ic_rms))
    ic_rms[nm, "res.cor"] else NA_real_
  ic_gpr_v <- if (!is.null(ic_gpr) && nm %in% rownames(ic_gpr))
    ic_gpr[nm, "res.cor"] else NA_real_

  row_ms <- ms_tab[ms_tab$site == nm, ]

  data.frame(
    site         = nm,
    ms_rms       = row_ms$ms_rms,
    ms_zcr       = row_ms$ms_zcr,
    ms_gpr       = row_ms$ms_gpr,
    rms_medio    = row_ms$rms_medio,
    r_max        = row_ms$r_max,
    complacency  = row_ms$complacency,
    ic_rms_mean  = ic_rms_v,
    ic_gpr_mean  = ic_gpr_v,
    # EVI-window active/dormant decomposition (replaces fixed seasonal DOY windows)
    rms_active   = sm(rms_v, act_idx),   # metabolic signal during EVI-defined growing season
    rms_dormant  = sm(rms_v, dor_idx),   # winter/dormancy baseline
    rms_peak_ring = peak_ring,            # ring of maximum acoustic activity (≈ latewood peak)
    gpr_active   = sm(gpr_v, act_idx),   # GPP/RECO balance in growing season
    gpr_dormant  = sm(gpr_v, dor_idx)    # GPP/RECO balance in dormancy
  )
}))

# ══════════════════════════════════════════════════════════════════════════════
# PHENOFIT L3 — DENDROCHRONOLOGICAL NETWORK MASTER PROFILE
#
# The critical distinction between L2 and L3:
#   L2: phenofit substrate = raw per-ring acoustic RMS (one site at a time).
#       Absolute amplitude differences between sites are retained.
#       This is purely an ACOUSTIC phenology.
#
#   L3: substrate = z-score-normalised ring-width series, averaged across the
#       ENTIRE NETWORK → "network master profile".
#       Z-scoring (zero mean, unit SD across the 60 rings) removes between-site
#       amplitude differences while preserving within-year shape.  Averaging
#       then isolates the COMMON seasonal signal — the variation synchronous
#       across sites — which is only identifiable given the cross-dating
#       framework of dendrochronology.  A single-site recording cannot produce
#       this profile; it requires knowing which ring is "the same year" in every
#       tree (i.e. the cross-dating structure).
#
# Two-level output:
#   Global: phenofit on master_profile → Greenup/Maturity/Senescence/Dormancy
#           for the network as a whole.
#   Site:   phenofit on rwl_z[, site] (z-scored site series) → site-specific
#           phases.
#   Delta:  ΔPhase = site_phase − global_phase → anomaly from network template.
#           This encodes how each site's phenological timing deviates from the
#           common signal extracted by the cross-dating.
#
# Period masks and per-period RMS/GPR/ZCR statistics are retained unchanged
# (they still describe the ACOUSTIC character of each phenological window).
# ══════════════════════════════════════════════════════════════════════════════

cat("══ PHENOFIT L3: DENDROCHRONOLOGICAL NETWORK MASTER PROFILE ══\n")

# ── Step 1: z-score normalise the ring-width matrix ──────────────────────────
# rwl_sp was built from scaled normalised RMS: 0.013 + rms_n * 0.065.
# scale() centres and scales each column (site) to mean=0, sd=1, preserving
# the within-year seasonal shape but removing between-site amplitude offsets.
rwl_mat <- as.matrix(rwl_sp)                      # 60 rows × N_sites cols
rwl_z   <- scale(rwl_mat)                         # z-score per site column

# ── Step 2: network master profile ───────────────────────────────────────────
master_profile <- rowMeans(rwl_z, na.rm = TRUE)   # 60-point cross-site mean

# ══════════════════════════════════════════════════════════════════════════════
# L3 NETWORK METRICS — genuine dendrochronological contribution
#
# Each ring = ~6 days.  rwl_z = z-scored ring-width (scale() per site column).
# master_profile = rowMeans(rwl_z) = the common seasonal trajectory of the
# network after removing between-site amplitude differences.
#
# Metrics:
#   1. sync_profile     — sd across sites at each ring (low = all sites agree)
#   2. site_master_cor  — Pearson r of each site's z-profile with master_profile
#   3. residual_sd      — sd of (site_z − master) across 60 rings
#   4. doy_peak / doy_trough — when does RMS peak / trough in the year (no curve fitting)
#   5. amplitude_ratio  — peak RMS / trough RMS (contrast of seasonal cycle)
#   6. season_half_width — |doy_peak − doy_trough| (width of the active half)
#   7. Residual profiles and synchrony profile saved as CSVs for visualisation
# ══════════════════════════════════════════════════════════════════════════════

cat("══ L3 NETWORK METRICS ══\n")

ring_doy_pf <- (seq_len(N_SEC) - 0.5) * DAYS_RING   # DOY centres (~3, ~9, ~15 …)

# ── 1. Synchrony profile: sd across sites at each ring ───────────────────────
# Low sd at ring r = all sites behave similarly in that 6-day window (synchronous)
# High sd = sites diverge (site-specific responses dominate)
sync_profile <- apply(rwl_z, 1, sd, na.rm = TRUE)   # length N_SEC

sync_profile_df <- data.frame(
  ring       = seq_len(N_SEC),
  doy        = ring_doy_pf,
  master_z   = master_profile,
  sync_sd    = sync_profile,        # lower = more synchronous
  sync_index = 1 / (1 + sync_profile)  # 0-1 index: 1 = perfect synchrony
)
write.csv(sync_profile_df, file.path(OUT_DIR, "L3_sync_profile.csv"),   row.names = FALSE)
write.csv(sync_profile_df[, c("ring","doy","master_z")],
          file.path(OUT_DIR, "L3_master_profile.csv"), row.names = FALSE)

cat(sprintf("  Network master profile: peak at DOY %.0f, trough at DOY %.0f\n",
            ring_doy_pf[which.max(master_profile)],
            ring_doy_pf[which.min(master_profile)]))
cat(sprintf("  Min synchrony (max sd=%.2f) at DOY %.0f\n",
            max(sync_profile, na.rm=TRUE),
            ring_doy_pf[which.max(sync_profile)]))
cat(sprintf("  Max synchrony (min sd=%.2f) at DOY %.0f\n",
            min(sync_profile, na.rm=TRUE),
            ring_doy_pf[which.min(sync_profile)]))

# ── 2-6. Per-site network metrics ─────────────────────────────────────────────
rwl_mat_raw <- as.matrix(rwl_sp)   # raw (unscaled) for amplitude metrics

net_metrics_list <- list()

for (nm in nomi) {

  # Column lookup (make.names() may convert hyphens to dots)
  nm_z   <- if (nm %in% colnames(rwl_z))       nm else gsub("-", ".", nm)
  nm_raw <- if (nm %in% colnames(rwl_mat_raw))  nm else gsub("-", ".", nm)

  site_z   <- if (nm_z   %in% colnames(rwl_z))       as.numeric(rwl_z[, nm_z])
              else rep(NA_real_, N_SEC)
  site_raw <- if (nm_raw %in% colnames(rwl_mat_raw))  as.numeric(rwl_mat_raw[, nm_raw])
              else rep(NA_real_, N_SEC)

  # 2. Correlation with master profile
  r_master <- tryCatch(cor(site_z, master_profile, use = "complete.obs"),
                       error = function(e) NA_real_)

  # 3. Residual sd: how much does the site deviate from the common shape?
  resid_v  <- site_z - master_profile
  resid_sd <- sd(resid_v, na.rm = TRUE)

  # 4. Acoustic peak and trough (raw scale, no curve fitting)
  pk_ring  <- if (any(is.finite(site_raw))) which.max(site_raw) else NA_integer_
  tr_ring  <- if (any(is.finite(site_raw))) which.min(site_raw) else NA_integer_
  doy_peak   <- if (!is.na(pk_ring)) ring_doy_pf[pk_ring] else NA_real_
  doy_trough <- if (!is.na(tr_ring)) ring_doy_pf[tr_ring] else NA_real_

  # 5. Amplitude ratio (peak / trough)
  pk_val   <- if (!is.na(pk_ring)) site_raw[pk_ring] else NA_real_
  tr_val   <- if (!is.na(tr_ring)) site_raw[tr_ring] else NA_real_
  amp_ratio <- if (!is.na(pk_val) && !is.na(tr_val) && tr_val > 1e-10)
    pk_val / tr_val else NA_real_

  # 6. Season half-width: |doy_peak − doy_trough|
  half_width <- if (!is.na(doy_peak) && !is.na(doy_trough))
    abs(doy_peak - doy_trough) else NA_real_

  cat(sprintf("  %-12s  r_master=%+.3f  resid_sd=%.3f  peak_DOY=%.0f  trough_DOY=%.0f  amp_ratio=%.2f\n",
              nm, r_master, resid_sd, doy_peak, doy_trough, amp_ratio))

  net_metrics_list[[nm]] <- data.frame(
    site          = nm,
    # How well does this site match the network template?
    site_master_cor  = r_master,   # +1 = perfectly typical, near 0 = idiosyncratic
    residual_sd      = resid_sd,   # high = site shape differs from network
    # Acoustic phenological timing (no curve fitting, raw peak/trough)
    doy_peak         = doy_peak,
    doy_trough       = doy_trough,
    amplitude_ratio  = amp_ratio,
    season_half_width = half_width,
    stringsAsFactors = FALSE
  )
}

net_metrics_L3 <- do.call(rbind, net_metrics_list)
rownames(net_metrics_L3) <- NULL

cat(sprintf("\n  Network mean site_master_cor = %.3f  (range %.3f – %.3f)\n",
            mean(net_metrics_L3$site_master_cor, na.rm=TRUE),
            min(net_metrics_L3$site_master_cor,  na.rm=TRUE),
            max(net_metrics_L3$site_master_cor,  na.rm=TRUE)))

# Save residual profiles (per site deviation from master, 60 rings)
resid_mat <- sweep(rwl_z, 1, master_profile, "-")
resid_df  <- as.data.frame(resid_mat)
names(resid_df) <- gsub("\\.", "-", names(resid_df))
resid_df$ring <- seq_len(N_SEC)
resid_df$doy  <- ring_doy_pf
write.csv(resid_df, file.path(OUT_DIR, "L3_residual_profiles.csv"), row.names = FALSE)

# Save per-site z-score profiles for Script 04 visualisation
rwl_z_df   <- as.data.frame(rwl_z)
rwl_z_df$ring <- seq_len(N_SEC)
rwl_z_df$doy  <- ring_doy_pf
rwl_z_long <- tidyr::pivot_longer(rwl_z_df, cols = -c(ring, doy),
                                   names_to = "site", values_to = "z_score") %>%
  mutate(site = gsub("\\.", "-", site))
write.csv(rwl_z_long, file.path(OUT_DIR, "L3_site_profiles.csv"), row.names = FALSE)
write.csv(net_metrics_L3, file.path(OUT_DIR, "L3_network_metrics.csv"), row.names = FALSE)

# Join new L3 network metrics into feat_dendro
feat_dendro <- feat_dendro %>% dplyr::left_join(net_metrics_L3, by = "site")

# ── Join Lloret resilience components (per site) ──────────────────────────────
# resistance / recovery / rel_resilience from resilience() have no direct
# flux equivalent: they characterise how each site's acoustic ring series
# responds to perturbation periods relative to pre-/post-event values.
if (!is.null(res_summary) && is.data.frame(res_summary)) {
  res_for_join <- res_summary %>%
    rename(site = series) %>%
    mutate(site = gsub("\\.", "-", site)) %>%  # normalise make.names() dots back to hyphens
    rename(lloret_resistance   = resistance,
           lloret_recovery     = recovery,
           lloret_rel_resil    = rel_resilience)
  feat_dendro <- feat_dendro %>% dplyr::left_join(res_for_join, by = "site")
  cat(sprintf("  Lloret resilience joined for %d sites\n",
              sum(!is.na(feat_dendro$lloret_resistance))))
}

# phenofit_L3 removed — L3 network metrics saved as L3_network_metrics.csv

# ══════════════════════════════════════════════════════════════════════════════
# SITE-LEVEL PCA (L3) — for three-way Procrustes comparison
# Features: phenological timing (all 4 points) + per-period RMS + GPR
#           + dendrochronological statistics from dplR
# ══════════════════════════════════════════════════════════════════════════════
cat("\n══ SITE-LEVEL PCA (L3 for Procrustes) ══\n")

# Protected features (bypass collinearity filter)
# rms_medio = trunk size (global metabolic level); ms_rms = ring sensitivity.
# Both are core dendrochronological descriptors that should survive filtering.
PCA_PROTECTED_L3 <- c("rms_medio", "ms_rms")

pca_features_L3 <- c(
  # ── Intra-annual variability (ring-to-ring, ~6 days each) ────────────────────
  # ms_rms: how rugose is the acoustic seasonal curve? (sensitivity in dendro terms)
  # complacency: inverse — how smooth/stable is the seasonal profile?
  "ms_rms",        # PROTECTED
  "ms_zcr",
  "ms_gpr",
  "rms_medio",     # PROTECTED: baseline acoustic level
  "complacency",
  # ── Inter-site synchrony ──────────────────────────────────────────────────────
  # ic_rms_mean: how strongly does this site co-vary with the rest of the network?
  # site_master_cor: correlation of this site's z-profile with the network mean
  # residual_sd: how idiosyncratic is this site's shape?
  "ic_rms_mean",
  "ic_gpr_mean",
  "site_master_cor",
  "residual_sd",
  # ── Acoustic timing without curve fitting ─────────────────────────────────────
  # doy_peak: when does acoustic energy peak? (≈ metabolic summer maximum)
  # doy_trough: when is acoustic energy at minimum? (≈ winter dormancy)
  # amplitude_ratio: how strong is the seasonal contrast?
  # season_half_width: how quickly does the system transition peak↔trough?
  "doy_peak",
  "doy_trough",
  "amplitude_ratio",
  "season_half_width",
  # ── EVI-window active/dormant decomposition ───────────────────────────────────
  "rms_active", "rms_dormant",
  "gpr_active", "gpr_dormant",
  "rms_peak_ring",
  # ── Lloret resilience: response/recovery around pointer periods ───────────────
  "lloret_resistance", "lloret_recovery", "lloret_rel_resil"
)

feat_ok_L3 <- intersect(pca_features_L3, names(feat_dendro))
feat_mat   <- as.matrix(feat_dendro[, feat_ok_L3])
rownames(feat_mat) <- feat_dendro$site

# Impute column means; drop zero-variance
feat_mat <- apply(feat_mat, 2, function(x) {
  x[!is.finite(x)] <- mean(x[is.finite(x)])
  x
})
keep_l3 <- apply(feat_mat, 2, function(x) {
  v <- var(x, na.rm = TRUE); !is.na(v) && v > 1e-10
})
feat_mat <- feat_mat[, keep_l3, drop = FALSE]

# Collinearity filter (Dormann et al. 2013, |r| ≤ 0.85)
protected_l3 <- intersect(PCA_PROTECTED_L3, colnames(feat_mat))
removed_l3   <- character(0)
repeat {
  cm <- cor(feat_mat, use = "pairwise.complete.obs"); diag(cm) <- 0
  cm[protected_l3, ] <- 0; cm[, protected_l3] <- 0
  if (max(abs(cm), na.rm = TRUE) <= 0.85) break
  drop <- names(which.max(colMeans(abs(cm), na.rm = TRUE)))
  if (drop %in% protected_l3) break
  removed_l3 <- c(removed_l3, drop)
  feat_mat <- feat_mat[, colnames(feat_mat) != drop, drop = FALSE]
}
cat(sprintf("Features retained: %d (removed: %s)\n",
            ncol(feat_mat),
            if (length(removed_l3)) paste(removed_l3, collapse=", ") else "none"))

# PCA
pca_l3   <- prcomp(feat_mat, scale. = TRUE, center = TRUE)
var_e_l3 <- summary(pca_l3)$importance[2, ] * 100
for (k in seq_len(min(4L, length(var_e_l3))))
  cat(sprintf("  PC%d: %5.1f%%  cum: %5.1f%%\n", k, var_e_l3[k], cumsum(var_e_l3)[k]))

pca_dendro_scores      <- as.data.frame(pca_l3$x)
pca_dendro_scores$site <- feat_dendro$site

# Biplot L3
rot_l3 <- as.data.frame(pca_l3$rotation[, 1:2])
rot_l3$variable  <- rownames(rot_l3)
rot_l3$magnitude <- sqrt(rot_l3$PC1^2 + rot_l3$PC2^2)
rot_l3 <- head(rot_l3[order(rot_l3$magnitude, decreasing = TRUE), ],
               min(14L, nrow(rot_l3)))

sc_range <- max(abs(pca_dendro_scores[, c("PC1","PC2")]), na.rm = TRUE)
ld_range <- max(abs(rot_l3[, c("PC1","PC2")]), na.rm = TRUE)
sf_l3    <- sc_range / ld_range * 0.72
rot_l3$PC1s <- rot_l3$PC1 * sf_l3
rot_l3$PC2s <- rot_l3$PC2 * sf_l3

p_biplot_L3 <- ggplot() +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey75") +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey75") +
  geom_segment(data = rot_l3,
               aes(x = 0, y = 0, xend = PC1s, yend = PC2s),
               arrow  = arrow(length = unit(0.22, "cm"), type = "closed"),
               colour = "#7B4F9E", linewidth = 0.65, alpha = 0.85) +
  geom_text_repel(data = rot_l3,
                  aes(x = PC1s, y = PC2s, label = variable),
                  colour = "#7B4F9E", size = 2.8, fontface = "italic",
                  max.overlaps = 25, box.padding = 0.35) +
  geom_point(data = pca_dendro_scores, aes(x = PC1, y = PC2),
             size = 3.8, colour = "#ef9f27") +
  geom_text_repel(data = pca_dendro_scores, aes(x = PC1, y = PC2, label = site),
                  colour = "grey20", size = 3.2, fontface = "bold",
                  max.overlaps = 25, box.padding = 0.4) +
  labs(title    = "L3 PCA Biplot — Dendrochronological Network Metrics",
       subtitle = sprintf("PC1=%.1f%%  |  PC2=%.1f%%", var_e_l3[1], var_e_l3[2]),
       x = sprintf("PC1 (%.1f%%)", var_e_l3[1]),
       y = sprintf("PC2 (%.1f%%)", var_e_l3[2])) +
  theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank())

print(p_biplot_L3)
ggsave(file.path(OUT_DIR, "biplot_L3.png"), p_biplot_L3,
       width = 10, height = 8, dpi = 250, bg = "white")

# ══════════════════════════════════════════════════════════════════════════════
# SAVE OUTPUTS
# ══════════════════════════════════════════════════════════════════════════════
cat("\n══ SALVATAGGIO CSV ══\n")

# Per-ring raw metrics (site × ring)
df_metriche_raw <- do.call(rbind, lapply(nomi, function(nm) {
  d  <- raw_list[[nm]]
  dd <- dati_list[[nm]]
  data.frame(site       = nm,
             ring       = seq_len(N_SEC),
             doy_approx = round(seq_len(N_SEC) * 365 / N_SEC),
             rms        = d$rms,
             zcr        = d$zcr,
             gpp_reco   = d$gpp_reco,
             rms_n      = dd$rms_n,
             zcr_n      = dd$zcr_n,
             gpp_reco_n = dd$gpp_reco_n,
             r          = dd$r)
}))

write.csv(df_metriche_raw,           file.path(OUT_DIR, "metriche_dendro.csv"),      row.names = FALSE)
write.csv(net_metrics_L3,            file.path(OUT_DIR, "L3_network_metrics.csv"),   row.names = FALSE)
write.csv(pca_dendro_scores,         file.path(OUT_DIR, "pca_dendro_scores.csv"),    row.names = FALSE)
write.csv(pca_df,                    file.path(OUT_DIR, "pca_dendro.csv"),           row.names = FALSE)

cat("\n── Script 03 complete ──\n")
cat(sprintf("  Outputs saved to: %s\n", OUT_DIR))
