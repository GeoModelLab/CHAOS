# ══════════════════════════════════════════════════════════════════════════════
# 01_prepare_data.R — v2
# Metriche classiche dai dati grezzi per confronto con sonificazione CHAOS
#
# Input:  sites/<sito>.csv
#   Colonne: pixel, doy, hour, GPP_mean, RECO_mean, NEE_mean,
#            EVI_mean (ogni 8 giorni, altrimenti NA),
#            EVI_cv (CV inter-annuale EVI), n_anni
#
# Output:
#   metriche_classiche.csv     — 1 riga per sito, metriche ecofisiologiche
#   dati_giornalieri.csv       — serie giornaliere per tutti i siti
#   pca_classiche_scores.csv   — scores PCA per analisi Procuste
#
# Fix rispetto alla v1:
#   - phenophase rimossa (non presente nei CSV)
#   - CV circadiano calcolato solo sulle ORE DI LUCE (GPP > 0),
#     non su tutte le 24 ore (le ore notturne con GPP=0 gonfiavano il CV)
#   - gpp_reco_ratio rinominato reco_gpp_ratio e corretta la formula:
#     era sum(RECO)/sum(|GPP|) etichettato come "GPP/RECO" — invertito
#   - EVI_cv dal file è CV inter-annuale, non circadiano — documentato
#   - Aggiunte metriche per confronto diretto con sonificazione CHAOS:
#     picco_doy_gpp, picco_doy_reco, sink_start_doy, sink_end_doy
#   - Calcolo lag GPP→RECO (risposta respirazione al segnale fotosintesi)
# ══════════════════════════════════════════════════════════════════════════════

library(dplyr)
library(tidyr)
library(ggplot2)

setwd(dirname(rstudioapi::getActiveDocumentContext()$path))

MESI_LAB <- c("Gen","Feb","Mar","Apr","Mag","Giu",
              "Lug","Ago","Set","Ott","Nov","Dic")
MESI_DOY <- c(1,32,60,91,121,152,182,213,244,274,305,335)

# ══════════════════════════════════════════════════════════════════════════════
# 1. CARICA CSV
# ══════════════════════════════════════════════════════════════════════════════

cat("══ CARICAMENTO ══\n")
files <- list.files("..\\data\\fluxes", pattern="\\.csv$", full.names=TRUE)
siti  <- tools::file_path_sans_ext(basename(files))

# Filtra ai siti con WAV disponibile
siti_wav <- tools::file_path_sans_ext(
  basename(list.files("..\\data\\wav", pattern="\\.wav$")))
if (length(siti_wav) > 0) {
  files <- files[siti %in% siti_wav]
  siti  <- siti[siti %in% siti_wav]
}
cat("Siti:", length(siti), "—", paste(siti, collapse=", "), "\n\n")

df_raw <- lapply(files, function(f) {
  d <- read.csv(f, stringsAsFactors=FALSE)
  names(d) <- tolower(names(d))
  if (!"pixel" %in% names(d))
    d$pixel <- tools::file_path_sans_ext(basename(f))
  d %>% mutate(
    doy       = as.integer(doy),
    hour      = as.integer(hour),
    gpp_mean  = as.numeric(gpp_mean),
    reco_mean = as.numeric(reco_mean),
    nee_mean  = as.numeric(nee_mean),
    evi_mean  = as.numeric(evi_mean),
    evi_cv    = as.numeric(evi_cv),    # CV inter-annuale EVI
    n_anni    = as.integer(n_anni)
  )
}) %>% bind_rows()

cat("Righe:", nrow(df_raw), "| Siti:", n_distinct(df_raw$pixel), "\n\n")

# ══════════════════════════════════════════════════════════════════════════════
# 2. CV CIRCADIANO — solo ore di luce
# ══════════════════════════════════════════════════════════════════════════════
# Il CV circadiano è il proxy del gain del distorsore CHAOS.
# Va calcolato sulle ORE DI LUCE (GPP > 0) per due motivi:
#   1. Le ore notturne con GPP=0 gonfiano artificialmente il CV
#      (std alta, media bassa → CV enorme ma non informativo)
#   2. La distorsione in CHAOS è modulata dalla variabilità FOTOSINTETICA,
#      non dalla variabilità giorno/notte complessiva
# EVI_cv nel file è già il CV inter-annuale — lo useremo separatamente

cat("══ CV CIRCADIANO (ore di luce) ══\n")

# Soglia GPP > 0.1 per ore di fotosintesi SIGNIFICATIVA:
# le medie multi-anno lasciano residui notturni (GPP=0.001-0.009)
# che gonfierebbero il CV se incluse (FR-Fon: GPP>0 per 22h/giorno)
# 0.1 μmol/m²/s è la soglia convenzionale per "luce sufficiente"
GPP_LUX_SOGLIA <- 0.1

cv_circadiano <- df_raw %>%
  filter(gpp_mean >= GPP_LUX_SOGLIA) %>%    # ore di fotosintesi significativa
  group_by(pixel, doy) %>%
  summarise(
    gpp_cv_day  = sd(gpp_mean, na.rm=TRUE) /
      max(mean(gpp_mean, na.rm=TRUE), 0.001),
    reco_cv_day = sd(reco_mean, na.rm=TRUE) /
      max(mean(reco_mean, na.rm=TRUE), 0.001),
    n_ore_luce  = n(),
    .groups     = "drop"
  ) %>%
  filter(n_ore_luce >= 4)    # almeno 4 ore per stima affidabile

cv_annuale <- cv_circadiano %>%
  group_by(pixel) %>%
  summarise(
    gpp_cv_circadiano  = mean(gpp_cv_day, na.rm=TRUE),
    gpp_cv_estate      = mean(gpp_cv_day[doy>90 & doy<270], na.rm=TRUE),
    reco_cv_circadiano = mean(reco_cv_day, na.rm=TRUE),
    reco_cv_estate     = mean(reco_cv_day[doy>90 & doy<270], na.rm=TRUE),
    n_giorni_luce      = n(),
    .groups            = "drop"
  )

cat(sprintf("CV circadiano calcolato (GPP>%.1f) per %d siti\n\n",
            GPP_LUX_SOGLIA, nrow(cv_annuale)))

# ══════════════════════════════════════════════════════════════════════════════
# 3. AGGREGAZIONE GIORNALIERA
# ══════════════════════════════════════════════════════════════════════════════

df_daily <- df_raw %>%
  group_by(pixel, doy) %>%
  summarise(
    gpp_day  = mean(gpp_mean,  na.rm=TRUE),
    reco_day = mean(reco_mean, na.rm=TRUE),
    nee_day  = mean(nee_mean,  na.rm=TRUE),
    # EVI: prendi il primo valore non-NA (è costante per tutto il giorno)
    evi_day  = first(evi_mean[!is.na(evi_mean)]),
    # EVI_cv inter-annuale
    evi_cv_interann = first(evi_cv[!is.na(evi_cv)]),
    n_anni   = first(n_anni),
    .groups  = "drop"
  )

# Interpolazione EVI giornaliera
df_daily <- df_daily %>%
  group_by(pixel) %>%
  mutate(
    evi_interp = {
      doy_v <- doy[!is.na(evi_day)]
      val_v <- evi_day[!is.na(evi_day)]
      if (length(doy_v) >= 2)
        approx(doy_v, val_v, xout=doy, rule=2)$y
      else
        rep(NA_real_, n())
    }
  ) %>%
  ungroup()

# Aggiungi CV giornaliero
df_daily <- df_daily %>%
  left_join(cv_circadiano %>% select(pixel,doy,gpp_cv_day,reco_cv_day),
            by=c("pixel","doy"))

cat("Dati giornalieri:", nrow(df_daily), "righe\n\n")

# ══════════════════════════════════════════════════════════════════════════════
# 4. METRICHE CLASSICHE
# ══════════════════════════════════════════════════════════════════════════════

cat("══ CALCOLO METRICHE ══\n")

metriche_classiche <- df_daily %>%
  group_by(pixel) %>%
  summarise(
    
    # ── GPP ──────────────────────────────────────────────────────────────────
    gpp_mean      = mean(gpp_day, na.rm=TRUE),
    gpp_max       = max(gpp_day,  na.rm=TRUE),
    gpp_sd        = sd(gpp_day,   na.rm=TRUE),
    gpp_energia   = sum(gpp_day,  na.rm=TRUE),  # produttività annuale totale
    gpp_doy_max   = doy[which.max(gpp_day)],    # timing picco
    
    # Asimmetria stagionale GPP:
    # ratio > 1: salita più lunga (crescita primaverile lenta)
    # ratio < 1: discesa più lunga (senescenza autunnale lenta)
    gpp_asimm = {
      d_max <- doy[which.max(gpp_day)]
      soglia <- 0.1 * max(gpp_day, na.rm=TRUE)
      n_su  <- sum(gpp_day[doy <= d_max] > soglia, na.rm=TRUE)
      n_giu <- sum(gpp_day[doy >  d_max] > soglia, na.rm=TRUE)
      n_su / max(1, n_giu)
    },
    
    # Durata stagione vegetativa (GPP > 10% del massimo)
    gpp_season_len = sum(gpp_day > 0.1 * max(gpp_day, na.rm=TRUE), na.rm=TRUE),
    
    # ── RECO ─────────────────────────────────────────────────────────────────
    reco_mean     = mean(reco_day, na.rm=TRUE),
    reco_max      = max(reco_day,  na.rm=TRUE),
    reco_min      = min(reco_day,  na.rm=TRUE),
    reco_sd       = sd(reco_day,   na.rm=TRUE),
    reco_doy_max  = doy[which.max(reco_day)],
    
    # ── NEE ──────────────────────────────────────────────────────────────────
    nee_mean        = mean(nee_day,  na.rm=TRUE),  # negativo = sink
    nee_min         = min(nee_day,   na.rm=TRUE),  # max assorbimento
    nee_max         = max(nee_day,   na.rm=TRUE),  # max rilascio
    nee_balance     = sum(nee_day,   na.rm=TRUE),  # bilancio annuale
    nee_sink_days   = sum(nee_day < 0, na.rm=TRUE),
    nee_source_days = sum(nee_day > 0, na.rm=TRUE),
    
    # Doy inizio e fine periodo sink (per confronto con sonificazione)
    sink_start_doy = {
      d <- doy[nee_day < 0 & !is.na(nee_day)]
      if (length(d)) min(d) else NA_integer_
    },
    sink_end_doy = {
      d <- doy[nee_day < 0 & !is.na(nee_day)]
      if (length(d)) max(d) else NA_integer_
    },
    
    # ── RATIO GPP/RECO ────────────────────────────────────────────────────────
    # Nota: > 1 = GPP domina (sink), < 1 = RECO domina (source)
    # Corrisponde al ratio GPP/RECO dei band energy nella sonificazione
    gpp_reco_ratio = sum(gpp_day,  na.rm=TRUE) /
      max(sum(reco_day, na.rm=TRUE), 0.001),
    
    # RECO/GPP (inverso, per confronto con il ratio spettrale dello script audio)
    reco_gpp_ratio = sum(reco_day, na.rm=TRUE) /
      max(sum(gpp_day, na.rm=TRUE), 0.001),
    
    # ── EVI ──────────────────────────────────────────────────────────────────
    evi_mean     = mean(evi_interp, na.rm=TRUE),
    evi_max      = max(evi_interp,  na.rm=TRUE),
    evi_min      = min(evi_interp,  na.rm=TRUE),
    evi_range    = diff(range(evi_interp, na.rm=TRUE)),
    evi_doy_max  = doy[which.max(evi_interp)],
    evi_sd       = sd(evi_interp,   na.rm=TRUE),
    # CV inter-annuale medio (dal file, misura la variabilità tra anni)
    evi_cv_mean  = mean(evi_cv_interann, na.rm=TRUE),
    
    # ── RELAZIONI TRA VARIABILI ───────────────────────────────────────────────
    cor_evi_gpp  = cor(evi_interp, gpp_day,  use="complete.obs"),
    cor_evi_nee  = cor(evi_interp, nee_day,  use="complete.obs"),
    cor_gpp_reco = cor(gpp_day,    reco_day, use="complete.obs"),
    
    # Lag EVI→GPP: giorno in cui EVI picca rispetto al picco GPP
    # positivo = EVI in anticipo su GPP (verde prima della fotosintesi)
    # negativo = GPP in anticipo su EVI (raro)
    lag_evi_gpp  = doy[which.max(evi_interp)] - doy[which.max(gpp_day)],
    
    # Lag GPP→RECO: sfasamento temporale tra fotosintesi e respirazione
    # positivo = RECO picca dopo GPP (lag eterotrofico)
    lag_gpp_reco = doy[which.max(reco_day)] - doy[which.max(gpp_day)],
    
    .groups = "drop"
  ) %>%
  left_join(cv_annuale, by="pixel")

cat("Metriche:", ncol(metriche_classiche)-1,
    "per", nrow(metriche_classiche), "siti\n\n")

# ══════════════════════════════════════════════════════════════════════════════
# 5. DIAGNOSTICA
# ══════════════════════════════════════════════════════════════════════════════

cat("══ DIAGNOSTICA ══\n\n")

cat("── GPP ──\n")
cat("  Più alto:        ", metriche_classiche$pixel[which.max(metriche_classiche$gpp_mean)],
    round(max(metriche_classiche$gpp_mean, na.rm=TRUE),3), "\n")
cat("  Più basso:       ", metriche_classiche$pixel[which.min(metriche_classiche$gpp_mean)],
    round(min(metriche_classiche$gpp_mean, na.rm=TRUE),3), "\n")
cat("  Picco precoce:   ", metriche_classiche$pixel[which.min(metriche_classiche$gpp_doy_max)],
    "DOY", min(metriche_classiche$gpp_doy_max, na.rm=TRUE), "\n")
cat("  Picco tardivo:   ", metriche_classiche$pixel[which.max(metriche_classiche$gpp_doy_max)],
    "DOY", max(metriche_classiche$gpp_doy_max, na.rm=TRUE), "\n")
cat("  Stagione più lunga:", metriche_classiche$pixel[which.max(metriche_classiche$gpp_season_len)],
    max(metriche_classiche$gpp_season_len, na.rm=TRUE), "giorni\n")

cat("\n── NEE ──\n")
cat("  Sink più forte:  ", metriche_classiche$pixel[which.min(metriche_classiche$nee_mean)],
    round(min(metriche_classiche$nee_mean, na.rm=TRUE),3), "\n")
cat("  Source/neutro:   ", metriche_classiche$pixel[which.max(metriche_classiche$nee_mean)],
    round(max(metriche_classiche$nee_mean, na.rm=TRUE),3), "\n")
cat("  Max giorni sink: ", metriche_classiche$pixel[which.max(metriche_classiche$nee_sink_days)],
    max(metriche_classiche$nee_sink_days, na.rm=TRUE), "giorni\n")

cat("\n── GPP/RECO ratio ──\n")
cat("  GPP domina (sink):  ",
    metriche_classiche$pixel[which.max(metriche_classiche$gpp_reco_ratio)],
    round(max(metriche_classiche$gpp_reco_ratio, na.rm=TRUE),3), "\n")
cat("  RECO domina (source):",
    metriche_classiche$pixel[which.min(metriche_classiche$gpp_reco_ratio)],
    round(min(metriche_classiche$gpp_reco_ratio, na.rm=TRUE),3), "\n")

cat("\n── EVI ──\n")
cat("  EVI medio max:        ", metriche_classiche$pixel[which.max(metriche_classiche$evi_mean)],
    round(max(metriche_classiche$evi_mean, na.rm=TRUE),3), "\n")
cat("  Stagionalità EVI max: ", metriche_classiche$pixel[which.max(metriche_classiche$evi_range)],
    round(max(metriche_classiche$evi_range, na.rm=TRUE),3), "\n")
cat("  Lag EVI→GPP medio:    ",
    round(mean(metriche_classiche$lag_evi_gpp, na.rm=TRUE),1), "giorni\n")

cat("\n── CV circadiano (ore di luce) ──\n")
cat("  GPP più reattivo:  ",
    metriche_classiche$pixel[which.max(metriche_classiche$gpp_cv_circadiano)],
    round(max(metriche_classiche$gpp_cv_circadiano, na.rm=TRUE),3), "\n")
cat("  GPP meno reattivo: ",
    metriche_classiche$pixel[which.min(metriche_classiche$gpp_cv_circadiano)],
    round(min(metriche_classiche$gpp_cv_circadiano, na.rm=TRUE),3), "\n\n")

# ══════════════════════════════════════════════════════════════════════════════
# 6. GRAFICI
# ══════════════════════════════════════════════════════════════════════════════

cat("══ GRAFICI ══\n")

# GPP per sito
print(
  ggplot(df_daily, aes(x=doy, y=gpp_day, color=pixel)) +
    geom_line(linewidth=0.5, alpha=0.8) +
    scale_x_continuous(breaks=MESI_DOY, labels=MESI_LAB) +
    facet_wrap(~pixel, ncol=4, scales="free_y") +
    labs(title="GPP giornaliero (media multi-anno)",
         x=NULL, y="GPP") +
    theme_minimal(base_size=9) +
    theme(legend.position="none",
          strip.text=element_text(face="bold"),
          axis.text.x=element_text(angle=45,hjust=1))
)

# EVI: punti ogni 8gg + interpolazione
print(
  ggplot(df_daily) +
    geom_line(aes(x=doy, y=evi_interp, color=pixel),
              linewidth=0.5, alpha=0.7) +
    geom_point(data=df_daily %>% filter(!is.na(evi_day)),
               aes(x=doy, y=evi_day, color=pixel),
               size=1.2, alpha=0.9) +
    scale_x_continuous(breaks=MESI_DOY, labels=MESI_LAB) +
    facet_wrap(~pixel, ncol=4) +
    labs(title="EVI: punti ogni 8 giorni + interpolazione",
         x=NULL, y="EVI") +
    theme_minimal(base_size=9) +
    theme(legend.position="none",
          strip.text=element_text(face="bold"),
          axis.text.x=element_text(angle=45,hjust=1))
)

# CV circadiano (ore di luce) — proxy distorsore CHAOS
print(
  ggplot(df_daily %>% filter(!is.na(gpp_cv_day)),
         aes(x=doy, y=gpp_cv_day)) +
    geom_line(color="#BA7517", linewidth=0.4, alpha=0.8) +
    geom_smooth(method="loess", se=FALSE,
                color="#D85A30", linewidth=0.7) +
    scale_x_continuous(breaks=MESI_DOY, labels=MESI_LAB) +
    facet_wrap(~pixel, ncol=4, scales="free_y") +
    labs(title="CV circadiano GPP (fotosintesi significativa) — proxy distorsore CHAOS",
         subtitle=paste0("Calcolato su ore GPP>",GPP_LUX_SOGLIA,
                         " · alto CV = forte escursione fotosintetica"),
         x=NULL, y="CV (sd/mean, ore luce)") +
    theme_minimal(base_size=9) +
    theme(strip.text=element_text(face="bold"),
          axis.text.x=element_text(angle=45,hjust=1))
)

# NEE: bilancio annuale
print(
  ggplot(df_daily, aes(x=doy, y=nee_day)) +
    geom_hline(yintercept=0, linetype="dashed", color="gray60") +
    geom_area(aes(fill=nee_day<0), alpha=0.5) +
    geom_line(linewidth=0.4) +
    scale_fill_manual(values=c("TRUE"="#1D9E75","FALSE"="#D85A30"),
                      guide="none") +
    scale_x_continuous(breaks=MESI_DOY, labels=MESI_LAB) +
    facet_wrap(~pixel, ncol=4, scales="free_y") +
    labs(title="NEE giornaliero — verde=sink, rosso=source",
         x=NULL, y="NEE") +
    theme_minimal(base_size=9) +
    theme(strip.text=element_text(face="bold"),
          axis.text.x=element_text(angle=45,hjust=1))
)

# Correlazione EVI-GPP
print(
  ggplot(metriche_classiche,
         aes(x=reorder(pixel,cor_evi_gpp), y=cor_evi_gpp,
             fill=cor_evi_gpp)) +
    geom_col() +
    geom_hline(yintercept=0.5, linetype="dashed", color="gray50") +
    scale_fill_gradient2(low="#D85A30", mid="white", high="#1D9E75",
                         midpoint=0.5, guide="none") +
    coord_flip() +
    labs(title="Correlazione EVI–GPP per sito",
         subtitle="Alta = vegetazione accoppiata alla fotosintesi | Bassa = disaccoppiamento",
         x=NULL, y="Pearson r") +
    theme_minimal(base_size=11)
)

# GPP/RECO ratio vs lag EVI→GPP
print(
  ggplot(metriche_classiche,
         aes(x=lag_evi_gpp, y=gpp_reco_ratio, label=pixel)) +
    geom_hline(yintercept=1, linetype="dashed", color="gray60") +
    geom_vline(xintercept=0, linetype="dashed", color="gray60") +
    geom_point(size=3, color="#EF9F27", alpha=0.9) +
    ggrepel::geom_text_repel(size=3, color="gray30") +
    labs(title="GPP/RECO ratio vs lag EVI→GPP",
         subtitle="Sopra riga = sink netto | Destra = EVI anticipa GPP",
         x="Lag EVI→GPP (giorni)", y="GPP/RECO ratio annuale") +
    theme_minimal(base_size=11)
)

# ══════════════════════════════════════════════════════════════════════════════
# 7. PCA METRICHE CLASSICHE
# ══════════════════════════════════════════════════════════════════════════════

cat("══ PCA ══\n")

feature_class <- c(
  "gpp_mean","gpp_max","gpp_sd","gpp_doy_max","gpp_asimm",
  "gpp_energia","gpp_season_len",
  "reco_mean","reco_sd","reco_doy_max",
  "nee_mean","nee_sink_days","nee_balance","nee_min",
  "gpp_reco_ratio","reco_gpp_ratio",
  "sink_start_doy","sink_end_doy",
  "evi_mean","evi_range","evi_doy_max","evi_sd","evi_cv_mean",
  "cor_evi_gpp","cor_evi_nee","cor_gpp_reco",
  "lag_evi_gpp","lag_gpp_reco",
  "gpp_cv_circadiano","gpp_cv_estate",
  "reco_cv_circadiano","reco_cv_estate"
)
feature_class <- intersect(feature_class, names(metriche_classiche))

mat <- metriche_classiche %>%
  select(all_of(feature_class)) %>% as.matrix()
rownames(mat) <- metriche_classiche$pixel
mat <- apply(mat, 2, function(x){x[is.na(x)] <- mean(x,na.rm=TRUE); x})
var_ok <- apply(mat,2,function(x){v<-var(x,na.rm=TRUE); !is.na(v)&&v>0})
mat    <- mat[,var_ok,drop=FALSE]
cat("Feature:", ncol(mat), "| Siti:", nrow(mat), "\n")

pca   <- prcomp(mat, scale.=TRUE, center=TRUE)
var_e <- summary(pca)$importance[2,]*100
cat("Varianza:\n")
for (i in 1:min(4,length(var_e)))
  cat(sprintf("  PC%d: %.1f%%  cum: %.1f%%\n",
              i, var_e[i], sum(var_e[1:i])))

top1 <- names(head(sort(abs(pca$rotation[,1]),decreasing=TRUE),5))
top2 <- names(head(sort(abs(pca$rotation[,2]),decreasing=TRUE),5))
cat("PC1:", paste(top1,collapse=", "), "\n")
cat("PC2:", paste(top2,collapse=", "), "\n\n")

scores        <- as.data.frame(pca$x)
scores$sito   <- rownames(scores)

print(
  ggplot(scores, aes(x=PC1,y=PC2,label=sito)) +
    geom_hline(yintercept=0,linetype="dashed",color="gray70") +
    geom_vline(xintercept=0,linetype="dashed",color="gray70") +
    geom_point(size=3, color="#EF9F27") +
    ggrepel::geom_text_repel(size=3, color="gray30") +
    labs(title="PCA Metriche Classiche",
         subtitle=sprintf("PC1=%.1f%% | PC2=%.1f%%",var_e[1],var_e[2]),
         x=sprintf("PC1 (%.1f%%)",var_e[1]),
         y=sprintf("PC2 (%.1f%%)",var_e[2])) +
    theme_minimal(base_size=11)
)

# ══════════════════════════════════════════════════════════════════════════════
# 8. SALVA
# ══════════════════════════════════════════════════════════════════════════════

write.csv(metriche_classiche, "metriche_classiche.csv",   row.names=FALSE)
write.csv(scores,             "pca_classiche_scores.csv", row.names=FALSE)
write.csv(df_daily,           "dati_giornalieri.csv",      row.names=FALSE)

cat("══ SALVATO ══\n")
cat("metriche_classiche.csv   —", ncol(metriche_classiche)-1, "metriche\n")
cat("pca_classiche_scores.csv —", nrow(scores), "siti\n")
cat("dati_giornalieri.csv     —", nrow(df_daily), "righe\n")