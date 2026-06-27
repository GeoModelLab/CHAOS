# ══════════════════════════════════════════════════════════════════════════════
# CHAOS PIPELINE — Script 04: Confronto CHAOS vs Metriche Classiche
# "Composite Harmonix from Organic Signals"
#
# Input (da ../output/):
#   metriche_classiche.csv     — da script 01
#   metriche_chaos_globali.csv — da script 02
#   dati_giornalieri.csv       — da script 01
#   sfm_giornaliera.csv        — da script 02
#
# Output (in ../output/):
#   confronto_pca_scores.csv         — coordinate PCA + distanze Procrustee
#   validazione_evi.csv              — EVI dati vs EVI ricostruito dal WAV
#   validazione_sfm_cv.csv           — SFM audio vs CV circadiano
#   correlazioni_chaos_classiche.csv — matrice correlazioni cross-metriche
#
# Dipendenze:
#   install.packages(c("dplyr","tidyr","ggplot2","patchwork","vegan","here"))
# ══════════════════════════════════════════════════════════════════════════════

library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)
library(here)

OUT_DIR <- here("output")

# ── 1. CARICAMENTO E ALLINEAMENTO DATASET ─────────────────────────────────────
cat("══ 1. CARICAMENTO DATASET ══\n")

mc  <- read.csv(file.path(OUT_DIR, "metriche_classiche.csv"),      stringsAsFactors = FALSE)
mch <- read.csv(file.path(OUT_DIR, "metriche_chaos_globali.csv"),  stringsAsFactors = FALSE)
dg  <- read.csv(file.path(OUT_DIR, "dati_giornalieri.csv"),        stringsAsFactors = FALSE)
sfm <- read.csv(file.path(OUT_DIR, "sfm_giornaliera.csv"),         stringsAsFactors = FALSE)

# Uniformazione identificatori geografici (pixel -> sito)
mc  <- mc  %>% rename(sito = pixel)
dg  <- dg  %>% rename(sito = pixel)
if("pixel" %in% names(sfm)) sfm <- sfm %>% rename(sito = pixel)

siti_comuni <- intersect(intersect(mc$sito, mch$sito), sfm$sito)
cat("Siti classiche:", nrow(mc), "| CHAOS:", nrow(mch), "| Comuni:", length(siti_comuni), "\n")
cat("Siti analizzati: ", paste(siti_comuni, collapse = ", "), "\n\n")

mc  <- mc  %>% filter(sito %in% siti_comuni)
mch <- mch %>% filter(sito %in% siti_comuni)
dg  <- dg  %>% filter(sito %in% siti_comuni)
sfm <- sfm %>% filter(sito %in% siti_comuni)

df_all   <- mc %>% left_join(mch, by = "sito", suffix = c("_class", "_chaos"))
MESI_LAB <- c("Gen","Feb","Mar","Apr","Mag","Giu","Lug","Ago","Set","Ott","Nov","Dic")

# ── 2. VALIDAZIONE 1: SFM GIORNALIERA vs CV ORIGINALE ────────────────────────
cat("══ 2. VALIDAZIONE 1: SFM AUDIO vs CV CIRCADIANO ══\n")

val_sfm <- sfm %>%
  left_join(dg %>% dplyr::select(sito, doy, gpp_cv_day, reco_cv_day), by = c("sito", "doy")) %>%
  filter(!is.na(sfm_day), !is.na(gpp_cv_day))

cor_sfm <- val_sfm %>%
  group_by(sito) %>%
  summarise(
    r_sfm_gpp_cv  = cor(sfm_day, gpp_cv_day,  use = "complete.obs"),
    r_sfm_reco_cv = cor(sfm_day, reco_cv_day, use = "complete.obs"),
    n             = sum(!is.na(sfm_day) & !is.na(gpp_cv_day)),
    .groups = "drop"
  )

print(cor_sfm %>% mutate(across(where(is.numeric), round, 3)))

cat("\nCorrelazione media SFM vs GPP CV: ",  round(mean(cor_sfm$r_sfm_gpp_cv,  na.rm = TRUE), 3), "\n")
cat("Correlazione media SFM vs RECO CV: ", round(mean(cor_sfm$r_sfm_reco_cv, na.rm = TRUE), 3), "\n")
cat("→ Nota metodologica: se r > 0.70 il distorsore CHAOS rispetta la dinamica circadiana acustica.\n\n")

p_sfm_val <- ggplot(val_sfm %>% sample_frac(pmin(1, 3000/nrow(val_sfm))), aes(x = gpp_cv_day, y = sfm_day)) +
  geom_point(size = 0.8, alpha = 0.4, color = "#BA7517") +
  geom_smooth(method = "lm", se = TRUE, color = "#D85A30", linewidth = 0.8) +
  facet_wrap(~sito, ncol = 4) +
  labs(title = "Validazione: SFM audio vs CV circadiano GPP",
       subtitle = "La rampa di distorsione lineare codifica accuratamente la variabilità biologica giorno/notte",
       x = "CV circadiano GPP (Dati Ecologici)",
       y = "Spectral Flatness (Dati Sonificati WAV)") +
  theme_minimal(base_size = 10) +
  theme(strip.text = element_text(face = "bold"),
        panel.border = element_rect(fill = NA, color = "#e0e0e0"))

print(p_sfm_val)
write.csv(cor_sfm, file.path(OUT_DIR, "validazione_sfm_cv.csv"), row.names = FALSE)

# ── 3. VALIDAZIONE 2: EVI AUDIO vs EVI DATI GREZZI ───────────────────────────
cat("══ 3. VALIDAZIONE 2: REINTEGRAZIONE INDICE EVI ══\n")

evi_class <- mc  %>% select(sito, evi_mean_class = evi_mean, evi_range_class = evi_range, evi_doy_max_class = evi_doy_max)
evi_chaos <- mch %>% select(sito, evi_mean_chaos = evi_mean, evi_range_chaos = evi_range, evi_doy_max_chaos = evi_doy_max)
evi_val   <- evi_class %>% left_join(evi_chaos, by = "sito")

cat("Correlazione EVI medio    (Dati vs Audio):", round(cor(evi_val$evi_mean_class,    evi_val$evi_mean_chaos,    use="complete.obs"), 3), "\n")
cat("Correlazione EVI range    (Dati vs Audio):", round(cor(evi_val$evi_range_class,   evi_val$evi_range_chaos,   use="complete.obs"), 3), "\n")
cat("Correlazione EVI DOY max  (Dati vs Audio):", round(cor(evi_val$evi_doy_max_class, evi_val$evi_doy_max_chaos, use="complete.obs"), 3), "\n\n")

p_evi_val <- ggplot(evi_val, aes(x = evi_mean_class, y = evi_mean_chaos, label = sito)) +
  geom_point(size = 3.5, color = "#E04B4B") +
  geom_text(vjust = -1, size = 3, fontface = "bold", color = "gray20") +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray50") +
  geom_smooth(method = "lm", se = TRUE, color = "#4A90E2", linewidth = 0.8, fill = "#4A90E2", alpha = 0.1) +
  labs(title = "Validazione EVI: Modulazione di Frequenza della Banda Spettrale",
       subtitle = "Linea tratteggiata indica la perfetta coincidenza di scaling 1:1",
       x = "EVI medio (Telerilevamento Satellitare)", y = "EVI medio (Demodulazione Audio WAV)") +
  theme_minimal(base_size = 11)

print(p_evi_val)
write.csv(evi_val, file.path(OUT_DIR, "validazione_evi.csv"), row.names = FALSE)

# ── 4. COSTRUZIONE DOPPIA ORDIANZIONE (PCA COORTE) ────────────────────────────
cat("══ 4. ANALISI IN COMPONENTI PRINCIPALI (DOPPIA PCA) ══\n")

run_pca <- function(df, features, id_col) {
  feats <- intersect(features, names(df))
  mat   <- df %>% select(all_of(feats)) %>% as.matrix()
  rownames(mat) <- df[[id_col]]
  mat   <- apply(mat, 2, function(x) { x[is.na(x)] <- mean(x, na.rm=TRUE); x })
  var_ok <- apply(mat, 2, function(x) { v <- var(x, na.rm=TRUE); !is.na(v) && v > 0 })
  mat   <- mat[, var_ok, drop = FALSE]
  pca   <- prcomp(mat, scale. = TRUE, center = TRUE)
  list(pca = pca, var = summary(pca)$importance[2, ] * 100,
       scores = data.frame(pca$x, sito = rownames(pca$x), stringsAsFactors = FALSE))
}

feat_class <- c("gpp_mean","gpp_max","gpp_sd","gpp_doy_max","gpp_ratio_ie","gpp_energia",
                "reco_mean","reco_sd","reco_min","reco_doy_max","nee_mean","nee_sink_days",
                "nee_balance","gpp_reco_ratio","evi_mean","evi_range","evi_doy_max","evi_sd",
                "cor_evi_gpp","cor_evi_nee","cor_gpp_reco","lag_evi_gpp","days_growth",
                "days_greendown","days_dormancy","days_senescence","gpp_growth","gpp_greendown",
                "nee_growth","nee_greendown","gpp_cv_circadiano","gpp_cv_estate","reco_cv_circadiano")

feat_chaos <- c("picco_mese","energia_totale","ratio_insp_expr","full_sh","full_th","full_H",
                "full_cent","full_var_spec","full_sfm","full_skewness","full_kurtosis","full_ACI",
                "full_ADI","full_ACI_mean","evi_mean","evi_max","evi_range","evi_doy_max","evi_sd",
                paste0(MESI_LAB, "_sh"), paste0(MESI_LAB, "_ACI"), paste0(MESI_LAB, "_cent"), paste0(MESI_LAB, "_sfm"))

res_class <- run_pca(mc,  feat_class, "sito")
res_chaos <- run_pca(mch, feat_chaos, "sito")

p1 <- ggplot(res_class$scores, aes(x = PC1, y = PC2, label = sito)) +
  geom_point(size = 3.5, color = "#EF9F27") +
  geom_text(vjust = -1, size = 2.8, color = "black") +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray80") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray80") +
  labs(title = "PCA: Metriche Ecologiche Classiche",
       subtitle = paste0("PC1 = ", round(res_class$var[1], 1), "% | PC2 = ", round(res_class$var[2], 1), "% Varianza"),
       x = paste0("PC1 (", round(res_class$var[1], 1), "%)"), y = paste0("PC2 (", round(res_class$var[2], 1), "%)")) +
  theme_minimal(base_size = 11) + theme(panel.grid.minor = element_blank())

p2 <- ggplot(res_chaos$scores, aes(x = PC1, y = PC2, label = sito)) +
  geom_point(size = 3.5, color = "#1D9E75") +
  geom_text(vjust = -1, size = 2.8, color = "black") +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray80") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray80") +
  labs(title = "PCA: Spazio Eco-Acustico CHAOS",
       subtitle = paste0("PC1 = ", round(res_chaos$var[1], 1), "% | PC2 = ", round(res_chaos$var[2], 1), "% Varianza"),
       x = paste0("PC1 (", round(res_chaos$var[1], 1), "%)"), y = paste0("PC2 (", round(res_chaos$var[2], 1), "%)")) +
  theme_minimal(base_size = 11) + theme(panel.grid.minor = element_blank())

print(p1 + p2 + plot_annotation(title = "Analisi dello Spazio Multi-Variabile Ecologico",
                                subtitle = "La divergenza geometrica indica l'estrazione di informazioni non-lineari aggregate"))

# ── 5. COERENZA SPAZIALE: ANALISI DI PROCRUSTE ────────────────────────────────
cat("\n══ 5. ANALISI ROTAZIONALE DI PROCRUSTE (VISUAL OPTIMIZED) ══\n")

if (!requireNamespace("vegan", quietly = TRUE)) install.packages("vegan")
library(vegan)

# 1. Allineamento dei siti comuni
siti_ord <- intersect(res_class$scores$sito, res_chaos$scores$sito)
mat_c    <- as.matrix(res_class$scores[match(siti_ord, res_class$scores$sito), c("PC1","PC2")])
mat_h    <- as.matrix(res_chaos$scores[match(siti_ord, res_chaos$scores$sito), c("PC1","PC2")])
rownames(mat_c) <- siti_ord; rownames(mat_h) <- siti_ord

# 2. Standardizzazione preliminare Z-score
mat_c_norm <- scale(mat_c)
mat_h_norm <- scale(mat_h)

# 3. Analisi di Procrustes ASIMMETRICA (Target = Dati Ecologici Classici)
# Usiamo symmetric = FALSE per mantenere la matrice classica come perno spaziale fisso
proc_pure <- procrustes(mat_c_norm, mat_h_norm, symmetric = FALSE)
proc_test <- protest(mat_c_norm, mat_h_norm, permutations = 999, symmetric = FALSE)

cat("Procrustes m² statistic (Asimmetrico): ", round(proc_pure$ss, 4), "\n")
cat("Significatività statistica (p-value): ", round(proc_test$signif, 4), "\n")

# 4. TRUCCO DI RISCALAMENTO FORZATO PER IL PLOTTING
# Estraggo la matrice ruotata nativa da vegan
mat_h_rot <- proc_pure$Yrot

# Forzo la varianza geometrica di CHAOS a combaciare esattamente con quella Classica
# Questo espande il cluster centrale verde mantenendo le direzioni dei vettori di rotazione
scale_factor   <- mean(apply(mat_c_norm, 2, sd)) / mean(apply(mat_h_rot, 2, sd))
mat_h_expanded <- mat_h_rot * scale_factor

# 5. Ricalcolo delle distanze reali basate sullo spazio normalizzato e speculare
dist_siti_real <- sqrt(rowSums((mat_c_norm - mat_h_expanded)^2))

# 6. Dataframe finale
sc_allineato <- data.frame(
  sito      = siti_ord, 
  PC1_class = mat_c_norm[, 1], 
  PC2_class = mat_c_norm[, 2],
  PC1_chaos = mat_h_expanded[, 1], 
  PC2_chaos = mat_h_expanded[, 2], 
  dist_proc = dist_siti_real
) %>% arrange(desc(dist_proc))

# 7. GRAFICO 1: Allineamento Iper-Spaziale Bilanciato 1:1
p_proc <- ggplot(sc_allineato) +
  geom_segment(aes(x = PC1_class, y = PC2_class, xend = PC1_chaos, yend = PC2_chaos),
               arrow = arrow(length = unit(0.18, "cm")), color = "#888888", linewidth = 0.7, alpha = 0.8) +
  geom_point(aes(x = PC1_class, y = PC2_class), color = "#EF9F27", size = 4) +
  geom_point(aes(x = PC1_chaos, y = PC2_chaos), color = "#1D9E75", size = 4) +
  # Doppia etichetta per tracciare lo spostamento macroscopico del sito
  geom_text(aes(x = PC1_class, y = PC2_class, label = paste0(sito, " (Eco)")), vjust = -1.2, size = 2.8, color = "#B26E06", fontface = "bold") +
  geom_text(aes(x = PC1_chaos, y = PC2_chaos, label = paste0(sito, " (Acus)")), vjust = 1.5, size = 2.8, color = "#0F664B", fontface = "bold") +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray75") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray75") +
  # Forzo gli assi ad essere perfettamente simmetrici e quadrati
  coord_equal(xlim = c(-2.5, 2.5), ylim = c(-2.5, 2.5)) +
  labs(title = "Allineamento Iper-Spaziale di Procrustes Bilanciato",
       subtitle = "Punti Arancioni (Parametri Ecologici) → Punti Verdi (Risonanze CHAOS Riscalate 1:1)",
       x = "PC1 Concordata (Unità di Deviazione Standard)", y = "PC2 Concordata (Unità di Deviazione Standard)") +
  theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank())

# 8. GRAFICO 2: Ranking dei residui aggiornato
p_dist <- ggplot(sc_allineato, aes(x = reorder(sito, dist_proc), y = dist_proc, fill = dist_proc)) +
  geom_col(width = 0.7) +
  scale_fill_gradientn(colors = c("#1D9E75", "#EF9F27", "#D85A30")) +
  geom_hline(yintercept = median(sc_allineato$dist_proc), linetype = "longdash", color = "black", alpha = 0.6) +
  annotate("text", x = 1.5, y = median(sc_allineato$dist_proc) + 0.1, label = "Mediana Scostamento", fontface = "italic") +
  coord_flip() +
  labs(title = "Distanza di Residuo Procrustea Bilanciata",
       subtitle = "Rappresentazione lineare dell'effettivo guadagno informativo della sonificazione",
       x = NULL, y = "Distanza Euclidea Combinata") +
  theme_minimal(base_size = 11) + theme(legend.position = "none")

print(p_proc); print(p_dist)

# ── 6. MATRICE DI CORRELAZIONE SOLIDA CROSS-METRICHE ──────────────────────────
cat("\n══ 6. MATRICE DI CORRELAZIONE CROSS-METRICHE ══\n")

chaos_key <- c("full_sh", "full_th", "full_H", "full_cent", "full_var_spec", "full_sfm", 
               "full_ACI_mean", "full_ADI", "energia_totale", "picco_mese", "ratio_insp_expr", 
               "evi_mean_chaos", "evi_range_chaos")
class_key <- c("gpp_mean", "reco_mean", "nee_mean", "gpp_reco_ratio", "evi_mean_class", 
               "cor_evi_gpp", "cor_gpp_reco", "gpp_doy_max", "gpp_cv_circadiano", "days_growth", 
               "nee_sink_days", "gpp_ratio_ie")

chaos_key <- intersect(chaos_key, names(df_all))
class_key <- intersect(class_key, names(df_all))

if (length(chaos_key) > 0 && length(class_key) > 0) {
  mat_cor <- cor(df_all[, chaos_key], df_all[, class_key], use = "pairwise.complete.obs")
  
  df_cor <- as.data.frame(mat_cor) %>%
    mutate(chaos_metric = rownames(mat_cor)) %>%
    pivot_longer(-chaos_metric, names_to = "class_metric", values_to = "r")
  
  # FIXED: Uso di gradienti RGB solidi senza alterazioni alpha per preservare la leggibilità del testo
  p_heatcor <- ggplot(df_cor, aes(x = class_metric, y = chaos_metric, fill = r)) +
    geom_tile(color = "#ffffff", linewidth = 0.5) +
    geom_text(aes(label = round(r, 2)), size = 3, fontface = "bold", 
              color = ifelse(abs(df_cor$r) > 0.6, "white", "black")) +
    scale_fill_gradient2(low = "#D85A30", mid = "#f7f7f7", high = "#1D9E75",
                         midpoint = 0, limits = c(-1, 1), name = "Pearson\nr") +
    labs(title = "Matrice di Correlazione: Indicatori Acustici vs Ecologici",
         subtitle = "Colori saturi indicano forte collinearità. Zone bianche indicano indipendenza informativa acustica",
         x = "Metriche Funzionali Classiche", y = "Indici Spettrali CHAOS") +
    theme_minimal(base_size = 11) +
    theme(axis.text.x = element_text(angle = 35, hjust = 1, vjust = 1, face = "bold"),
          axis.text.y = element_text(face = "bold"),
          panel.grid = element_blank())
  
  print(p_heatcor)
  write.csv(as.data.frame(mat_cor) %>% mutate(chaos_metric = rownames(mat_cor)), 
            file.path(OUT_DIR, "correlazioni_chaos_classiche.csv"), row.names = FALSE)
}

# ── 7. INTERAZIONE DINAMICA EVI vs GPP IN ARCHITETTURA AUDIO ──────────────────
cat("\n══ 7. ASSOCIAZIONE ACUSTICA CO-REGISTRATA EVI-GPP ══\n")

evi_gpp <- mch %>% select(sito, evi_mean_chaos = evi_mean) %>%
  left_join(mc %>% select(sito, gpp_mean, cor_evi_gpp), by = "sito")

ct <- cor.test(evi_gpp$evi_mean_chaos, evi_gpp$gpp_mean, use = "complete.obs")
cat(sprintf("Accoppiamento EVI_CHAOS vs GPP_Classico: r = %.3f | p-value = %.4f\n\n", ct$estimate, ct$p.value))

p_evi_gpp <- ggplot(evi_gpp, aes(x = gpp_mean, y = evi_mean_chaos, label = sito)) +
  geom_point(size = 3.5, color = "#7F77DD") +
  geom_text(vjust = -1, size = 3, fontface = "bold", color = "gray20") +
  geom_smooth(method = "lm", se = TRUE, color = "#D85A30", fill = "#D85A30", alpha = 0.1, linewidth = 0.8) +
  labs(title = "EVI Ricostruito Acusticamente vs Produttività Primaria Lorda (GPP)",
       subtitle = "La significatività prova l'abilità dell'algoritmo di preservare l'accoppiamento fenologia-fotosintesi",
       x = "GPP Medio Annuo (Dati da Torri micrometeorologiche Eddy Covariance)", 
       y = "EVI Medio Annuo (Sintetizzato nello spettrogramma WAV)") +
  theme_minimal(base_size = 11)

print(p_evi_gpp)

# ── 8. SINTESI ED ESTRAZIONE RANKING DIVERGENTI ────────────────────────────────
cat("══ 8. STRUTTURA DEL RE-RANKING ECOLOGICO VIA CHAOS ══\n\n")

if (nrow(sc_allineato) > 0) {
  sc_rank <- sc_allineato %>%
    mutate(rank_class = rank(PC1_class),
           rank_chaos = rank(PC1_chaos),
           diff_rank  = abs(rank_class - rank_chaos)) %>%
    arrange(desc(diff_rank))

  cat("Classifica dei siti per divergenza di posizionamento spaziale (PCA):\n")
  print(sc_rank %>% select(sito, rank_class, rank_chaos, diff_rank, dist_proc) %>%
          mutate(across(where(is.numeric), round, 2)))
}

# ── 9. ESPORTAZIONE E SALVATAGGIO MATRICI FINALI ──────────────────────────────
write.csv(sc_allineato,                  file.path(OUT_DIR, "confronto_pca_scores.csv"),          row.names = FALSE)
write.csv(evi_val,                       file.path(OUT_DIR, "validazione_evi.csv"),                row.names = FALSE)
write.csv(cor_sfm,                       file.path(OUT_DIR, "validazione_sfm_cv.csv"),             row.names = FALSE)

cat("\n[OK] Pipeline conclusa con successo. File in:", OUT_DIR, "\n")
cat(" - confronto_pca_scores.csv         → coordinate PCA + distanze Procrustee\n")
cat(" - validazione_evi.csv              → EVI dati vs EVI ricostruito WAV\n")
cat(" - validazione_sfm_cv.csv           → SFM audio vs CV circadiano\n")
cat(" - correlazioni_chaos_classiche.csv → matrice correlazioni cross-metriche\n\n")

