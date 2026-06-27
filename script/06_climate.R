# ══════════════════════════════════════════════════════════════════════════════
# CHAOS PIPELINE — Script 06: Climate–Phenology Analysis
#
# Input:
#   data/weather_synth.rds        — hourly climate (16 sites × 366 doy × 24h)
#   output/phenology_comparison.csv
#   output/metriche_classiche.csv
#   output/metriche_acustiche.csv
#   output/metriche_dendro.csv
#   output/per_ring_metrics.csv
#
# Analyses:
#   A. Site climate characterisation (annual + seasonal indices)
#   B. Phenological divergence metrics:
#        senescence_lead  = Senescence_L1 − Senescence_L3 (+ = acoustic earlier)
#        spring_lag       = Greenup_L3    − Greenup_L1    (+ = acoustic later)
#        maturity_offset  = Maturity_L2   − Maturity_L1
#   C. Climate × divergence correlations + scatter plots
#   D. Climate PCA with phenological overlay
#   E. Intra-annual temperature × GPR acoustic signal (per-ring, per-site)
#   F. Nighttime T × acoustic CUE (annual)
#
# Outputs (output/):
#   climate_site.csv              — site-level climate indices
#   pheno_divergence.csv          — divergence metrics
#   climate_pheno_cors.csv        — correlation matrix (climate × divergence)
#   climate_pca_scores.csv        — site scores in climate PCA
#   intraannual_T_GPR.csv         — per-ring T–GPR stats
#   climate_divergence_scatter.png
#   climate_pca_biplot.png
#   intraannual_T_GPR.png
# ══════════════════════════════════════════════════════════════════════════════

library(dplyr)
library(tidyr)
library(ggplot2)
library(ggrepel)
library(patchwork)
library(here)

OUT_DIR  <- here("output")
DATA_DIR <- here("data")

SITE_COL <- c(
  "CA-Oas"="#4e9af1","DK-Sor"="#f4845f","FR-Fon"="#2ec4b6",
  "IT-Col"="#e71d36","JP-Api"="#ff9f1c","JP-Spp"="#cbf3f0",
  "JP-Tak"="#8338ec","JP-Yms"="#fb5607","US-Bar"="#3a86ff",
  "US-Ha1"="#ffbe0b","US-MMS"="#06d6a0","US-Moz"="#ef476f",
  "US-Pfa"="#b5e48c","US-UMB"="#9d4edd","US-UMd"="#adb5bd",
  "US-WCr"="#48cae4"
)

cat("══ LOADING DATA ══\n")

wx   <- readRDS(file.path(DATA_DIR, "weather_synth.rds"))
phc  <- read.csv(file.path(OUT_DIR, "phenology_comparison.csv"),  stringsAsFactors = FALSE)
m1   <- read.csv(file.path(OUT_DIR, "metriche_classiche.csv"),    stringsAsFactors = FALSE)
m2   <- read.csv(file.path(OUT_DIR, "metriche_acustiche.csv"),    stringsAsFactors = FALSE)
m3   <- read.csv(file.path(OUT_DIR, "metriche_dendro.csv"),       stringsAsFactors = FALSE)
prm  <- read.csv(file.path(OUT_DIR, "per_ring_metrics.csv"),      stringsAsFactors = FALSE)

cat(sprintf("  weather: %d rows  |  %d sites\n", nrow(wx), length(unique(wx$ID))))
cat(sprintf("  phenology_comparison: %d sites\n\n", nrow(phc)))

# ══════════════════════════════════════════════════════════════════════════════
# A. SITE CLIMATE INDICES
# ══════════════════════════════════════════════════════════════════════════════
cat("══ A. CLIMATE INDICES ══\n")

daily <- wx %>%
  group_by(ID, doy) %>%
  summarise(T_mean  = mean(t,   na.rm = TRUE),
            T_min   = min(t,    na.rm = TRUE),
            T_max   = max(t,    na.rm = TRUE),
            P_day   = sum(p,    na.rm = TRUE),
            VPD     = mean(vpd, na.rm = TRUE),
            RH      = mean(rh,  na.rm = TRUE),
            T_day   = mean(t[hour >= 8  & hour <= 18], na.rm = TRUE),
            T_night = mean(t[hour >= 20 | hour <= 6],  na.rm = TRUE),
            .groups = "drop")

# Monthly T for seasonality index
monthly <- daily %>%
  mutate(month = cut(doy, breaks = c(0,31,59,90,120,151,181,212,243,273,304,334,366),
                     labels = 1:12, include.lowest = TRUE)) %>%
  group_by(ID, month) %>%
  summarise(T_mon = mean(T_mean, na.rm = TRUE), .groups = "drop")

T_seas <- monthly %>%
  group_by(ID) %>%
  summarise(T_seasonality = sd(T_mon, na.rm = TRUE), .groups = "drop")

# Growing season (T > 5°C) length
gs_len <- daily %>%
  filter(T_mean > 5) %>%
  group_by(ID) %>%
  summarise(GS_length = n(), .groups = "drop")

# Frost days
frost <- daily %>%
  filter(T_min < 0) %>%
  group_by(ID) %>%
  summarise(frost_days = n(), .groups = "drop")

# Last spring frost / first autumn frost
lsf <- daily %>%
  filter(T_min < 0, doy <= 180) %>%
  group_by(ID) %>%
  summarise(last_spring_frost = max(doy, na.rm = TRUE), .groups = "drop")

faf <- daily %>%
  filter(T_min < 0, doy > 180) %>%
  group_by(ID) %>%
  summarise(first_autumn_frost = min(doy, na.rm = TRUE), .groups = "drop")

# Summer VPD (Jun–Aug, doy 152–243)
vpd_sum <- daily %>%
  filter(doy >= 152, doy <= 243) %>%
  group_by(ID) %>%
  summarise(VPD_summer = mean(VPD, na.rm = TRUE), .groups = "drop")

# Growing season VPD
vpd_gs <- daily %>%
  filter(T_mean > 5) %>%
  group_by(ID) %>%
  summarise(VPD_gs = mean(VPD, na.rm = TRUE), .groups = "drop")

# Annual precipitation
P_ann <- daily %>%
  group_by(ID) %>%
  summarise(P_annual = sum(P_day, na.rm = TRUE), .groups = "drop")

# Mean nighttime T (annual)
T_night_ann <- daily %>%
  group_by(ID) %>%
  summarise(T_night_mean = mean(T_night, na.rm = TRUE),
            T_day_mean   = mean(T_day,   na.rm = TRUE),
            .groups = "drop")

# Annual T
T_ann <- daily %>%
  group_by(ID) %>%
  summarise(T_annual = mean(T_mean, na.rm = TRUE), .groups = "drop")

# Assemble
clim <- T_ann %>%
  left_join(T_seas,      by = "ID") %>%
  left_join(gs_len,      by = "ID") %>%
  left_join(frost,       by = "ID") %>%
  left_join(lsf,         by = "ID") %>%
  left_join(faf,         by = "ID") %>%
  left_join(vpd_sum,     by = "ID") %>%
  left_join(vpd_gs,      by = "ID") %>%
  left_join(P_ann,       by = "ID") %>%
  left_join(T_night_ann, by = "ID") %>%
  mutate(
    last_spring_frost  = replace_na(last_spring_frost,  0),
    first_autumn_frost = replace_na(first_autumn_frost, 366),
    frost_free_days    = first_autumn_frost - last_spring_frost,
    DTR                = T_day_mean - T_night_mean    # diurnal temperature range
  ) %>%
  rename(site = ID)   # wx uses ID; rename to site for consistency

cat("Climate indices computed:\n")
print(clim %>% select(site, T_annual, T_seasonality, GS_length,
                      VPD_summer, frost_free_days, P_annual, DTR) %>%
      mutate(across(where(is.numeric), ~round(., 2))), n = 20)

write.csv(clim, file.path(OUT_DIR, "climate_site.csv"), row.names = FALSE)

# ══════════════════════════════════════════════════════════════════════════════
# B. PHENOLOGICAL DIVERGENCE METRICS
# ══════════════════════════════════════════════════════════════════════════════
cat("\n══ B. PHENOLOGICAL DIVERGENCE ══\n")

div <- phc %>%
  transmute(
    site,
    # Senescence: + means acoustic anticipates EVI (metabolic leads optical)
    senescence_lead   = Senescence_L1 - Senescence_L3,   # L1 − L3
    senescence_lead12 = Senescence_L1 - Senescence_L2,
    # Greenup: + means acoustic lags EVI (metabolic activation after structural green-up)
    spring_lag_L3     = Greenup_L3    - Greenup_L1,
    spring_lag_L2     = Greenup_L2    - Greenup_L1,
    # Maturity offset
    maturity_offset_L2 = Maturity_L2  - Maturity_L1,
    maturity_offset_L3 = Maturity_L3  - Maturity_L1,
    # Dormancy offset
    dormancy_offset_L2 = Dormancy_L2  - Dormancy_L1,
    dormancy_offset_L3 = Dormancy_L3  - Dormancy_L1,
    # Raw DOY for context
    Senescence_L1, Senescence_L2, Senescence_L3,
    Greenup_L1, Greenup_L2, Greenup_L3
  )

cat("Phenological divergence metrics:\n")
# print(div %>% select(site, senescence_lead, spring_lag_L3,
#                      maturity_offset_L2, dormancy_offset_L2) %>%
#       mutate(across(where(is.numeric), ~round(., 1))), n = 20)

write.csv(div, file.path(OUT_DIR, "pheno_divergence.csv"), row.names = FALSE)

# ══════════════════════════════════════════════════════════════════════════════
# C. CLIMATE × DIVERGENCE CORRELATIONS
# ══════════════════════════════════════════════════════════════════════════════
cat("\n══ C. CORRELATIONS ══\n")

# Join climate + divergence (exclude JP-Yms L3 NAs from senescence_lead)
cd <- clim %>%
  left_join(div, by = "site") %>%
  left_join(m1 %>% select(site, gpp_annual, nee_annual, cue_proxy), by = "site") %>%
  left_join(read.csv(file.path(OUT_DIR, "mean_sensitivity.csv"),
                     stringsAsFactors = FALSE) %>%
              select(site, gpp_reco_annual = ms_gpr), by = "site")

clim_vars <- c("T_annual","T_seasonality","GS_length","VPD_summer",
               "frost_free_days","P_annual","T_night_mean","DTR","last_spring_frost")
div_vars  <- c("senescence_lead","senescence_lead12","spring_lag_L3","spring_lag_L2",
               "maturity_offset_L2","maturity_offset_L3",
               "dormancy_offset_L2","dormancy_offset_L3")

cor_mat <- do.call(rbind, lapply(div_vars, function(dv) {
  do.call(rbind, lapply(clim_vars, function(cv) {
    sub <- cd[!is.na(cd[[dv]]) & !is.na(cd[[cv]]), ]
    if (nrow(sub) < 5) return(NULL)
    ct <- cor.test(sub[[cv]], sub[[dv]], method = "pearson")
    data.frame(divergence_metric = dv, climate_var = cv,
               r = round(ct$estimate, 3), p = round(ct$p.value, 4),
               n = nrow(sub), stringsAsFactors = FALSE)
  }))
}))
cor_mat$signif <- ifelse(cor_mat$p < 0.001, "***",
                  ifelse(cor_mat$p < 0.01,  "**",
                  ifelse(cor_mat$p < 0.05,  "*",
                  ifelse(cor_mat$p < 0.10,  ".", "ns"))))

cat("Strongest correlations (|r| ≥ 0.45):\n")
print(cor_mat[abs(cor_mat$r) >= 0.45, ] %>%
      arrange(desc(abs(r))), row.names = FALSE)

write.csv(cor_mat, file.path(OUT_DIR, "climate_pheno_cors.csv"), row.names = FALSE)

# ── Fig C1: Senescence lead scatter grid ──────────────────────────────────────
key_clim_sl <- c("VPD_summer","T_seasonality","frost_free_days","T_annual")
key_labs_sl <- c("VPD_summer"="VPD estivo (hPa)","T_seasonality"="Stagionalità T (°C sd)",
                 "frost_free_days"="Giorni senza gelo","T_annual"="T media annua (°C)")

p_sl <- do.call(patchwork::wrap_plots, lapply(key_clim_sl, function(cv) {
  sub <- cd[!is.na(cd$senescence_lead) & !is.na(cd[[cv]]), ]
  ct  <- cor.test(sub[[cv]], sub$senescence_lead)
  r_lab <- sprintf("r=%.2f %s", ct$estimate,
                   ifelse(ct$p.value<0.05,"*","ns"))
  ggplot(sub, aes_string(x = cv, y = "senescence_lead")) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey60") +
    geom_smooth(method = "lm", se = TRUE, colour = "#e63946", fill = "#e6394630",
                linewidth = 0.8) +
    geom_point(aes(colour = site), size = 3.5, alpha = 0.85) +
    geom_text_repel(aes(label = site, colour = site), size = 2.5,
                    box.padding = 0.35, max.overlaps = 12, show.legend = FALSE) +
    scale_colour_manual(values = SITE_COL, guide = "none") +
    annotate("text", x = Inf, y = Inf, label = r_lab,
             hjust = 1.1, vjust = 1.5, size = 3.5, colour = "grey30") +
    labs(x = key_labs_sl[cv], y = "Senescence lead L1−L3 (days)",
         subtitle = "Positive = acoustic senescence earlier than EVI") +
    theme_minimal(base_size = 10) +
    theme(panel.grid.minor = element_blank())
})) +
  plot_annotation(
    title    = "Climate drivers of acoustic metabolic senescence lead",
    subtitle = "Senescence_L1 − Senescence_L3 (n=15, JP-Yms L3=NA excluded)",
    theme    = theme(plot.title = element_text(size = 13, face = "bold")))

ggsave(file.path(OUT_DIR, "climate_senescence_lead.png"), p_sl,
       width = 12, height = 8, dpi = 250, bg = "white")

# ── Fig C2: Spring lag scatter grid ──────────────────────────────────────────
key_clim_sg <- c("last_spring_frost","T_annual","T_seasonality","VPD_summer")
key_labs_sg <- c("last_spring_frost"="Ultima gelata primaverile (DOY)",
                 "T_annual"="T media annua (°C)",
                 "T_seasonality"="Stagionalità T (°C sd)",
                 "VPD_summer"="VPD estivo (hPa)")

p_sg <- do.call(patchwork::wrap_plots, lapply(key_clim_sg, function(cv) {
  sub <- cd[!is.na(cd$spring_lag_L3) & !is.na(cd[[cv]]), ]
  ct  <- cor.test(sub[[cv]], sub$spring_lag_L3)
  r_lab <- sprintf("r=%.2f %s", ct$estimate,
                   ifelse(ct$p.value<0.05,"*","ns"))
  ggplot(sub, aes_string(x = cv, y = "spring_lag_L3")) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey60") +
    geom_smooth(method = "lm", se = TRUE, colour = "#2a9d8f", fill = "#2a9d8f30",
                linewidth = 0.8) +
    geom_point(aes(colour = site), size = 3.5, alpha = 0.85) +
    geom_text_repel(aes(label = site, colour = site), size = 2.5,
                    box.padding = 0.35, max.overlaps = 12, show.legend = FALSE) +
    scale_colour_manual(values = SITE_COL, guide = "none") +
    annotate("text", x = Inf, y = Inf, label = r_lab,
             hjust = 1.1, vjust = 1.5, size = 3.5, colour = "grey30") +
    labs(x = key_labs_sg[cv], y = "Spring lag L3−L1 (days)",
         subtitle = "Positive = acoustic green-up later than EVI") +
    theme_minimal(base_size = 10) +
    theme(panel.grid.minor = element_blank())
})) +
  plot_annotation(
    title    = "Climate drivers of acoustic spring lag",
    subtitle = "Greenup_L3 − Greenup_L1",
    theme    = theme(plot.title = element_text(size = 13, face = "bold")))

ggsave(file.path(OUT_DIR, "climate_spring_lag.png"), p_sg,
       width = 12, height = 8, dpi = 250, bg = "white")

# ══════════════════════════════════════════════════════════════════════════════
# D. CLIMATE PCA + PHENOLOGICAL OVERLAY
# ══════════════════════════════════════════════════════════════════════════════
cat("\n══ D. CLIMATE PCA ══\n")

clim_pca_vars <- c("T_annual","T_seasonality","VPD_summer",
                   "frost_free_days","P_annual","T_night_mean")
mat_c <- cd[, clim_pca_vars]
rownames(mat_c) <- cd$site
mat_c <- mat_c[complete.cases(mat_c), ]

pca_c  <- prcomp(mat_c, scale. = TRUE, center = TRUE)
vc     <- summary(pca_c)$importance[2, ] * 100
sc_c   <- as.data.frame(pca_c$x[, 1:2])
sc_c$site <- rownames(sc_c)

# Join divergence metrics
sc_c <- sc_c %>%
  left_join(cd %>% select(site, senescence_lead, spring_lag_L3,
                           VPD_summer, T_annual, T_seasonality), by = "site")

cat(sprintf("Climate PCA — PC1=%.1f%%  PC2=%.1f%%\n", vc[1], vc[2]))

rot_c        <- as.data.frame(pca_c$rotation[, 1:2])
rot_c$var    <- rownames(rot_c)
rot_c$mag    <- sqrt(rot_c$PC1^2 + rot_c$PC2^2)
sf_c         <- max(abs(sc_c[, c("PC1","PC2")])) / max(rot_c$mag) * 0.55
rot_c$PC1s   <- rot_c$PC1 * sf_c
rot_c$PC2s   <- rot_c$PC2 * sf_c

var_labs <- c(T_annual="T ann.", T_seasonality="T seas.", VPD_summer="VPD",
              frost_free_days="Frost-free", P_annual="Precip.",
              T_night_mean="T notte")

p_cpca <- ggplot(sc_c, aes(x = PC1, y = PC2)) +
  # arrows
  geom_segment(data = rot_c, aes(x=0,y=0,xend=PC1s,yend=PC2s),
               arrow = arrow(length=unit(0.18,"cm"),type="closed"),
               colour="grey35", linewidth=0.7) +
  geom_text_repel(data = rot_c, aes(x=PC1s, y=PC2s,
                                     label=var_labs[var]),
                  colour="grey20", size=3.0, fontface="italic",
                  box.padding=0.45, max.overlaps=20) +
  # points coloured by senescence lead
  geom_point(aes(fill = senescence_lead), shape=21, size=4.5,
             colour="grey20", stroke=0.4, alpha=0.90) +
  scale_fill_gradient2(low="#2a9d8f", mid="#f4f1de", high="#e76f51",
                       midpoint=0, na.value="grey70",
                       name="Senescence\nlead L1−L3 (d)") +
  geom_text_repel(aes(label=site), size=2.8, colour="grey30",
                  box.padding=0.35, max.overlaps=20) +
  labs(title    = "Climate PCA — phenological divergence overlay",
       subtitle = sprintf("PC1=%.1f%%  PC2=%.1f%%  |  fill = acoustic senescence lead (days)",
                          vc[1], vc[2]),
       x = sprintf("PC1 (%.1f%%)", vc[1]),
       y = sprintf("PC2 (%.1f%%)", vc[2])) +
  theme_minimal(base_size=11) +
  theme(panel.grid.minor=element_blank(), legend.position="right")

ggsave(file.path(OUT_DIR, "climate_pca_biplot.png"), p_cpca,
       width=9, height=7, dpi=250, bg="white")

# Same PCA, spring lag overlay — rebuild standalone to avoid %+% scoping issues
p_cpca2 <- ggplot(sc_c, aes(x = PC1, y = PC2)) +
  geom_segment(data = rot_c, aes(x=0,y=0,xend=PC1s,yend=PC2s),
               arrow = arrow(length=unit(0.18,"cm"),type="closed"),
               colour="grey35", linewidth=0.7) +
  geom_text_repel(data = rot_c, aes(x=PC1s, y=PC2s,
                                     label=var_labs[var]),
                  colour="grey20", size=3.0, fontface="italic",
                  box.padding=0.45, max.overlaps=20) +
  geom_point(aes(fill = spring_lag_L3), shape=21, size=4.5,
             colour="grey20", stroke=0.4, alpha=0.90) +
  scale_fill_gradient2(low="#e63946", mid="#f4f1de", high="#2a9d8f",
                       midpoint=15, na.value="grey70",
                       name="Spring lag\nL3−L1 (d)") +
  geom_text_repel(aes(label=site), size=2.8, colour="grey30",
                  box.padding=0.35, max.overlaps=20) +
  labs(title    = "Climate PCA — phenological divergence overlay",
       subtitle = sprintf("PC1=%.1f%%  PC2=%.1f%%  |  fill = acoustic spring lag (days)",
                          vc[1], vc[2]),
       x = sprintf("PC1 (%.1f%%)", vc[1]),
       y = sprintf("PC2 (%.1f%%)", vc[2])) +
  theme_minimal(base_size=11) +
  theme(panel.grid.minor=element_blank(), legend.position="right")

ggsave(file.path(OUT_DIR, "climate_pca_springlag.png"), p_cpca2,
       width=9, height=7, dpi=250, bg="white")

write.csv(
  sc_c %>% left_join(cd %>% select(site, all_of(clim_pca_vars)), by="site"),
  file.path(OUT_DIR, "climate_pca_scores.csv"), row.names=FALSE)

# ══════════════════════════════════════════════════════════════════════════════
# E. INTRA-ANNUAL TEMPERATURE × GPR ACOUSTIC SIGNAL (per ring, per site)
# ══════════════════════════════════════════════════════════════════════════════
cat("\n══ E. INTRA-ANNUAL T × GPR ══\n")

# Daily T already in `daily`; join with per-ring metrics via doy_approx
prm2 <- prm %>%
  rename(doy = doy_approx) %>%
  select(site, ring, doy, gpp_reco)

# Match each ring to the mean T of its doy window (±3 days)
ring_T <- prm2 %>%
  rowwise() %>%
  mutate(
    T_ring  = mean(daily$T_mean[daily$ID == site &
                                 daily$doy >= doy - 3 &
                                 daily$doy <= doy + 3], na.rm = TRUE),
    VPD_ring = mean(daily$VPD[daily$ID == site &
                                daily$doy >= doy - 3 &
                                daily$doy <= doy + 3], na.rm = TRUE)
  ) %>%
  ungroup() %>%
  mutate(log2_gpr = log2(pmax(gpp_reco, 0.01)))

cat(sprintf("Ring-T pairs: %d complete\n",
            sum(complete.cases(ring_T[, c("T_ring","log2_gpr")]))))

# Per-site T–GPR correlation
site_cors <- ring_T %>%
  filter(!is.na(T_ring), !is.na(log2_gpr)) %>%
  group_by(site) %>%
  summarise(r_T_GPR   = cor(T_ring, log2_gpr, use="complete.obs"),
            r_VPD_GPR = cor(VPD_ring, log2_gpr, use="complete.obs"),
            n = n(),
            .groups = "drop")

cat("\nPer-site r(T, log2 GPR):\n")
print(site_cors %>% mutate(across(where(is.numeric), ~round(.,3))), n=20)

write.csv(ring_T,    file.path(OUT_DIR, "intraannual_T_GPR.csv"), row.names=FALSE)
write.csv(site_cors, file.path(OUT_DIR, "intraannual_cors.csv"),  row.names=FALSE)

# ── Fig E1: intra-annual T vs log2(GPR) per site ─────────────────────────────
p_intra <- ggplot(ring_T %>% filter(!is.na(T_ring)),
                  aes(x = T_ring, y = log2_gpr)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey60", linewidth = 0.4) +
  geom_point(aes(colour = doy), size = 1.4, alpha = 0.65) +
  geom_smooth(method = "loess", span = 0.6, se = TRUE,
              colour = "#e63946", fill = "#e6394620", linewidth = 0.8) +
  scale_colour_viridis_c(option = "plasma", name = "DOY") +
  facet_wrap(~site, ncol = 4, scales = "free_x") +
  labs(title    = "Intra-annual temperature × acoustic GPR signal",
       subtitle = "Each point = one ring (~6 days)  |  log₂(GPP/RECO) vs mean T of period",
       x = "Temperature (°C)", y = "log₂(GPP/RECO acoustic)") +
  theme_minimal(base_size = 9) +
  theme(panel.grid.minor = element_blank(),
        strip.text = element_text(face="bold", size=8))

ggsave(file.path(OUT_DIR, "intraannual_T_GPR.png"), p_intra,
       width = 14, height = 12, dpi = 250, bg = "white")

# ── Fig E2: r(T,GPR) per site ranked ─────────────────────────────────────────
p_cors <- site_cors %>%
  left_join(clim %>% select(site, T_annual, VPD_summer, T_seasonality), by = "site") %>%
  arrange(r_T_GPR) %>%
  mutate(site = factor(site, levels = site)) %>%
  pivot_longer(c(r_T_GPR, r_VPD_GPR), names_to="driver", values_to="r") %>%
  mutate(driver = recode(driver,
    r_T_GPR   = "Temperature",
    r_VPD_GPR = "VPD")) %>%
  ggplot(aes(x = r, y = site, fill = driver)) +
  geom_col(position = "dodge", alpha = 0.85, width = 0.65) +
  geom_vline(xintercept = 0, linewidth = 0.4) +
  scale_fill_manual(values = c(Temperature="#e76f51", VPD="#457b9d"), name=NULL) +
  labs(title    = "Intra-annual coupling: T/VPD × acoustic GPR signal",
       subtitle = "r = Pearson correlation across 60 rings per site",
       x = "Pearson r", y = NULL) +
  theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank(), legend.position = "top")

ggsave(file.path(OUT_DIR, "intraannual_cors.png"), p_cors,
       width = 7, height = 7, dpi = 250, bg = "white")

# ══════════════════════════════════════════════════════════════════════════════
# F. NIGHTTIME T × ACOUSTIC CUE (annual, cross-site)
# ══════════════════════════════════════════════════════════════════════════════
cat("\n══ F. NIGHTTIME T × ACOUSTIC CUE ══\n")

flux_clim <- cd %>%
  select(site, T_night_mean, T_day_mean, DTR,
         VPD_summer, T_annual, T_seasonality,
         gpp_annual, nee_annual, cue_proxy, gpp_reco_annual) %>%
  filter(!is.na(gpp_reco_annual))

# Key correlations
cue_vars <- c("T_night_mean","T_day_mean","DTR","VPD_summer","T_annual","T_seasonality")
cue_cors <- do.call(rbind, lapply(cue_vars, function(v) {
  ct <- cor.test(flux_clim[[v]], flux_clim$gpp_reco_annual, method="pearson")
  ct2 <- cor.test(flux_clim[[v]], flux_clim$cue_proxy, method="pearson")
  data.frame(climate_var = v,
             r_acoustic_CUE = round(ct$estimate, 3),  p_acoustic = round(ct$p.value, 4),
             r_flux_CUE     = round(ct2$estimate, 3), p_flux     = round(ct2$p.value, 4))
}))
cat("Climate × CUE correlations:\n")
print(cue_cors, row.names=FALSE)

p_tnight <- ggplot(flux_clim, aes(x = T_night_mean, y = gpp_reco_annual)) +
  geom_smooth(method="lm", se=TRUE, colour="#e63946", fill="#e6394625", linewidth=0.9) +
  geom_point(aes(colour=site, size=abs(nee_annual)), alpha=0.85) +
  geom_text_repel(aes(label=site, colour=site), size=2.8,
                  box.padding=0.35, max.overlaps=16, show.legend=FALSE) +
  scale_colour_manual(values=SITE_COL, guide="none") +
  scale_size_continuous(name="|NEE| annual", range=c(2,6)) +
  {
    ct <- cor.test(flux_clim$T_night_mean, flux_clim$gpp_reco_annual)
    annotate("text", x=Inf, y=Inf,
             label=sprintf("r=%.2f  p=%.3f", ct$estimate, ct$p.value),
             hjust=1.1, vjust=1.5, size=3.8, colour="grey30")
  } +
  labs(title    = "Nighttime temperature × acoustic CUE index",
       subtitle = "T_night = mean night T (20–6h)  |  acoustic CUE = ms_gpr (mean GPP/RECO ratio)",
       x = "Mean annual nighttime temperature (°C)",
       y = "Acoustic CUE (mean GPP/RECO per ring)") +
  theme_minimal(base_size=11) +
  theme(panel.grid.minor=element_blank())

ggsave(file.path(OUT_DIR, "nightT_acousticCUE.png"), p_tnight,
       width=8, height=6, dpi=250, bg="white")

# ══════════════════════════════════════════════════════════════════════════════
# SUMMARY
# ══════════════════════════════════════════════════════════════════════════════
cat("\n══ OUTPUTS SAVED ══\n")
cat("  climate_site.csv            — 16 sites × climate indices\n")
cat("  pheno_divergence.csv        — senescence lead / spring lag per site\n")
cat("  climate_pheno_cors.csv      — correlation matrix\n")
cat("  climate_pca_scores.csv      — climate PCA coordinates\n")
cat("  intraannual_T_GPR.csv       — 960 ring × T pairs\n")
cat("  intraannual_cors.csv        — per-site r(T/VPD, GPR)\n")
cat("  climate_senescence_lead.png\n")
cat("  climate_spring_lag.png\n")
cat("  climate_pca_biplot.png\n")
cat("  climate_pca_springlag.png\n")
cat("  intraannual_T_GPR.png\n")
cat("  intraannual_cors.png\n")
cat("  nightT_acousticCUE.png\n")
cat("\n══ SCRIPT 06 COMPLETE ══\n")
