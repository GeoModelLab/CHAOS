#Figure 1

rm(list=ls())

library(tuneR); library(seewave); library(dplyr); library(tidyr)
library(ggplot2); library(patchwork); library(here); library(ggrepel)

OUT_DIR <- here("output"); SECONDS <- 60L; DAYS_SECOND <- 365/SECONDS
norm01   <- function(x){ r<-range(x,na.rm=TRUE); if(diff(r)<1e-9) return(x*0); (x-r[1])/diff(r) }
pal_band  <- c(EVI="forestgreen", GPP="tomato", RECO="slateblue", NEE="brown3")
pal_phase <- c(Dormancy="blue", `Growth`="green", Greendown="red", Decline="gold2")

pr <- read.csv(here("output","per_second_metrics.csv"))
dd <- read.csv(here("output","daily_data.csv"))
cl <- read.csv(here("output","standard_metrics.csv"))
dd <- dd |> mutate(second = pmin(SECONDS, floor((doy-1)/DAYS_SECOND)+1))

# ── shared per-ring dataset (built once) ─────────────────────────────────────
flux_ring <- dd |> group_by(site,second) |>
  summarise(GPP_orig=mean(GPP,na.rm=TRUE), RECO_orig=mean(RECO,na.rm=TRUE),
            EVI_orig=mean(EVImean,na.rm=TRUE), NEE_orig=mean(NEE,na.rm=TRUE), .groups="drop")

comp <- pr |> select(site,second,e_gpp,e_reco,e_evi,e_nee) |>
  mutate(e_gpp_reco_diff = e_reco-e_gpp) |>
  left_join(flux_ring, by=c("site","second")) |>
  left_join(cl |> select(site,SGS,MAT,SEN,EGS), by="site") |>
  mutate(doy_ring=(second-.5)*DAYS_SECOND,
         phase=case_when(doy_ring<SGS|doy_ring>EGS~"Dormancy", doy_ring>=SGS&doy_ring<MAT~"Growth",
                         doy_ring>=MAT&doy_ring<SEN~"Greendown", doy_ring>=SEN&doy_ring<=EGS~"Decline", 
                         TRUE~NA_character_),
         phase=factor(phase, levels=c("Dormancy","Growth","Greendown","Decline"))) |>
  group_by(site) |>
  mutate(EVI_ac=norm01(e_evi),  EVI_or=norm01(EVI_orig),
         GPP_ac=norm01(e_gpp),  GPP_or=norm01(GPP_orig),
         RECO_ac=norm01(e_reco),RECO_or=norm01(RECO_orig),
         NEE_ac=norm01(e_gpp_reco_diff), NEE_or=norm01(NEE_orig)) |>
  ungroup()

# ══════════════════════════════════════════════════════════════════════════════
# FIGURE 1 — Panel A (annual, per-site) + Panel B (per-ring, by phase)
# ══════════════════════════════════════════════════════════════════════════════
cat("══ FIGURE 1 ══\n")

# -- Panel A: annual totals per site --
flux_annual <- dd |> group_by(site) |>
  summarise(GPP_orig=sum(GPP,na.rm=TRUE), RECO_orig=sum(RECO,na.rm=TRUE),
            EVI_orig=sum(EVImean,na.rm=TRUE), NEE_orig=sum(NEE,na.rm=TRUE), .groups="drop")
site_energy <- pr |> mutate(e_gpp_reco_diff=e_reco-e_gpp) |> group_by(site) |>
  summarise(GPP_ac=sum(e_gpp,na.rm=TRUE), RECO_ac=sum(e_reco,na.rm=TRUE),
            EVI_ac=sum(e_evi,na.rm=TRUE), NEE_ac=sum(e_gpp_reco_diff,na.rm=TRUE), .groups="drop") |>
  left_join(flux_annual, by="site")

siteA <- bind_rows(
  site_energy |> transmute(site,band="EVI", ac=norm01(EVI_ac), or=norm01(EVI_orig)),
  site_energy |> transmute(site,band="GPP", ac=norm01(GPP_ac), or=norm01(GPP_orig)),
  site_energy |> transmute(site,band="RECO",ac=norm01(RECO_ac),or=norm01(RECO_orig)),
  site_energy |> transmute(site,band="NEE", ac=norm01(NEE_ac),or=norm01(NEE_orig))) |>
  mutate(band=factor(band, levels=c("EVI","GPP","RECO","NEE")))

r_A <- siteA |> group_by(band) |> 
  summarise(r=cor(ac,or,use="complete.obs"),.groups="drop") |>
  mutate(label=sprintf("Pearson r = %.2f", r))
cat("Panel A (annual, per-site) r:\n"); print(as.data.frame(r_A |>
                                                              select(band,r) |> 
                                                              mutate(r=round(r,3))), 
                                              row.names=FALSE)

flux_names <- list(
  'NEE'="Net Ecosystem Exchange (NEE)",
  'GPP'="Gross Primary Production (GPP)",
  'RECO'="Ecosystem Respiration (RECO)",
  'EVI'="Enhanced Vegetation Index (EVI)"
)


panelA <- ggplot(siteA, aes(or, ac)) +
  geom_abline(slope=1, intercept=0, linetype="22", colour="grey55", size=.2) +
  # MODIFICA: Il colore ora segue la variabile numerica 'or' (dal minore al maggiore)
  geom_point(aes(colour=or), size=2, show.legend = TRUE) + 
  geom_text_repel(aes(label=site), size=3, colour="black",
                  max.overlaps=Inf, segment.size=.2, min.segment.length=0,
                  seed=1) +
  geom_smooth(method="lm", se=FALSE, colour="grey20", linewidth=.2) +
  geom_text(data=r_A, aes(x=-Inf, y=Inf, label=label), inherit.aes=FALSE,
            hjust=-0.02, vjust=1.4, size=4) +
  # MODIFICA: Scala continua da chiaro (basso) a scuro (alto) usando la palette 'viridis'
  # (Puoi usare direction = -1 se vuoi invertire: scuro al minimo, chiaro al massimo)
  scale_colour_viridis_c(option = "turbo", name = "Value", direction = -1) +
  facet_wrap(~band, nrow=2, scales="free", labeller = as_labeller(unlist(flux_names))) +
  ylim(0, 1) +
  labs(x="Normalised original flux", y="Normalised sonified signal") +
  theme_classic(base_size=12) +
  theme(panel.grid.minor=element_blank(),
        strip.text = element_text(size=12.5),
        legend.position = "none", 
        legend.text = element_text(size=11),
        legend.title = element_text(size=12))

# -- Panel B: per-ring, ALL points, coloured by phase --
siteB <- bind_rows(
  comp |> transmute(site,second,phase,band="EVI", ac=EVI_ac, or=EVI_or),
  comp |> transmute(site,second,phase,band="GPP", ac=GPP_ac, or=GPP_or),
  comp |> transmute(site,second,phase,band="RECO",ac=RECO_ac,or=RECO_or),
  comp |> transmute(site,second,phase,band="NEE", ac=NEE_ac, or=NEE_or)) |>
  filter(!is.na(phase)) |> mutate(band=factor(band, levels=c("EVI","GPP","RECO","NEE")))

r_B <- siteB |> group_by(band) |> summarise(r=cor(ac,or,use="complete.obs"),.groups="drop") |>
  mutate(label=sprintf("Pearson r = %.2f", r))
cat("\nPanel B (per-ring, all points) r:\n"); print(as.data.frame(r_B |> 
                                                                    select(band,r) |> 
                                                                    mutate(r=round(r,3))), row.names=FALSE)

panelB <- ggplot(siteB, aes(or, ac, colour=phase)) +
  geom_point(alpha=1, size=.7) +
  geom_text(data=r_B, aes(x=-Inf,y=Inf,label=label), inherit.aes=FALSE,
            hjust=-0.02, vjust=1.4, size=4) +
  scale_colour_manual(values=pal_phase, name="Phenophase") +
  facet_wrap(~band, nrow=1, scales="free") +
  labs(x="Normalised original flux", y="Normalised sonified signal") +
  theme_classic(base_size=12) + 
  theme(panel.grid.minor=element_blank(), 
        legend.position="top",
        legend.text = element_text(size=12.5),
        legend.title = element_text(size=12.5),
        strip.text = element_text(size=12.5))+
  guides(colour = guide_legend(override.aes = list(size = 3)))

fig1 <- panelA / panelB + 
  plot_layout(heights=c(1.2, .5)) +
  # MODIFICA: Aggiunge automaticamente i tag "A" e "B" ai pannelli
  plot_annotation(tag_levels = 'A') & 
  theme(plot.tag = element_text(size = 17)) # Stile dei tag (Grassetto e grandi)
fig1
ggsave(file.path(OUT_DIR,"Figure_1.png"), fig1, width=8.5, height=8, dpi=250, bg="white")
cat("\n✓ Figure_1.png\n\n")
