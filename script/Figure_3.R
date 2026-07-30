#Figure 3

rm(list=ls())

library(dplyr); library(tidyr); library(ggplot2); library(patchwork); library(here)
OUT_DIR <- here("output")

cl  <- read.csv(here("output","standard_metrics.csv"))
ac  <- read.csv(here("output","sonified_metrics.csv"))
fc1 <- read.csv(here("output","standard_fitted_curves.csv")) |> filter(method=="Klos")
fc2 <- read.csv(here("output","sonified_fitted_curves.csv")) |> filter(method=="Klos")

pal <- c(EVI="forestgreen", GPP="tomato", RECO="slateblue", NEE="brown3", ACO="gold3")

# month-start DOYs and abbreviated labels, used to show calendar months on
# the x-axis instead of raw day-of-year numbers (no specific calendar year
# applies here, since this is a multi-year climatological composite)
month_starts <- c(1,32,60,91,121,152,182,213,244,274,305,335)
month_labels <- c("Jan","Feb","Mar","Apr","May","Jun","Jul","Aug","Sep","Oct","Nov","Dec")
month_labels_short <- c("Jan","","Mar","","May","","Jul","","Sep","","Nov","")

ac <- ac |> mutate(SGS_ACO=SGS_L2, MAT_ACO=MAT_L2, SEN_ACO=SEN_L2, EGS_ACO=EGS_L2)
fc_rms <- fc2 |> filter(driver=="RMS") |> mutate(doy_true=doy)
fc_rms_band <- fc_rms |> group_by(doy_true) |>
  summarise(mu=median(fitted,na.rm=TRUE), lo=quantile(fitted,.25,na.rm=TRUE),
            hi=quantile(fitted,.75,na.rm=TRUE), .groups="drop")

# ══════════════════════════════════════════════════════════════════════════════
# PANEL A — classical phenology (EVI/GPP/RECO/NEE)
# ══════════════════════════════════════════════════════════════════════════════
fc1_band <- fc1 |> group_by(driver, doy) |>
  summarise(mu=median(fitted,na.rm=TRUE), lo=quantile(fitted,.25,na.rm=TRUE),
            hi=quantile(fitted,.75,na.rm=TRUE), .groups="drop")

pheno_rect_A <- cl |>
  pivot_longer(SGS:EGSnee, names_to="metric", values_to="value") |>
  mutate(driver=case_when(grepl("gpp",metric)~"GPP", grepl("reco",metric)~"RECO",
                          grepl("nee",metric)~"NEE", TRUE~"EVI"),
         phase=case_when(grepl("^MAT",metric)~"MAT", grepl("^SEN",metric)~"SEN",
                         grepl("^EGS",metric)~"EGS", TRUE~"SGS")) |>
  group_by(driver, phase) |>
  summarise(mu=median(value,na.rm=TRUE), lo=quantile(value,.25,na.rm=TRUE),
            hi=quantile(value,.75,na.rm=TRUE), .groups="drop") |>
  mutate(driver=factor(driver, levels=c("EVI","GPP","RECO","NEE")))

panelA <- ggplot() +
  geom_rect(data=pheno_rect_A, aes(xmin=lo,xmax=hi,ymin=-Inf,ymax=Inf,fill=driver), alpha=.2, show.legend=FALSE) +
  geom_vline(data=pheno_rect_A, aes(xintercept=mu, linetype=factor(phase,levels=c("SGS","MAT","SEN","EGS"))),
             linewidth=.5) +
  geom_ribbon(data=fc1_band, aes(x=doy,ymin=lo,ymax=hi,fill=driver), alpha=.20, show.legend=FALSE) +
  geom_line(data=fc1_band, aes(doy,mu,colour=driver), linewidth=.8, show.legend=FALSE) +
  scale_colour_manual(values=pal, guide="none") +
  scale_fill_manual(values=pal, guide="none") +
  scale_x_continuous(breaks=month_starts, labels=month_labels_short) +
  scale_linetype_manual(values=c(SGS=1,MAT=2,SEN=3,EGS=4), name="") +
  facet_wrap(~driver, ncol=1) +
  labs(title="A", x="", y="Normalised value") +
  theme_classic(base_size=13) +
  theme(panel.grid.minor=element_blank(), legend.position="top",
        plot.title=element_text(size=17),
        strip.text = element_text(size=13),
        legend.text = element_text(size=12.5),
        axis.text = element_text(size=11.5),
        axis.title= element_text(size=13))
panelA
#══════════════════════════════════════════════════════════════════════════════
# PANEL B — acoustic (ACO) RMS fit with ACO phenophase lines + classical
# phenophases as points on the RMS curve
# ══════════════════════════════════════════════════════════════════════════════
classical_on_rms <- cl |>
  select(site, SGS, MAT, SEN, EGS, SGSgpp, MATgpp, SENgpp, EGSgpp,
         SGSreco, MATreco, SENreco, EGSreco, SGSnee, MATnee, SENnee, EGSnee) |>
  pivot_longer(-site, names_to="metric", values_to="doy_true") |>
  mutate(driver=case_when(grepl("gpp",metric)~"GPP", grepl("reco",metric)~"RECO",
                          grepl("nee",metric)~"NEE", TRUE~"EVI"),
         phase=case_when(grepl("^MAT",metric)~"MAT", grepl("^SEN",metric)~"SEN",
                         grepl("^EGS",metric)~"EGS", TRUE~"SGS"),
         phase=factor(phase, levels=c("SGS","MAT","SEN","EGS"))) |>
  filter(is.finite(doy_true)) |>
  group_by(driver, phase) |>
  summarise(doy_true=median(doy_true, na.rm=TRUE), .groups="drop") |>
  rowwise() |>
  mutate(rms_at_doy = approx(fc_rms_band$doy_true, fc_rms_band$mu, xout=doy_true, rule=2)$y) |>
  ungroup()

pheno_rect_B <- ac |>
  select(SGS_ACO, MAT_ACO, SEN_ACO, EGS_ACO) |>
  pivot_longer(everything(), names_to="metric", values_to="value") |>
  mutate(phase=gsub("_ACO","",metric)) |>
  group_by(phase) |>
  summarise(mu=median(value,na.rm=TRUE), lo=quantile(value,.25,na.rm=TRUE),
            hi=quantile(value,.75,na.rm=TRUE), .groups="drop")

panelB <- ggplot() +
  geom_rect(data=pheno_rect_B, aes(xmin=lo,xmax=hi,ymin=-Inf,ymax=Inf), fill='grey77', alpha=.1) +
  geom_vline(data=pheno_rect_B, aes(xintercept=mu, linetype=factor(phase,levels=c("SGS","MAT","SEN","EGS"))),
             linewidth=.4, colour='grey77') +
  geom_text(data=pheno_rect_B, aes(x=mu, y=0.99, label=phase), colour='black',
            size=5, vjust=0) +
  geom_ribbon(data=fc_rms_band, aes(x=doy_true,ymin=lo,ymax=hi), fill='grey15', alpha=.20) +
  geom_point(data=classical_on_rms, aes(doy_true, rms_at_doy, colour=driver, shape=phase, size=phase),
             stroke=.8) +
  geom_line(data=fc_rms_band, aes(doy_true,mu), colour='black', linewidth=.3) +
  scale_colour_manual(values=pal[c("EVI","GPP","RECO","NEE")],name=NULL,
                      guide=guide_legend(override.aes=list(shape=15, size=5))) +
  scale_shape_manual(values=c(SGS=16,MAT=17,SEN=15,EGS=18), name="") +
  scale_size_manual(values=c(SGS=3.5, MAT=3.5, SEN=3.5, EGS=5), name="") +
  scale_x_continuous(breaks=month_starts, labels=month_labels) +
  scale_y_continuous(limits = c(0, 1),breaks=seq(0,1,.25))+
  scale_linetype_manual(values=c(SGS=1,MAT=2,SEN=3,EGS=4), guide="none") +
  coord_cartesian(ylim=c(0,1.08), clip="off") +
  labs(title="B", x="", y="Normalised Acoustic Root Mean Square") +
  theme_classic(base_size=12) +
  theme(panel.grid.minor=element_blank(),
        legend.position="top",
        plot.title=element_text(size=17, margin=margin(b=8)),
        legend.box.margin=margin(t=4),
        legend.text = element_text(size=13.5),
        axis.text.x = element_text(size=12.5),
        axis.text.y = element_text(size=11),
        axis.title.y= element_text(size=12.5))


panelB
# ══════════════════════════════════════════════════════════════════════════════
# PANEL C — departure boxplot: ACO minus each classical driver, per phenophase
# Statistical test: sign test (binomial, consistent with the structure-
# function shift test used elsewhere in the paper) on the direction of the
# departure, per phase x driver cell (n=15 sites), FDR-corrected across the
# 16 simultaneous tests (Benjamini-Hochberg).
# ══════════════════════════════════════════════════════════════════════════════
shift_long <- cl |> left_join(ac |> select(site, SGS_ACO, MAT_ACO, SEN_ACO, EGS_ACO), by="site") |>
  transmute(site,
            SGS_EVI=SGS_ACO-SGS,   MAT_EVI=MAT_ACO-MAT,   SEN_EVI=SEN_ACO-SEN,   EGS_EVI=EGS_ACO-EGS,
            SGS_GPP=SGS_ACO-SGSgpp, MAT_GPP=MAT_ACO-MATgpp, SEN_GPP=SEN_ACO-SENgpp, EGS_GPP=EGS_ACO-EGSgpp,
            SGS_RECO=SGS_ACO-SGSreco, MAT_RECO=MAT_ACO-MATreco, SEN_RECO=SEN_ACO-SENreco, EGS_RECO=EGS_ACO-EGSreco,
            SGS_NEE=SGS_ACO-SGSnee, MAT_NEE=MAT_ACO-MATnee, SEN_NEE=SEN_ACO-SENnee, EGS_NEE=EGS_ACO-EGSnee) |>
  pivot_longer(-site, names_to="metric", values_to="shift_days") |>
  separate(metric, into=c("phase","driver"), sep="_") |>
  mutate(phase=factor(phase, levels=c("SGS","MAT","SEN","EGS")),
         driver=factor(driver, levels=c("EVI","GPP","RECO","NEE")))

# sign test per phase x driver cell: is the departure consistently positive
# or negative across sites, or centred on zero?
sign_test_tbl <- shift_long |> filter(is.finite(shift_days), shift_days != 0) |>
  group_by(phase, driver) |>
  summarise(n=n(), n_pos=sum(shift_days>0), median_shift=median(shift_days),
            p_raw=binom.test(sum(shift_days>0), n(), 0.5)$p.value, .groups="drop") |>
  mutate(p_fdr=p.adjust(p_raw, method="BH"),
         sig=case_when(p_fdr<0.001~"***", p_fdr<0.01~"**", p_fdr<0.05~"*", TRUE~""))

cat("== Panel C sign test (ACO vs classical driver, per phenophase, FDR-corrected) ==\n")
print(as.data.frame(sign_test_tbl |> mutate(across(c(median_shift,p_raw,p_fdr), ~round(.x,3)))), row.names=FALSE)
write.csv(sign_test_tbl, file.path(OUT_DIR,"phenology_departure_signtest.csv"), row.names=FALSE)

# annotate significance stars above each box
sig_lab <- sign_test_tbl |>
  left_join(shift_long |> group_by(phase,driver) |> summarise(ymax=max(shift_days,na.rm=TRUE), .groups="drop"),
            by=c("phase","driver"))


shift_long$driver<-factor(shift_long$driver,levels=c('EVI','GPP','NEE','RECO'))


panelC <- ggplot(shift_long, aes(driver, shift_days, fill=driver)) +
  geom_hline(yintercept=0, colour="grey40", linewidth=.5) +
  geom_boxplot(width=.6, alpha=.85, outlier.shape=NA, show.legend=FALSE) +
  geom_text(data=sig_lab, aes(x=driver, y=38, label=sig), inherit.aes=FALSE, size=4, fontface="bold") +
  scale_fill_manual(values=pal[c("EVI","GPP","RECO","NEE")]) +
  facet_wrap(~phase, nrow=1) +
  labs(title="C",x=NULL, y="Difference (days)") +
  theme_classic(base_size=12) +
  ylim(-40,40)+
  theme(panel.grid.minor=element_blank(), 
        plot.title=element_text(size=17),
        strip.text = element_text(size=14.5),
        axis.text = element_text(size=11.5),
        axis.title.y=element_text(size=13.5))
panelC
# ══════════════════════════════════════════════════════════════════════════════
# COMBINE — A on the left (full height), B and C stacked on the right (half
# height each)
# ══════════════════════════════════════════════════════════════════════════════
right <- panelB / panelC + plot_layout(heights=c(1.35,1))
fig <- panelA + right + plot_layout(widths=c(0.4,1))
ggsave(file.path(OUT_DIR,"Figure_3.png"), fig, width=12.2, height=7.5, dpi=250, bg="white")
cat("\u2713 Figure_3.png\n")