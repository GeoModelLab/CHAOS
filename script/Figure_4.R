#Figure 4

rm(list=ls())

library(FactoMineR); library(ggrepel); library(here); library(dplyr); library(tidyr)
OUT_DIR <- here("output")
cat("\n== FIGURE 4: index distribution across acoustic phenophases ==\n")

ac  <- read.csv(here("output","sonified_metrics.csv"))
ac <- ac |> mutate(SGS_ACO=SGS_L2, MAT_ACO=MAT_L2, SEN_ACO=SEN_L2, EGS_ACO=EGS_L2)
METS         <- c("rms", "Hf", "Ht", "SFM", "zcr", "aci")
mappa_indici <- c(rms="RMS", Hf="Hf", Ht="Ht", SFM="SFM", zcr="ZCR", aci="ACI")
domain_of    <- c(rms="Activity", Hf="Spectral", Ht="Activity",
                  SFM="Spectral", zcr="Spectral", aci="Activity")
pal_domain   <- c(Activity="#D95F02", Spectral="#7570B3")
short_to_domain <- setNames(unname(domain_of[METS]), unname(mappa_indici[METS]))

pr <- read.csv(here("output","per_second_metrics.csv"))
pr <- pr |>
  left_join(ac |> select(site, SGS_ACO, MAT_ACO, SEN_ACO, EGS_ACO), by="site") |>
  mutate(phase = case_when(
    doy_approx < SGS_ACO | doy_approx > EGS_ACO ~ "Dormancy",
    doy_approx >= SGS_ACO & doy_approx < MAT_ACO ~ "Growth",
    doy_approx >= MAT_ACO & doy_approx < SEN_ACO ~ "Greendown",
    doy_approx >= SEN_ACO & doy_approx <= EGS_ACO ~ "Decline"),
    phase = factor(phase, levels=c("Dormancy","Growth","Greendown","Decline")))

# 60 site x phenophase mean index values (indices renamed to display names)
sitephase_df <- pr |> filter(!is.na(phase)) |> group_by(site, phase) |>
  summarise(across(all_of(METS), ~mean(.x, na.rm=TRUE)), .groups="drop")
colnames(sitephase_df)[3:8] <- unname(mappa_indici[METS])
sitephase_df <- sitephase_df |>
  filter(complete.cases(across(all_of(unname(mappa_indici[METS]))))) |>
  as.data.frame()
rownames(sitephase_df) <- paste(sitephase_df$site, sitephase_df$phase, sep="_")

# ── Panel A: PCA (indices active, phenophase supplementary) ──
pca_sup <- PCA(sitephase_df |> select(-site), quali.sup=1, graph=FALSE)
eig_sup <- factoextra::get_eigenvalue(pca_sup)
cat(sprintf("  PCA (indices active, phenophase supplementary): PC1=%.1f%% PC2=%.1f%%\n",
            eig_sup[1,2], eig_sup[2,2]))

ind_coord <- as.data.frame(pca_sup$ind$coord[,1:2]); ind_coord$phase <- sitephase_df$phase
phase_centroids <- as.data.frame(pca_sup$quali.sup$coord[,1:2]); phase_centroids$phase <- rownames(phase_centroids)
var_sup <- as.data.frame(pca_sup$var$coord[,1:2]); var_sup$index <- rownames(var_sup)
sf_sup <- max(abs(ind_coord[,c("Dim.1","Dim.2")])) / max(abs(var_sup[,c("Dim.1","Dim.2")])) * 0.7
var_sup$Dim.1s <- var_sup$Dim.1 * sf_sup; var_sup$Dim.2s <- var_sup$Dim.2 * sf_sup
var_sup$domain <- short_to_domain[var_sup$index]; var_sup$col <- pal_domain[var_sup$domain]

pal_phase <- c(Dormancy="royalblue3", Growth="forestgreen", Greendown="firebrick3", Decline="goldenrod2")
label_df <- rbind(
  data.frame(Dim.1=var_sup$Dim.1s, Dim.2=var_sup$Dim.2s, label=var_sup$index, col=var_sup$col),
  data.frame(Dim.1=phase_centroids$Dim.1, Dim.2=phase_centroids$Dim.2, label=phase_centroids$phase, col="grey10"))

panelA_pca <- ggplot() +
  geom_hline(yintercept=0, colour="grey85") + geom_vline(xintercept=0, colour="grey85") +
  stat_ellipse(data=ind_coord, aes(Dim.1,Dim.2,colour=phase), type="t", level=.68, linewidth=.6) +
  geom_point(data=ind_coord, aes(Dim.1,Dim.2,colour=phase), size=2, alpha=.3) +
  geom_segment(data=var_sup, aes(x=0,y=0,xend=Dim.1s,yend=Dim.2s),
               colour='grey33', arrow=arrow(length=unit(.25,"cm"),type="closed"), linewidth=.2) +
  geom_point(data=phase_centroids, aes(Dim.1,Dim.2,fill=phase), shape=23, size=6, colour="black", stroke=.5) +
  geom_text_repel(data=label_df, aes(Dim.1,Dim.2,label=label), colour='grey22',
                  size=4.8, box.padding=0.3, point.padding=0, force=4, max.overlaps=Inf,
                  seed=2, min.segment.length=0, segment.size=0.4, segment.colour=label_df$col) +
  scale_colour_manual(values=pal_phase, guide="none") +
  scale_fill_manual(values=pal_phase, guide="none") +
  labs(x=sprintf("Principal Component 1 (%.1f%%)", eig_sup[1,2]),
       y=sprintf("Principal Component 2 (%.1f%%)", eig_sup[2,2])) +
  theme_classic(base_size=11) +
  theme(panel.grid.minor=element_blank(), 
        axis.title=element_text(size=13), 
        axis.text=element_text(size=11.5))

# ── Panel B: per-index boxplots across acoustic phenophases ──
box_df <- sitephase_df |>
  pivot_longer(cols=all_of(unname(mappa_indici[METS])), names_to="index", values_to="value") |>
  mutate(index    = factor(index, levels=c("RMS","ACI","Ht","Hf","SFM","ZCR")),
         phase_ab = factor(dplyr::recode(as.character(phase),
                                         Dormancy="DOR", Growth="GRO", Greendown="GRD", Decline="DEC"),
                           levels=c("DOR","GRO","GRD","DEC")))
pal_phase_box <- c(DOR="royalblue3", GRO="forestgreen", GRD="firebrick3", DEC="goldenrod2")

index_labels <- c(
  RMS = "Root Mean Square (RMS)",
  ACI = "Acoustic Complexity Index (ACI)",
  Ht  = "Temporal Entropy (Ht)",
  Hf  = "Spectral Entropy (Hf)",
  SFM = "Spectral Flatness Measure (SFM)",
  ZCR = "Zero Crossing Rate (ZCR)"
)
mean_sd <- function(x) data.frame(y = mean(x), ymin = mean(x) - sd(x), ymax = mean(x) + sd(x))
panelB_box <- ggplot(box_df, aes(phase_ab, value, color=phase_ab)) +
  stat_summary(fun = mean, geom = "line", aes(group = 1), color = "grey50", linewidth = 0.4) +
  stat_summary(fun = mean, geom = "point", size = 3) +
  stat_summary(fun.data = mean_sd, geom = "errorbar", width = 0) +
  facet_wrap(~index, scales="free_y", nrow=3,
             labeller = labeller(index = index_labels)) +
  scale_color_manual(values=pal_phase_box) +
  labs(x=NULL, y="Index value") +
  theme_classic(base_size=11) +
  theme(panel.grid.minor=element_blank(), strip.background=element_rect(fill="white"),
        strip.text=element_text(size=13), axis.text=element_text(size=11),
        axis.title = element_text(size=12.5),
        legend.position="none")
panelB_box

fig4_combo <- panelA_pca / panelB_box +
  patchwork::plot_annotation(tag_levels="A") &
  ggplot2::theme(plot.tag=element_text(size=20, face="plain"))
fig4_combo
ggsave(file.path(OUT_DIR,"Figure_4.png"), fig4_combo, width=8, height=9, dpi=250, bg="white")
cat("  Figure_4.png saved (Figure 4A phenophase PCA / 4B index boxplots)\n")
