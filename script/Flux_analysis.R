# ══════════════════════════════════════════════════════════════════════════════
# CHAOS PIPELINE — 01_flux_analysis.R   [L1 baseline — normalised fits only]
#
# EVI / GPP / RECO daily phenology via phenofit. ALL series normalised to [0,1]
# before fitting (shapes & timing are the object of interest, not amplitude).
# Fitted curves kept in NORMALISED space. Plots show DISTRIBUTIONS across sites:
#   • curves  → median + inter-site ribbon (IQR)
#   • phenophases → median + IQR rectangles
#

# this path
setwd(dirname(rstudioapi::getActiveDocumentContext()$path))

library(dplyr); library(tidyr); library(ggplot2); library(ggrepel); library(here); library(phenofit)
OUT_DIR <- here("output"); dir.create(OUT_DIR, showWarnings=FALSE, recursive=TRUE)
MOL_TO_GC <- 3600*12e-6
wFUN <- "wBisquare"; rFUN <- "smooth_wWHIT"

# ── phenofit fit → tidy long fitted curve (NORMALISED space kept as `fitted`) ─
get_fit_curve <- function(fit, site, driver){
  if(is.null(fit)) return(NULL)
  df <- tryCatch(as.data.frame(phenofit::get_fitting(fit)),
                 error=function(e){ message("get_fitting failed ",site,"/",driver); NULL })
  if(is.null(df)||!nrow(df)) return(NULL); nm <- names(df)
  tcol <- intersect(c("t","date","Date"),nm)[1]; if(is.na(tcol)) return(NULL)
  doy <- as.integer(as.Date(df[[tcol]]) - as.Date("2000/12/31"))
  key <- c(tcol,"y","y0","w","QC_flag","qc","iter","iters","flag","doy","sitename","site","meth","method")
  ycol <- intersect(c("y","y0"),nm)[1]; y_norm <- if(!is.na(ycol)) df[[ycol]] else NA_real_
  iter <- if("iter"%in%nm) df$iter else NA_integer_; methc <- intersect(c("meth","method"),nm)[1]
  if(!is.na(methc)){
    cand <- setdiff(nm,c(key,ycol)); cand <- cand[vapply(df[cand],is.numeric,logical(1))]
    valc <- intersect(c("value","z","zs","fit","fitted","ypred"),cand)[1]; if(is.na(valc)) valc <- cand[1]
    if(is.na(valc)) return(NULL)
    data.frame(site,driver,method=as.character(df[[methc]]),iter,doy,y_norm,fitted=df[[valc]],stringsAsFactors=FALSE)
  } else {
    mc <- setdiff(nm,key); mc <- mc[vapply(df[mc],is.numeric,logical(1))]; mc <- setdiff(mc,ycol); if(!length(mc)) return(NULL)
    data.frame(site,driver,method=rep(mc,each=nrow(df)),iter=rep(iter,length(mc)),doy=rep(doy,length(mc)),
               y_norm=rep(y_norm,length(mc)),fitted=unlist(df[mc],use.names=FALSE),stringsAsFactors=FALSE)
  }
}

# ── phenofit on a normalised daily series; returns pheno + fit (normalised) ───
run_flux_phenofit <- function(vals, doys){
  empty <- list(pheno=list(SGS=NA,MAT=NA,SEN=NA,EGS=NA), fit=NULL)
  rng <- range(vals, na.rm=TRUE); if(diff(rng)<1e-6) return(empty)
  y <- (vals-rng[1])/diff(rng)                                   # ← NORMALISED [0,1]
  df_in <- data.frame(t=as.Date("2000/12/31")+doys, y=y, w=1, QC_flag="good")
  inp <- tryCatch(check_input(df_in$t,df_in$y,df_in$w,df_in$QC_flag,365L,FALSE,maxgap=30L,alpha=.02,wmin=.2),error=function(e) NULL)
  if(is.null(inp)) return(empty)
  brk <- NULL; for(rmin in seq(0.001,0.4,0.02)){ brk <- tryCatch(
    season(inp, rFUN = rFUN, wFUN = wFUN,
           lambda = NULL,            # let smoothing be estimated
           r_min  = 0.0,             # do not split into sub-seasons
           r_max  = 0.2,
           calendarYear = TRUE),     # force ONE cycle = the calendar year
    error = function(e) NULL); if(!is.null(brk)) break }
  if(is.null(brk)) return(empty)
  ft <- tryCatch(curvefits(inp,brk,options=list(methods=c("Klos"),wFUN=wFUN,maxExtendMonth=12,minExtendMonth=1,minPercValid=.1)),error=function(e) NULL)
  if(is.null(ft)) return(empty)
  lp <- tryCatch(get_pheno(ft,IsPlot=FALSE),error=function(e) NULL); pd <- if(!is.null(lp)&&!is.null(lp$doy$Klos)) lp$doy$Klos else NULL
  ex <- function(nm) if(!is.null(pd)&&nm%in%names(pd)) mean(pd[[nm]],na.rm=TRUE) else NA_real_
  list(pheno=list(SGS=ex("UD"),MAT=ex("SD"),SEN=ex("DD"),EGS=ex("RD")), fit=ft)
}

# ══════════════════════════════════════════════════════════════════════════════
# 1. LOAD + DAILY AGGREGATION
# ══════════════════════════════════════════════════════════════════════════════
cat("══ DATA LOADING ══\n")
files <- list.files(here("data","fluxes"), pattern="\\.csv$", full.names=TRUE)
sites <- tools::file_path_sans_ext(basename(files))
wav_sites <- tools::file_path_sans_ext(basename(list.files(here("data","wav"), pattern="\\.wav$")))
if(length(wav_sites)>0){ files <- files[sites%in%wav_sites]; sites <- sites[sites%in%wav_sites] }
df_raw <- lapply(files, function(f){
  d <- read.csv(f, stringsAsFactors=FALSE); names(d) <- tolower(names(d))
  if("pixel"%in%names(d)&&!"site"%in%names(d)) d <- rename(d, site=pixel)
  if(!"site"%in%names(d)) d$site <- tools::file_path_sans_ext(basename(f))
  d %>% mutate(site=as.character(site),doy=as.integer(doy),hour=as.integer(hour),
               gpp=as.numeric(gpp_mean),reco=as.numeric(reco_mean),nee=as.numeric(nee_mean),
               evi=as.numeric(evi_mean),evi_cv=as.numeric(evi_cv),n_years=as.integer(n_anni)) %>%
    dplyr::select(site,doy,hour,gpp,reco,nee,evi,evi_cv,n_years)
}) %>% bind_rows()
cat(sprintf("Rows: %d | Sites: %d\n\n", nrow(df_raw), n_distinct(df_raw$site)))
df_daily <- df_raw %>% group_by(site,doy) %>%
  summarise(GPPmean=mean(gpp,na.rm=TRUE),RECOmean=mean(reco,na.rm=TRUE),NEEmean=mean(nee,na.rm=TRUE),
            GPP=sum(gpp,na.rm=TRUE)*MOL_TO_GC,RECO=sum(reco,na.rm=TRUE)*MOL_TO_GC,NEE=sum(nee,na.rm=TRUE)*MOL_TO_GC,
            EVImean=first(evi[!is.na(evi)]),EVIcv=first(evi_cv[!is.na(evi_cv)]),n_years=first(n_years),.groups="drop")

# ══════════════════════════════════════════════════════════════════════════════
# 2. PHENOFIT LOOP (EVI/GPP/RECO all normalised)
# ══════════════════════════════════════════════════════════════════════════════
cat("══ PHENOFIT (per site, normalised) ══\n")
results_list <- list(); fitted_list_L1 <- list()
# also keep normalised RAW daily series for distribution ribbons
norm01 <- function(x){ r<-range(x,na.rm=TRUE); if(diff(r)<1e-9) return(x*0); (x-r[1])/diff(r) }
raw_norm_list <- list()

for(s in unique(df_daily$site)){
  d <- df_daily |> filter(site==s) |> arrange(doy)
  ph_evi <- run_flux_phenofit(d$EVImean,  d$doy)
  ph_gpp <- run_flux_phenofit(d$GPPmean,  d$doy)
  ph_rec <- run_flux_phenofit(d$RECOmean, d$doy)
  # NEE is inverted before fitting: it is highest during winter respiration-
  # dominated periods and lowest (most negative) during the summer carbon sink,
  # opposite to the summer-high convention of EVI/GPP/RECO. Sign-flipping
  # aligns its seasonal trajectory with the other three variables so the same
  # phenofit protocol (summer-high double-logistic) applies without modification.
  ph_nee <- run_flux_phenofit(-d$NEEmean, d$doy)
  E <- ph_evi$pheno; G <- ph_gpp$pheno; Rr <- ph_rec$pheno; Ne <- ph_nee$pheno
  cat(sprintf("  %-12s EVI G=%4.0f M=%4.0f S=%4.0f D=%4.0f\n", s,
              ifelse(is.na(E$SGS),-9,E$SGS),ifelse(is.na(E$MAT),-9,E$MAT),ifelse(is.na(E$SEN),-9,E$SEN),ifelse(is.na(E$EGS),-9,E$EGS)))
  fitted_list_L1[[s]] <- bind_rows(
    get_fit_curve(ph_evi$fit,s,"EVI"), get_fit_curve(ph_gpp$fit,s,"GPP"),
    get_fit_curve(ph_rec$fit,s,"RECO"), get_fit_curve(ph_nee$fit,s,"NEE"))
  raw_norm_list[[s]] <- d |> transmute(site,doy, EVI=norm01(EVImean), GPP=norm01(GPPmean),
                                       RECO=norm01(RECOmean), NEE=norm01(-NEEmean))
  
  dv<-d$doy; gv<-d$GPPmean; rv<-d$RECOmean
  nv_flip<- -d$NEEmean; nvr<-range(nv_flip,na.rm=TRUE); nv<-if(diff(nvr)>1e-9)(nv_flip-nvr[1])/diff(nvr) else nv_flip-nvr[1]
  gu<-E$SGS;ma<-E$MAT;se<-E$SEN;dorm<-E$EGS
  m_dor<-dv<gu|dv>dorm; m_gro<-dv>=gu&dv<=ma; m_pla<-dv>ma&dv<=se; m_dec<-dv>se&dv<=dorm
  mn<-function(x,m){ v<-x[m&is.finite(x)]; if(!length(v)) NA_real_ else sum(v) }
  results_list[[s]] <- data.frame(site=s,SGS=E$SGS,MAT=E$MAT,SEN=E$SEN,EGS=E$EGS,
                                  SGSgpp=G$SGS,MATgpp=G$MAT,SENgpp=G$SEN,EGSgpp=G$EGS,
                                  SGSreco=Rr$SGS,MATreco=Rr$MAT,SENreco=Rr$SEN,EGSreco=Rr$EGS,
                                  SGSnee=Ne$SGS,MATnee=Ne$MAT,SENnee=Ne$SEN,EGSnee=Ne$EGS,
                                  GPPdor=-mn(gv,m_dor),GPPgro=-mn(gv,m_gro),GPPgrd=-mn(gv,m_pla),GPPdec=-mn(gv,m_dec),
                                  RECOdor=-mn(rv,m_dor),RECOgro=-mn(rv,m_gro),RECOgrd=-mn(rv,m_pla),RECOdec=-mn(rv,m_dec),
                                  NEEdor=-mn(nv,m_dor),NEEgro=-mn(nv,m_gro),NEEgrd=-mn(nv,m_pla),NEEdec=-mn(nv,m_dec),stringsAsFactors=FALSE)
}
cat(sprintf("\nLoop complete: %d sites\n\n", length(results_list)))

site_metrics <- do.call(rbind, results_list); rownames(site_metrics) <- NULL

fitted_curves_L1 <- bind_rows(fitted_list_L1)
if("iter"%in%names(fitted_curves_L1)&&any(!is.na(fitted_curves_L1$iter)))
  fitted_curves_L1 <- fitted_curves_L1|>group_by(site,driver,method)|>filter(is.na(iter)|iter==max(iter,na.rm=TRUE))|>ungroup()
write.csv(fitted_curves_L1, file.path(OUT_DIR,"standard_fitted_curves.csv"), row.names=FALSE)
fitted_curves_L1<-read.csv(file.path(OUT_DIR,"standard_fitted_curves.csv"))
metrics <- tibble::enframe(results_list,name="id",value="metrics") |> tidyr::unnest_wider(metrics)

# ══════════════════════════════════════════════════════════════════════════════
# 3. PLOTS — NORMALISED, with inter-site DISTRIBUTIONS
# ══════════════════════════════════════════════════════════════════════════════
pal <- c(EVI="#2a9d8f", GPP="#e76f51", RECO="#264653", NEE="#8a5a44")
fc <- fitted_curves_L1 |> filter(method=="Klos")



# curve ribbon: median fit ± inter-site IQR, per driver; raw normalised as points
fc_band <- fc |> group_by(driver, doy) |>
  summarise(mu=median(fitted,na.rm=TRUE), lo=quantile(fitted,.25,na.rm=TRUE), hi=quantile(fitted,.75,na.rm=TRUE), .groups="drop")
raw_norm <- bind_rows(raw_norm_list) |> pivot_longer(c(EVI,GPP,RECO,NEE), names_to="driver", values_to="raw_n")
raw_band <- raw_norm |> group_by(driver, doy) |>
  summarise(rmu=median(raw_n,na.rm=TRUE), rlo=quantile(raw_n,.25,na.rm=TRUE), rhi=quantile(raw_n,.75,na.rm=TRUE), .groups="drop")

# phenophase distribution rectangles (median + IQR) per driver × phase
pheno_rect <- metrics |>
  pivot_longer(SGS:EGSnee, names_to="metric", values_to="value") |>
  mutate(driver=case_when(grepl("gpp",metric)~"GPP", grepl("reco",metric)~"RECO",
                          grepl("nee",metric)~"NEE", TRUE~"EVI"),
         phase=case_when(grepl("^MAT",metric)~"MAT", grepl("^SEN",metric)~"SEN", grepl("^EGS",metric)~"EGS", TRUE~"SGS")) |>
  group_by(driver, phase) |>
  summarise(mu=median(value,na.rm=TRUE), lo=quantile(value,.25,na.rm=TRUE), hi=quantile(value,.75,na.rm=TRUE), .groups="drop") |>
  mutate(driver=factor(driver,levels=c("EVI","GPP","RECO","NEE")))

  p_L1 <- ggplot() +
  # phenophase IQR rectangles (behind)
  geom_rect(
    data = pheno_rect,
    aes(xmin = lo, xmax = hi, ymin = -Inf, ymax = Inf, fill = driver),
    alpha = .2,
    show.legend = FALSE
  ) +
  geom_vline(
    data = pheno_rect,
    aes(
      xintercept = mu,
      linetype = factor(phase, levels = c("SGS", "MAT", "SEN", "EGS"))
    ),
    linewidth = .5,
    show.legend = TRUE
  ) +
  # raw normalised distribution ribbon
  geom_ribbon(
    data = raw_band,
    aes(x = doy, ymin = rlo, ymax = rhi, fill = driver),
    alpha = .12,
    show.legend = FALSE
  ) +
  # fitted curve median + IQR ribbon
  geom_ribbon(
    data = fc_band,
    aes(x = doy, ymin = lo, ymax = hi, fill = driver),
    alpha = .30,
    show.legend = FALSE
  ) +
  geom_line(
    data = fc_band,
    aes(doy, mu, colour = driver),
    linewidth = 1,
    show.legend = FALSE
  ) +
  scale_colour_manual(values = pal, guide = "none") +
  scale_fill_manual(values = pal, guide = "none") +
  scale_linetype_manual(
    values = c(SGS = 1, MAT = 2, SEN = 3, EGS = 4),
    name = "Phenophase"
  ) +
  facet_wrap(~driver, ncol = 1) +
  labs(x = "Day of year", y = "Normalised value") +
  theme_classic(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    legend.position = "top"
  )
ggsave(file.path(OUT_DIR,"fit_L1_normalised.png"), p_L1, width=4, height=8, dpi=200, bg="white")
cat("✓ fit_L1_normalised.png (median fit + IQR ribbons + phenophase rects)\n")

# ══════════════════════════════════════════════════════════════════════════════
# 4. PCA (L1) + SAVE
# ══════════════════════════════════════════════════════════════════════════════
pca_features <- c("SGS","MAT","SEN","EGS","NEEdor","NEEgro","NEEgrd","NEEdec",
                  "SGSgpp","MATgpp","SENgpp","EGSgpp","GPPdor","GPPgro","GPPgrd","GPPdec",
                  "SGSreco","MATreco","SENreco","EGSreco","RECOdor","RECOgro","RECOgrd","RECOdec",
                  "SGSnee","MATnee","SENnee","EGSnee")
mat <- site_metrics %>% select(any_of(pca_features)) %>% as.matrix(); rownames(mat) <- site_metrics$site
mat <- apply(mat,2,function(x){ x[is.na(x)]<-mean(x,na.rm=TRUE); x })
mat <- mat[, apply(mat,2,function(x){ v<-var(x); !is.na(v)&&v>1e-10 }), drop=FALSE]
pca_l1 <- prcomp(mat, scale.=TRUE, center=TRUE); var_e <- summary(pca_l1)$importance[2,]*100
for(k in seq_len(min(4L,length(var_e)))) cat(sprintf("  PC%d: %5.1f%%\n", k, var_e[k]))
scores <- as.data.frame(pca_l1$x); scores$site <- site_metrics$site
write.csv(site_metrics, file.path(OUT_DIR,"standard_metrics.csv"), row.names=FALSE)
write.csv(scores,       file.path(OUT_DIR,"standard_pca_scores.csv"), row.names=FALSE)
write.csv(df_daily,     file.path(OUT_DIR,"daily_data.csv"), row.names=FALSE)
cat(sprintf("\n✓ standard_metrics.csv (%d×%d) · standard_fitted_curves.csv · daily_data.csv\n",
            nrow(site_metrics), ncol(site_metrics)-1))
cat("✓ 01_flux_analysis complete — all fits normalised\n")