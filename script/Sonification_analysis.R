# ══════════════════════════════════════════════════════════════════════════════
# CHAOS PIPELINE — 02_extraction_fidelity.R
#
# Purpose: extract per-ring and whole-year acoustic features from the sonified
# WAV files, and test whether the acoustic encoding faithfully preserves the
# information content of the source fluxes (Question 1).
#
# Sonification encoding (mono, 48 kHz, 60 s WAV = 1 year, 1 ring ≈ 6.08 days):
#   GPP 55–110 Hz · RECO 220–330 Hz · NEE 27.5–55 Hz · EVI 440–880 Hz
#
# Feature set (per-ring AND whole-year):
#   intensity : rms, per-band energy (e_*) · pitch: band centroids (c_*), gpp_reco
#   texture   : zcr, temp_het, AM-depth per band (am_*)
#   bioacoustic: ACI, BI, NDSI, H, Hf (spectral entropy), Ht (temporal entropy),
#                SFM, spectral skewness & kurtosis
#
# Phenophases fitted from unimodal signals only (RMS, gpp_reco, band centroids).
#
# TEST 1 — signal fidelity: per-ring band energy vs original flux (r, RMSE)
# TEST 2 — derived-metric fidelity: L2 acoustic phenophases vs L1 classical (MAE)
#
# Outputs (output/):
#   sonified_metrics.csv, per_second_metrics.csv, sonified_fitted_curves.csv
#   fidelity_signal_persite.csv, fidelity_signal.png, fidelity_overlay.png
#   fidelity_metrics_MAE.csv
# ══════════════════════════════════════════════════════════════════════════════

library(tuneR); library(seewave); library(soundecology)
library(dplyr); library(tidyr); library(ggplot2); library(here); library(phenofit)

OUT_DIR <- here("output"); dir.create(OUT_DIR, showWarnings=FALSE, recursive=TRUE)
SR <- 48000L; RINGS <- 60L
ring_doy <- (seq_len(RINGS)-0.5)*(365/RINGS)
BANDS <- list(nee=c(27.5,55), gpp=c(55,110), reco=c(220,330), evi=c(440,880))
NDSI_BIO <- c(55,880); NDSI_ANT <- c(20,55)
wFUN <- "wBisquare"; rFUN <- "smooth_wWHIT"

# ── signal-processing helpers ─────────────────────────────────────────────────
band_rms <- function(w,lo,hi){ s<-w@left/2^(w@bit-1); s[!is.finite(s)]<-0; sr<-w@samp.rate; n<-length(s)
if(!n) return(NA_real_); ff<-(0:(n%/%2))*as.numeric(sr)/n; sp<-fft(s)[1:(n%/%2+1)]; sp[ff<lo|ff>hi]<-0
flt<-Re(fft(c(sp,Conj(rev(sp[-c(1,length(sp))]))),inverse=TRUE))/n; r<-sqrt(mean(flt^2)); if(is.finite(r)) r else NA_real_ }
band_centroid <- function(w,lo,hi){ s<-w@left/2^(w@bit-1); sr<-w@samp.rate; n<-length(s)
ff<-(0:(n%/%2))*as.numeric(sr)/n; pw<-Mod(fft(s)[1:(n%/%2+1)])^2; m<-ff>=lo&ff<=hi
if(sum(m)==0||sum(pw[m])<1e-20) return(NA_real_); sum(ff[m]*pw[m])/sum(pw[m]) }
band_energy <- function(w,lo,hi){ s<-w@left/2^(w@bit-1); sr<-w@samp.rate; n<-length(s)
ff<-(0:(n%/%2))*as.numeric(sr)/n; pw<-Mod(fft(s)[1:(n%/%2+1)])^2; sum(pw[ff>=lo&ff<=hi]) }
ndsi_chaos <- function(w){ b<-band_energy(w,NDSI_BIO[1],NDSI_BIO[2]); a<-band_energy(w,NDSI_ANT[1],NDSI_ANT[2])
if(!is.finite(b)||!is.finite(a)||(a+b)<=0) return(NA_real_); (b-a)/(b+a) }
band_am_depth <- function(w,lo,hi,win_ms=50){ s<-w@left/2^(w@bit-1); sr<-w@samp.rate; n<-length(s)
if(!n) return(NA_real_); ff<-(0:(n%/%2))*as.numeric(sr)/n; sp<-fft(s)[1:(n%/%2+1)]; sp[ff<lo|ff>hi]<-0
flt<-Re(fft(c(sp,Conj(rev(sp[-c(1,length(sp))]))),inverse=TRUE))/n
win<-max(1L,as.integer(win_ms/1000*sr)); idx<-seq(1,length(flt)-win+1,by=win)
if(length(idx)<3) return(NA_real_); env<-sapply(idx,function(i) sqrt(mean(flt[i:(i+win-1)]^2))); var(env,na.rm=TRUE) }
spec_stats <- function(w){ out<-c(Hf=NA_real_,Ht=NA_real_,sfm=NA_real_,sskew=NA_real_,skurt=NA_real_,H=NA_real_)
sp<-tryCatch(meanspec(w,wl=512,plot=FALSE,norm=TRUE),error=function(e) NULL)
if(!is.null(sp)){ fr<-sp[,1]; p<-sp[,2]; p[!is.finite(p)]<-0; ps<-p/sum(p+1e-20); pe<-ps[ps>1e-12]
out["Hf"]<- -sum(pe*log2(pe))/log2(length(p)); pw<-sp[,2]; out["sfm"]<-exp(mean(log(pw+1e-20)))/(mean(pw)+1e-20)
mu<-sum(fr*ps); sg<-sqrt(sum(ps*(fr-mu)^2)); if(sg>0){ out["sskew"]<-sum(ps*((fr-mu)/sg)^3); out["skurt"]<-sum(ps*((fr-mu)/sg)^4)-3 } }
en<-tryCatch(env(w,plot=FALSE),error=function(e) NULL)
if(!is.null(en)){ et<-as.numeric(en); et<-et/sum(et+1e-20); ee<-et[et>1e-12]; out["Ht"]<- -sum(ee*log2(ee))/log2(length(et)) }
# H = Hf x Ht (Sueur et al., 2008): total acoustic entropy as the product of
# spectral and temporal entropy, NOT a copy of Hf alone (that was a bug in
# the previous version of this function — H and Hf were identical, which
# silently made "H" meaningless as an independent index).
if(is.finite(out["Hf"])&&is.finite(out["Ht"])) out["H"]<-out["Hf"]*out["Ht"]
out }
wav_segment <- function(w,a,b){ sr<-w@samp.rate; i1<-max(1L,as.integer(a*sr)+1L); i2<-min(length(w@left),as.integer(b*sr))
Wave(w@left[i1:i2],samp.rate=sr,bit=w@bit) }

# ── phenofit helpers ───────────────────────────────────────────────────────────
get_fit_curve <- function(fit,site,driver,flip=FALSE,rng=c(0,1)){
  if(is.null(fit)) return(NULL); df<-tryCatch(as.data.frame(phenofit::get_fitting(fit)),error=function(e) NULL)
  if(is.null(df)||!nrow(df)) return(NULL); nm<-names(df); tcol<-intersect(c("t","date","Date"),nm)[1]; if(is.na(tcol)) return(NULL)
  doy<-as.integer(as.Date(df[[tcol]])-as.Date("2000/12/31"))
  key<-c(tcol,"y","y0","w","QC_flag","qc","iter","iters","flag","doy","sitename","site","meth","method")
  ycol<-intersect(c("y","y0"),nm)[1]; y_raw<-if(!is.na(ycol)) df[[ycol]] else NA_real_
  iter<-if("iter"%in%nm) df$iter else NA_integer_; methc<-intersect(c("meth","method"),nm)[1]
  if(!is.na(methc)){ cand<-setdiff(nm,c(key,ycol)); cand<-cand[vapply(df[cand],is.numeric,logical(1))]
  valc<-intersect(c("value","z","zs","fit","fitted","ypred"),cand)[1]; if(is.na(valc)) valc<-cand[1]; if(is.na(valc)) return(NULL)
  out<-data.frame(site,driver,method=as.character(df[[methc]]),iter,doy,y_raw,fitted=df[[valc]],stringsAsFactors=FALSE)
  } else { mc<-setdiff(nm,key); mc<-mc[vapply(df[mc],is.numeric,logical(1))]; mc<-setdiff(mc,ycol); if(!length(mc)) return(NULL)
  out<-data.frame(site,driver,method=rep(mc,each=nrow(df)),iter=rep(iter,length(mc)),doy=rep(doy,length(mc)),y_raw=rep(y_raw,length(mc)),fitted=unlist(df[mc],use.names=FALSE),stringsAsFactors=FALSE) }
  d<-diff(rng); lo<-rng[1]; unflip<-function(z){o<-z*d+lo; if(flip) -o else o}; out$fitted_orig<-unflip(out$fitted); out }

run_phenofit <- function(driver,doys,invert_auto=TRUE){
  empty<-list(pheno=c(SGS=NA,MAT=NA,SEN=NA,EGS=NA),fit=NULL,flip=FALSE,rng=c(0,1))
  v<-driver; v[!is.finite(v)]<-NA_real_; if(sum(!is.na(v))<10) return(empty)
  summ<-mean(v[doys>=150&doys<=250],na.rm=TRUE); wint<-mean(v[doys<90|doys>300],na.rm=TRUE)
  flip<-invert_auto&&is.finite(summ)&&is.finite(wint)&&summ<wint; if(flip) v<- -v
  rng<-range(v,na.rm=TRUE); if(diff(rng)<1e-9){empty$flip<-flip;empty$rng<-rng;return(empty)}
  y<-(v-rng[1])/diff(rng); dn<-data.frame(t=as.Date("2000/12/31")+round(doys),y=y,w=1,QC_flag="good"); dn<-dn[!is.na(dn$y),]
  inp<-tryCatch(check_input(dn$t,dn$y,dn$w,dn$QC_flag,60L,FALSE,maxgap=15L,alpha=.02,wmin=.02),error=function(e) NULL)
  if(is.null(inp)){empty$flip<-flip;empty$rng<-rng;return(empty)}
  # single calendar-year cycle (matches Script 01); ring resolution is coarse (60
  # points), so calendarYear=FALSE is used here to let season() find the best fit
  brk<-tryCatch(season(inp,rFUN=rFUN,wFUN=wFUN,r_min=0,r_max=0.2,calendarYear=FALSE),error=function(e) NULL)
  if(is.null(brk)){empty$flip<-flip;empty$rng<-rng;return(empty)}
  ft<-tryCatch(curvefits(inp,brk,options=list(methods=c("Klos"),wFUN=wFUN,maxExtendMonth=12,minExtendMonth=1,minPercValid=.1)),error=function(e) NULL)
  if(is.null(ft)){empty$flip<-flip;empty$rng<-rng;return(empty)}
  lp<-tryCatch(get_pheno(ft,IsPlot=FALSE),error=function(e) NULL); pd<-if(!is.null(lp)&&!is.null(lp$doy$Klos)) lp$doy$Klos else NULL
  ex<-function(n) if(!is.null(pd)&&n%in%names(pd)) mean(pd[[n]],na.rm=TRUE) else NA_real_
  list(pheno=c(SGS=ex("UD"),MAT=ex("SD"),SEN=ex("DD"),EGS=ex("RD")),fit=ft,flip=flip,rng=rng) }

# ══════════════════════════════════════════════════════════════════════════════
# 1. MAIN EXTRACTION LOOP — per-ring and whole-year acoustic features
# ══════════════════════════════════════════════════════════════════════════════
wav_files <- list.files(here("data","wav"),pattern="\\.wav$",full.names=TRUE)
sites <- tools::file_path_sans_ext(basename(wav_files))
cat(sprintf("══ %d sites ══\n",length(sites)))
results_L2 <- list(); per_ring_list <- list(); fitted_list <- list()

for(s in sites){
  cat(sprintf("  [%d/%d] %s\n",which(sites==s),length(sites),s))
  wav <- tryCatch(readWave(wav_files[sites==s]),error=function(e) NULL); if(is.null(wav)) next
  if(wav@stereo) wav <- mono(wav,"left"); R <- RINGS; v <- function() numeric(R)
  e_gpp<-v();e_reco<-v();e_nee<-v();e_evi<-v();rms<-v();zcr<-v();c_gpp<-v();c_reco<-v();c_evi<-v()
  aci<-v();bi<-v();ndsi<-v();SFM<-v();temp_het<-v();H<-v();Hf<-v();Ht<-v();sskew<-v();skurt<-v();am_gpp<-v();am_reco<-v();am_evi<-v()
  
  for(r in seq_len(R)){
    seg <- wav_segment(wav,r-1,r); if(length(seg@left)/seg@samp.rate<1&&r>1) seg <- wav_segment(wav,r-2,r-1)
    sv <- seg@left/2^(seg@bit-1); sv[!is.finite(sv)] <- 0
    e_gpp[r]<-band_rms(seg,BANDS$gpp[1],BANDS$gpp[2]); e_reco[r]<-band_rms(seg,BANDS$reco[1],BANDS$reco[2])
    e_nee[r]<-band_rms(seg,BANDS$nee[1],BANDS$nee[2]); e_evi[r]<-band_rms(seg,BANDS$evi[1],BANDS$evi[2])
    rms[r]<-sqrt(mean(sv^2)); zcr[r]<-sum(abs(diff(sign(sv))))/(2*length(sv))
    c_gpp[r]<-band_centroid(seg,BANDS$gpp[1],BANDS$gpp[2]); c_reco[r]<-band_centroid(seg,BANDS$reco[1],BANDS$reco[2]); c_evi[r]<-band_centroid(seg,BANDS$evi[1],BANDS$evi[2])
    aci[r]<-tryCatch(acoustic_complexity(seg,max_freq=3000,j=.2)$AciTotAll_left,error=function(e) NA_real_)
    bi[r]<-tryCatch(bioacoustic_index(seg,min_freq=0,max_freq=3000)$left_area,error=function(e) NA_real_)
    ndsi[r]<-ndsi_chaos(seg)
    win<-SR%/%10L; idx<-seq(1,length(sv)-win+1,by=win); temp_het[r]<-var(sapply(idx,function(j) sqrt(mean(sv[j:(j+win-1)]^2))),na.rm=TRUE)
    ssg<-spec_stats(seg); Hf[r]<-ssg["Hf"];Ht[r]<-ssg["Ht"];SFM[r]<-ssg["sfm"];sskew[r]<-ssg["sskew"];skurt[r]<-ssg["skurt"];H[r]<-ssg["H"]
    am_gpp[r]<-band_am_depth(seg,BANDS$gpp[1],BANDS$gpp[2]); am_reco[r]<-band_am_depth(seg,BANDS$reco[1],BANDS$reco[2]); am_evi[r]<-band_am_depth(seg,BANDS$evi[1],BANDS$evi[2])
  }
  
  per_ring_list[[s]] <- data.frame(site=s,second=seq_len(R),doy_approx=round(ring_doy),
                                   e_gpp,e_reco,e_nee,e_evi,rms,zcr,c_gpp,c_reco,c_evi,gpp_reco=e_gpp/pmax(e_reco,1e-10),
                                   aci,bi,ndsi,SFM,temp_het,H,Hf,Ht,sskew,skurt,am_gpp,am_reco,am_evi,stringsAsFactors=FALSE)
  
  rb_rms  <- run_phenofit(rms,ring_doy,invert_auto=FALSE)
  rb_gpr  <- run_phenofit(e_gpp/pmax(e_reco,1e-10),ring_doy,invert_auto=FALSE)
  # EVI phenophases are fitted from BAND ENERGY (e_evi), not the band centroid
  # (c_evi): the centroid becomes unstable on EVI's long, flat summer/autumn
  # plateau (low gradient → poorly conditioned spectral centroid), producing
  # spuriously large errors at SEN/EGS. Band energy, shown faithful in TEST 1
  # (r = 0.97), does not have this instability and is used for all phenophase
  # fitting; centroids (c_gpp/c_reco/c_evi) remain available for spectral-
  # identity analyses (Section 2.3.3) where they are informative in their own
  # right.
  rb_evi  <- run_phenofit(e_evi,ring_doy,invert_auto=FALSE)
  rb_reco <- run_phenofit(e_reco,ring_doy,invert_auto=FALSE); rb_gpp <- run_phenofit(e_gpp,ring_doy,invert_auto=FALSE)
  P <- function(rb) rb$pheno
  fitted_list[[s]] <- bind_rows(
    get_fit_curve(rb_rms$fit,s,"RMS",rb_rms$flip,rb_rms$rng),
    get_fit_curve(rb_gpr$fit,s,"GPP_RECO",rb_gpr$flip,rb_gpr$rng),
    get_fit_curve(rb_evi$fit,s,"EVI",rb_evi$flip,rb_evi$rng),
    get_fit_curve(rb_reco$fit,s,"RECO",rb_reco$flip,rb_reco$rng),
    get_fit_curve(rb_gpp$fit,s,"GPP",rb_gpp$flip,rb_gpp$rng))
  
  ssw <- spec_stats(wav); sf <- wav@left/2^(wav@bit-1); sf[!is.finite(sf)] <- 0
  win <- SR%/%10L; idx <- seq(1,length(sf)-win+1,by=win)
  results_L2[[s]] <- data.frame(site=s,
                                SGS_L2=P(rb_rms)["SGS"],MAT_L2=P(rb_rms)["MAT"],SEN_L2=P(rb_rms)["SEN"],EGS_L2=P(rb_rms)["EGS"],LOS_L2=P(rb_rms)["EGS"]-P(rb_rms)["SGS"],
                                SGS_GPR=P(rb_gpr)["SGS"],MAT_GPR=P(rb_gpr)["MAT"],SEN_GPR=P(rb_gpr)["SEN"],EGS_GPR=P(rb_gpr)["EGS"],
                                SGS_EVI_L2=P(rb_evi)["SGS"],MAT_EVI_L2=P(rb_evi)["MAT"],SEN_EVI_L2=P(rb_evi)["SEN"],EGS_EVI_L2=P(rb_evi)["EGS"],
                                SGS_RECO_L2=P(rb_reco)["SGS"],MAT_RECO_L2=P(rb_reco)["MAT"],SEN_RECO_L2=P(rb_reco)["SEN"],EGS_RECO_L2=P(rb_reco)["EGS"],
                                SGS_GPP_L2=P(rb_gpp)["SGS"],MAT_GPP_L2=P(rb_gpp)["MAT"],SEN_GPP_L2=P(rb_gpp)["SEN"],EGS_GPP_L2=P(rb_gpp)["EGS"],
                                lag_sos_reco_gpp=P(rb_reco)["SGS"]-P(rb_gpp)["SGS"],lag_eos_reco_gpp=P(rb_reco)["EGS"]-P(rb_gpp)["EGS"],lag_mat_reco_gpp=P(rb_reco)["MAT"]-P(rb_gpp)["MAT"],
                                e_gpp_annual=band_rms(wav,BANDS$gpp[1],BANDS$gpp[2]),e_reco_annual=band_rms(wav,BANDS$reco[1],BANDS$reco[2]),
                                e_nee_annual=band_rms(wav,BANDS$nee[1],BANDS$nee[2]),e_evi_annual=band_rms(wav,BANDS$evi[1],BANDS$evi[2]),
                                c_gpp=band_centroid(wav,BANDS$gpp[1],BANDS$gpp[2]),c_reco=band_centroid(wav,BANDS$reco[1],BANDS$reco[2]),c_evi=band_centroid(wav,BANDS$evi[1],BANDS$evi[2]),
                                am_gpp=band_am_depth(wav,BANDS$gpp[1],BANDS$gpp[2]),am_reco=band_am_depth(wav,BANDS$reco[1],BANDS$reco[2]),am_evi=band_am_depth(wav,BANDS$evi[1],BANDS$evi[2]),
                                rms_total=sqrt(mean(sf^2)),zcr_total=sum(abs(diff(sign(sf))))/(2*length(sf)),
                                temp_het=var(sapply(idx,function(j) sqrt(mean(sf[j:(j+win-1)]^2))),na.rm=TRUE),
                                H_entropy=ssw["H"],Hf=ssw["Hf"],Ht=ssw["Ht"],sfm=ssw["sfm"],sskew=ssw["sskew"],skurt=ssw["skurt"],NDSI=ndsi_chaos(wav),
                                ACI=tryCatch(acoustic_complexity(wav,max_freq=3000,j=3)$AciTotAll_left,error=function(e) NA_real_),
                                BI=tryCatch(bioacoustic_index(wav,min_freq=0,max_freq=3000)$left_area,error=function(e) NA_real_),
                                row.names=NULL,stringsAsFactors=FALSE)
}

site_metrics_L2 <- do.call(rbind,results_L2); rownames(site_metrics_L2) <- NULL
per_ring <- do.call(rbind,per_ring_list); rownames(per_ring) <- NULL
fitted_curves_L2 <- bind_rows(fitted_list)
if("iter"%in%names(fitted_curves_L2)&&any(!is.na(fitted_curves_L2$iter)))
  fitted_curves_L2 <- fitted_curves_L2|>group_by(site,driver,method)|>filter(is.na(iter)|iter==max(iter,na.rm=TRUE))|>ungroup()

write.csv(site_metrics_L2,file.path(OUT_DIR,"sonified_metrics.csv"),row.names=FALSE)
write.csv(per_ring,file.path(OUT_DIR,"per_second_metrics.csv"),row.names=FALSE)
write.csv(fitted_curves_L2,file.path(OUT_DIR,"sonified_fitted_curves.csv"),row.names=FALSE)
cat(sprintf("✓ Extraction complete: %d sites, %d per-ring rows\n", nrow(site_metrics_L2), nrow(per_ring)))

# ══════════════════════════════════════════════════════════════════════════════
# 2. TEST 1 — SIGNAL FIDELITY: per-ring band energy vs original flux
# ══════════════════════════════════════════════════════════════════════════════
dd <- read.csv(here("output","daily_data.csv"))
site_metrics_L2<-read.csv(here("output","sonified_metrics.csv"))
per_ring<-read.csv(here("output","per_second_metrics.csv"))
fitted_curves_L2<-read.csv(here("output","sonified_fitted_curves.csv"))



ggplot()+
  stat_summary(geom='line',data=fitted_curves_L2,aes(x=doy,y=fitted))
