#Figure 2

rm(list=ls())

library(here); library(seewave); library(tuneR); library(dplyr)

OUT_DIR <- here("output");

dd <- read.csv(here("output","daily_data.csv"))
ranges <- read.csv(here("data","fluxes_ranges_multisite.csv"))
BANDS <- list(nee=c(27.5,55), gpp=c(55,110), reco=c(220,330), evi=c(440,880))
freq_in_band <- function(val, vmin, vmax, lo, hi, inverse=FALSE){
  f <- pmin(pmax((val-vmin)/(vmax-vmin),0),1); if(inverse) f <- 1-f
  lo + f*(hi-lo) }

wav_dir <- here("data","wav")

site_name<-'CA-Oas'
panel_tag<-"A"
site_raw <- read.csv(file.path(here("data","fluxes"), paste0(site_name,".csv")))
names(site_raw) <- tolower(names(site_raw))
if("pixel" %in% names(site_raw) && !"site" %in% names(site_raw)) site_raw <- dplyr::rename(site_raw, site=pixel)

# ── simplified: mean only, no error bars ─────────────────────────────────────
mk_ring_points <- function(daily_vals, vmin, vmax, lo, hi, inverse=FALSE, doy){
  ring <- pmin(60, floor((doy-1)/(365/60))+1)
  m  <- tapply(daily_vals, ring, mean, na.rm=TRUE)
  rid <- as.integer(names(m))
  time_ring <- (rid-0.5)*(365/60)/365*60
  f_mean <- freq_in_band(m, vmin, vmax, lo, hi, inverse)
  data.frame(time=time_ring, f_mean=f_mean/1000)
}

draw_spec_overlay <- function(site_name, panel_tag, show_ylab=TRUE){
  wav_path <- list.files(wav_dir, pattern=paste0("^",site_name,"\\.wav$"), full.names=TRUE)
  if(length(wav_path)==0) return(invisible(NULL))
  wav <- readWave(wav_path[1]); if(wav@stereo) wav <- mono(wav,"left")
  daily <- dd |> filter(site==site_name) |> arrange(doy)
  
  gpp_pts  <- mk_ring_points(daily$GPPmean,  ranges$GPP_min_h,  ranges$GPP_max_h,  BANDS$gpp[1],  BANDS$gpp[2],  inverse=TRUE,  doy=daily$doy)
  reco_pts <- mk_ring_points(daily$RECOmean, ranges$RECO_min_h, ranges$RECO_max_h, BANDS$reco[1], BANDS$reco[2], inverse=FALSE, doy=daily$doy)
  evi_pts  <- mk_ring_points(daily$EVImean,  ranges$EVI_min_d,  ranges$EVI_max_d,  BANDS$evi[1],  BANDS$evi[2],  inverse=FALSE, doy=daily$doy)
  nee_pts  <- mk_ring_points(daily$NEEmean,  ranges$NEE_min_h,  ranges$NEE_max_h,  BANDS$nee[1],  BANDS$nee[2],  inverse=FALSE, doy=daily$doy)
  
  seewave::spectro(wav, wl=1024, ovlp=75, wn="hanning", flim=c(0,1.2), scale=FALSE, grid=FALSE,
                   collevels=seq(-65,0,1), palette=temp.colors,
                   main="", xlab="", axisX=FALSE, tlab='',
                   ylab=if(show_ylab) "frequency (kHz)" else "", cexlab=1.8, cexaxis = 1.3, fastdisp=T)
  
  #mtext(panel_tag, side=3, line=1.5, adj=-0.1, cex=2, font=1)
  mtext(site_name, side=3, line=0.2, adj=.5, cex=1.5, font=1, col="black")
  
  for(pts in list(gpp_pts, reco_pts, evi_pts)){
    points(pts$time, pts$f_mean, pch=21, cex=1, bg="black", col="white", lwd=.3)
  }
  
  dur <- length(wav@left)/wav@samp.rate
  for(b in names(BANDS)){
    col_key <- switch(b,  gpp="GPP", reco="RECO", evi="EVI")
    rect(0, BANDS[[b]][1]/1000, dur, BANDS[[b]][2]/1000, border="black", lwd=1.3, lty=2)
    text(dur*1.01, mean(BANDS[[b]])/1000, col_key, col="black", cex=1.3, font=1, adj=0, xpd=NA)
  }
  
  arrows(x0=dur*0.2, y0=1, x1=dur*0.50, y1=.6, length=0.08, angle=25, col="black", lwd=1)
  text(dur*0.17, 1.1, "NEE spillover into\n GPP and RECO bands", col='black', cex=1.5, font=3, pos=1)
  
  axis(1, at=seq(0,60,10), labels=seq(0,60,10), line=0, cex.axis=1.4)
  month_starts_doy <- c(1,32,60,91,121,152,182,213,244,274,305,335,366)
  month_lab <- c("Jan","Feb","Mar","Apr","May","Jun","Jul","Aug","Sep","Oct","Nov","Dec","")
  month_s <- month_starts_doy/365*60
  axis(1, at=month_s, labels=month_lab, line=2.9, tick=TRUE, cex.axis=1.4, col.axis="black")
  mtext("Time (second and month)", side=1.3, line=5.4, cex=1.2, col="black")
}
# canvas più grande, per dare margine di manovra ai font ingranditi
png(file.path(OUT_DIR,"Figure_2.png"), width=3000, height=1850, res=240)
layout(matrix(c(0,1,2,0, 3,3,4,4), nrow=2, byrow=TRUE), heights=c(0.09,0.91))

# colorbar
par(mar=c(2.5,1,1,1))
db_seq <- seq(-65, 0, length.out=100)
image(x=db_seq, y=1, z=matrix(db_seq, ncol=1), col=temp.colors(100), axes=FALSE, xlab="", ylab="")
axis(1, at=seq(-65,0,11), labels=seq(-65,0,11), cex.axis=1.1)
mtext("Relative amplitude (dB, 0 = loudest)", side=1, line=2.4, cex=1.05)

# legenda punti
par(mar=c(0,0,0,0))
plot.new()
legend("center", pch=21, pt.bg="black", col="white", pt.cex=2.4,
       legend="original data (mean per second)", bty="n", cex=1.7, horiz=TRUE)

# margini più larghi: top per titolo più grande, left per y-label più grande,
# bottom per i due assi x (secondi + mesi) più grandi
par(mar=c(7,5.5,4,2.6))
draw_spec_overlay("CA-Oas", "A", show_ylab=TRUE)
par(mar=c(7,3,4,3.6))
draw_spec_overlay("FR-Fon", "B", show_ylab=FALSE)
dev.off()

