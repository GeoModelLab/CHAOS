suppressMessages({library(phenofit); library(jsonlite)})
wFUN <- "wBisquare"; rFUN <- "smooth_wWHIT"
ring_doy <- (seq_len(60)-0.5)*(365/60)
args <- commandArgs(TRUE); pr <- read.csv(args[1]); out <- list()
for (s in unique(pr$site)) {
  x <- pr[pr$site==s,]; x <- x[order(x$second),]; v <- rep(NA,60); v[x$second] <- x$rms
  rng <- range(v,na.rm=TRUE); y <- (v-rng[1])/diff(rng)
  dn <- data.frame(t=as.Date("2000/12/31")+round(ring_doy),y=y,w=1,QC_flag="good")
  inp <- check_input(dn$t,dn$y,dn$w,dn$QC_flag,60L,FALSE,maxgap=15L,alpha=.02,wmin=.02)
  brk <- season(inp,rFUN=rFUN,wFUN=wFUN,r_min=0,r_max=0.2,calendarYear=FALSE)
  ft <- curvefits(inp,brk,options=list(methods=c("Klos"),wFUN=wFUN,maxExtendMonth=12,minExtendMonth=1,minPercValid=.1))
  lp <- get_pheno(ft,IsPlot=FALSE); pd <- lp$doy$Klos
  m <- ft[[1]]$model$Klos
  out[[s]] <- list(y=y, inp_y=inp$y, inp_w=inp$w, ylu=inp$ylu, t=as.numeric(inp$t-as.Date("2000-01-01")),
     dt=lapply(brk$dt,as.character), nseason=nrow(brk$dt), rough=as.numeric(unlist(brk$fit[,ncol(brk$fit),with=FALSE])),
     tout=m$tout, z1=m$zs[[1]], z2=m$zs[[length(m$zs)]], niter=length(m$zs), w2=m$ws[[length(m$ws)]], par=as.numeric(m$par), fit_t=ft[[1]]$data$t,
     dates=c(UD=mean(pd$UD),SD=mean(pd$SD),DD=mean(pd$DD),RD=mean(pd$RD)), nrowpd=nrow(pd))
}
write_json(out,args[2],digits=NA,auto_unbox=TRUE)
cat("date.origin:",as.character(phenofit:::date.origin),"\n"); print(phenofit:::.options$fitting[c("iters","use.rough","use.y0","wmin","methods")]); print(args(phenofit:::curvefit)); print(phenofit:::D1.fFIT); print(phenofit:::get_extentI)
