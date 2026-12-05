# Controllo di riproducibilita' per la revisione iScience. Lanciare da RStudio con CHAOS.Rproj aperto:
#   source("checks/check_env.R")
# Scrive tutto in checks/out/ e non modifica nessun altro file.
suppressMessages({library(dplyr); library(phenofit); library(tuneR); library(soundecology)})
dir.create("checks/out", showWarnings=FALSE, recursive=TRUE)
sink("checks/out/sessionInfo.txt"); print(sessionInfo()); cat("\nphenofit", as.character(packageVersion("phenofit")), "\nsoundecology", as.character(packageVersion("soundecology")), "\nseewave", as.character(packageVersion("seewave")), "\ntuneR", as.character(packageVersion("tuneR")), "\n"); sink()

# 1. ACI: valori salvati contro ricalcolo a 3000 Hz e a 1200 Hz (3 siti, 60 secondi)
st <- read.csv("output/per_second_metrics.csv"); res <- list()
for(s in c("CA-Oas","IT-Col","US-Pfa")){
  w <- readWave(file.path("data","wav",paste0(s,".wav"))); sr <- w@samp.rate
  for(r in 1:60){ i1 <- (r-1)*sr+1; i2 <- min(length(w@left), r*sr); seg <- Wave(left=w@left[i1:i2], samp.rate=sr, bit=w@bit)
    a3 <- tryCatch(acoustic_complexity(seg,max_freq=3000,j=.2)$AciTotAll_left,error=function(e) NA)
    a1 <- tryCatch(acoustic_complexity(seg,max_freq=1200,j=.2)$AciTotAll_left,error=function(e) NA)
    res[[length(res)+1]] <- data.frame(site=s,second=r,aci_3000=a3,aci_1200=a1,stored=st$aci[st$site==s & st$second==r][1]) } }
res <- bind_rows(res); write.csv(res,"checks/out/aci_check.csv",row.names=FALSE)
cat(sprintf("ACI: max |stored - 3000Hz| = %.4g ; max |stored - 1200Hz| = %.4g\n", max(abs(res$stored-res$aci_3000),na.rm=TRUE), max(abs(res$stored-res$aci_1200),na.rm=TRUE)))

# 2. Date fenologiche classiche: ricalcolo con le impostazioni di Flux_analysis.R contro standard_metrics.csv
files <- list.files(file.path("data","fluxes"), pattern="\\.csv$", full.names=TRUE)
raw <- bind_rows(lapply(files, function(f){ d <- read.csv(f); names(d) <- tolower(names(d)); if("pixel"%in%names(d)) d <- rename(d, site=pixel)
  d %>% transmute(site=as.character(site),doy=as.integer(doy),gpp=gpp_mean,reco=reco_mean,nee=nee_mean,evi=evi_mean)}))
dd <- raw %>% group_by(site,doy) %>% summarise(GPP=mean(gpp,na.rm=TRUE),RECO=mean(reco,na.rm=TRUE),NEE=mean(nee,na.rm=TRUE),EVI=first(evi[!is.na(evi)]),.groups="drop")
fit1 <- function(vals, doys){ rng <- range(vals,na.rm=TRUE); y <- (vals-rng[1])/diff(rng)
  inp <- check_input(as.Date("2000/12/31")+doys,y,rep(1,length(y)),rep("good",length(y)),365L,FALSE,maxgap=30L,alpha=.02,wmin=.2)
  brk <- tryCatch(season(inp,rFUN="smooth_wWHIT",wFUN="wBisquare",lambda=NULL,r_min=0,r_max=.2,calendarYear=TRUE),error=function(e) NULL); if(is.null(brk)) return(rep(NA,4))
  ft <- tryCatch(curvefits(inp,brk,options=list(methods=c("Klos"),wFUN="wBisquare",maxExtendMonth=12,minExtendMonth=1,minPercValid=.1)),error=function(e) NULL); if(is.null(ft)) return(rep(NA,4))
  pd <- tryCatch(get_pheno(ft,IsPlot=FALSE)$doy$Klos,error=function(e) NULL); if(is.null(pd)) return(rep(NA,4))
  sapply(c("UD","SD","DD","RD"), function(n) mean(pd[[n]],na.rm=TRUE)) }
ref <- read.csv("output/standard_metrics.csv")
cols <- c("SGS","MAT","SEN","EGS","SGSgpp","MATgpp","SENgpp","EGSgpp","SGSreco","MATreco","SENreco","EGSreco","SGSnee","MATnee","SENnee","EGSnee")
out <- t(sapply(ref$site, function(s){ d <- dd[dd$site==s,]; d <- d[order(d$doy),]; c(fit1(d$EVI,d$doy),fit1(d$GPP,d$doy),fit1(d$RECO,d$doy),fit1(-d$NEE,d$doy)) }))
colnames(out) <- cols; dif <- out - as.matrix(ref[,cols]); rownames(dif) <- ref$site
write.csv(data.frame(site=ref$site,out),"checks/out/dates_rerun.csv",row.names=FALSE); write.csv(dif,"checks/out/dates_diff.csv")
cat(sprintf("Date: identiche %d/240 ; entro 1 giorno %d/240 ; scarto massimo %.0f\n", sum(dif==0,na.rm=TRUE), sum(abs(dif)<=1,na.rm=TRUE), max(abs(dif),na.rm=TRUE)))
cat("Fatto: risultati in checks/out/\n")
