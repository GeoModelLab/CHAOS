suppressMessages({library(dplyr); library(phenofit)})
repo <- Sys.getenv("CHAOS_REPO", "."); L <- readLines(file.path(repo,"script/Sonification_analysis.R"))
eval(parse(text=L[36])); eval(parse(text=L[85:104]))
ring_doy <- (seq_len(60)-0.5)*(365/60)
cl <- read.csv(file.path(repo,"output/standard_metrics.csv")); ac <- read.csv(file.path(repo,"output/sonified_metrics.csv"))
go <- function(tag, f){
  pr <- read.csv(f); out <- t(sapply(cl$site, function(s){ x <- pr[pr$site==s,]; x <- x[order(x$second),]; r <- rep(NA,60); r[x$second] <- x$rms; run_phenofit(r,ring_doy,invert_auto=FALSE)$pheno }))
  if(tag=="A"){ d <- out - as.matrix(ac[match(cl$site,ac$site),c("SGS_L2","MAT_L2","SEN_L2","EGS_L2")]); cat("A vs stored sonified dates: exact",sum(d==0,na.rm=T),"/60  within1",sum(abs(d)<=1,na.rm=T)," max",max(abs(d),na.rm=T),"\n") }
  res <- list()
  for(ph in c("SGS","MAT","SEN","EGS")) for(v in c("","gpp","reco","nee")){ d <- out[,ph]-cl[[paste0(ph,v)]]; d <- d[is.finite(d)]
    res[[length(res)+1]] <- data.frame(run=tag,phase=ph,driver=ifelse(v=="","EVI",toupper(v)),n=length(d),n_pos=sum(d>0),median=median(d),p=binom.test(sum(d>0),sum(d!=0))$p.value) }
  r <- bind_rows(res); write.csv(r,paste0("dep_",tag,".csv"),row.names=FALSE); write.csv(data.frame(site=cl$site,out),paste0("sdates_",tag,".csv"),row.names=FALSE); r }
args <- commandArgs(TRUE); r <- go(args[1],args[2]); print(r[r$driver=="EVI",])
