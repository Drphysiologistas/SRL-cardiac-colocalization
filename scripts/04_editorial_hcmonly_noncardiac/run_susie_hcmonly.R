suppressMessages({library(coloc); library(susieR); library(data.table)})
BASE <- path.expand("~/workspace/research/srl-conjecture-protocol")
OUT <- file.path(BASE,"data/editorial_fixes"); TAB <- file.path(BASE,"results/tables")
cat("R",R.version.string,"susieR",as.character(packageVersion("susieR")),"coloc",as.character(packageVersion("coloc")),"\n")
# HCM-only: 5,900 cases / 68,359 controls (Tadros 2025); s = case fraction
N <- list(HCMonly=74259, LV=382, muscle=702); S <- list(HCMonly=5900/74259)
TYPE <- list(HCMonly="cc", LV="quant", muscle="quant")
targets <- c("4206754_TC_T","4207285_T_C","4208172_T_C"); tn <- c("rs58255304","rs9924822","rs889807")
cs_rows<-list(); coloc_rows<-list(); pip_rows<-list()
for (b in c("LV","muscle")) {
  a<-"HCMonly"; pair<-paste0(a,"x",b); cat("\n===",pair,"===\n")
  da<-fread(file.path(OUT,sprintf("pair_%s_%s_%s.tsv",a,b,a))); db<-fread(file.path(OUT,sprintf("pair_%s_%s_%s.tsv",a,b,b)))
  ld_dt<-as.data.table(read.csv(gzfile(file.path(OUT,sprintf("pair_%s_%s_LD.csv.gz",a,b))),check.names=FALSE))
  LD<-as.matrix(ld_dt[,-1]); rownames(LD)<-ld_dt[[1]]; colnames(LD)<-ld_dt[[1]]
  stopifnot(identical(rownames(LD),da$snp), identical(da$snp,db$snp))
  mk<-function(d,name){x<-list(beta=d$beta,varbeta=d$se^2,snp=d$snp,position=d$pos,type=TYPE[[name]],N=N[[name]],MAF=pmin(d$ld_af,1-d$ld_af),LD=LD); if(name=="HCMonly") x$s<-S[[name]]; x}
  fits<-list()
  for (nm in c(a,b)) {
    d<-if(nm==a) da else db; fit<-runsusie(mk(d,nm),L=10,coverage=0.95); fits[[nm]]<-fit
    saveRDS(fit,file.path(OUT,sprintf("susie_fit_%s_%s.rds",pair,nm)))
    cat(nm,"converged",fit$converged,"nCS",length(fit$sets$cs),"sizes",paste(lengths(fit$sets$cs),collapse=","),"\n")
    for (ti in seq_along(targets)) cat(" ",tn[ti],if(targets[ti] %in% d$snp) sprintf("PIP=%.4f",fit$pip[targets[ti]]) else "ABSENT","\n")
    pip_rows[[paste(pair,nm)]]<-data.table(pair=pair,dataset=nm,snp=d$snp,pos=d$pos,rsid=d$rsid,beta=d$beta,se=d$se,z=d$beta/d$se,pip=fit$pip[d$snp])
    if (length(fit$sets$cs)) for (ci in seq_along(fit$sets$cs)) { idx<-fit$sets$cs[[ci]]
      cs_rows[[paste(pair,nm,ci)]]<-data.table(pair=pair,dataset=nm,cs=names(fit$sets$cs)[ci],size=length(idx),pos_min=min(d$pos[idx]),pos_max=max(d$pos[idx]),top_snp=d$snp[idx][which.max(fit$pip[d$snp[idx]])],top_rsid=d$rsid[idx][which.max(fit$pip[d$snp[idx]])],top_pip=max(fit$pip[d$snp[idx]]),contains_rs58255304=targets[1]%in%d$snp[idx],contains_rs9924822=targets[2]%in%d$snp[idx],contains_rs889807=targets[3]%in%d$snp[idx],cs_snps=paste(d$snp[idx],collapse=";")) }
  }
  for (p12 in c(1e-5,5e-6,1e-6)) { res<-coloc.susie(fits[[a]],fits[[b]],p1=1e-4,p2=1e-4,p12=p12); print(res$summary)
    if (nrow(res$summary) && "PP.H4.abf" %in% names(res$summary)) { s<-as.data.table(res$summary); s[,`:=`(pair=pair,p12=p12)]; coloc_rows[[paste(pair,p12)]]<-s } }
}
fwrite(rbindlist(cs_rows,fill=TRUE),file.path(TAB,"susie_credible_sets_hcmonly.tsv"),sep="\t")
fwrite(rbindlist(pip_rows,fill=TRUE),file.path(OUT,"susie_pips_hcmonly.tsv"),sep="\t")
fwrite(rbindlist(coloc_rows,fill=TRUE),file.path(TAB,"susie_coloc_hcmonly.tsv"),sep="\t")
cat("DONE\n"); print(rbindlist(coloc_rows,fill=TRUE))
