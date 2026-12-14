# Run inside an exported bundle: Rscript report.R /absolute/path/to/bundle
args<-commandArgs(trailingOnly=TRUE);stopifnot(length(args)==1L)
b<-normalizePath(args[1]);Sys.setenv(MF15_FUNCTIONS_ONLY=1)
source(file.path(b,"run.R"));manifest<-mf15_verify(b,all=TRUE)
m45_require(c("posterior","jsonlite","ggplot2"))
jobs<-read.csv(file.path(b,"design.csv"));refs<-read.csv(file.path(b,"references.csv"))
fits<-list();estimates<-diagnostics<-attempts<-daily<-date_scores<-nowcasts<-list()
done<-vapply(jobs$job,function(i)file.exists(file.path(b,"results",sprintf("job_%04d",i),"summary.rds")),logical(1))
datasets<-unique(jobs$dataset[done])
if(!length(datasets))stop("No completed new fits; run status to inspect the prepared grid")
add_fit<-function(f,dataset,scenario,seed,arm,study) {
  meta<-data.frame(dataset=dataset,scenario=scenario,seed=seed,arm=arm,study=study)
  z<-f$bands;z$reliable<-f$diagnostic$reliable
  if(arm=="original_R7") {
    k<-z$band=="1-7";z$supported[k]<-FALSE;z[k,c("estimate","lower","upper","mcse_median")]<-NA_real_
    reference<-readRDS(file.path(b,"inputs",paste0(dataset,"_estimated_corrected.rds")))
    ix<-0:160 %in% m45_bands[["1-7"]]
    z$truth[k]<-weighted.mean(reference$truth[ix],reference$weights[ix])
  }
  id<-paste(dataset,arm);estimates[[id]]<<-cbind(meta[rep(1,nrow(z)),],z,row.names=NULL)
  dz<-f$daily
  if(arm=="original_R7")dz[dz$day<=7,c("median","lower","upper")]<-NA_real_
  dz$reliable<-f$diagnostic$reliable
  daily[[id]]<<-cbind(meta[rep(1,nrow(dz)),],dz,row.names=NULL)
  diagnostics[[id]]<<-cbind(meta,f$diagnostic[,setdiff(names(f$diagnostic),names(meta)),drop=FALSE],row.names=NULL)
  attempts[[id]]<<-cbind(meta[rep(1,nrow(f$attempts)),],f$attempts[,setdiff(names(f$attempts),names(meta)),drop=FALSE],row.names=NULL)
}
for(i in which(done)) {
  j<-jobs[i,];f<-readRDS(file.path(b,"results",sprintf("job_%04d",j$job),"summary.rds"))
  stopifnot(identical(f$data_hash,unname(manifest$hashes[j$json])),identical(f$fitter_hash,unname(manifest$hashes["run.R"])),
    identical(f$job,jobs[i,,drop=FALSE]))
  add_fit(f,j$dataset,j$scenario,j$seed,j$arm,"new")
  p<-readRDS(file.path(b,j$input));val<-readRDS(file.path(b,"validation",paste0(j$dataset,".rds")))
  nowcasts[[i]]<-data.frame(dataset=j$dataset,scenario=j$scenario,seed=j$seed,arm=j$arm,
    reliable=f$diagnostic$reliable,actual_future_reports=val$actual_future_reports,
    expected_future_reports=f$dates$expected_future_reports,
    parameter_mcse=f$dates$future_reports_parameter_mcse)
  if(!j$known_date) {
    dates<-f$dates$rows;names(dates)[names(dates)=="day"]<-"report_day"
    z<-merge(val$cases,dates,by=c("group","report_day"),all.x=TRUE,sort=FALSE)
    stopifnot(nrow(z)==nrow(val$cases),!anyNA(z$estimate),!anyDuplicated(z$ind_id))
    # This join is performed after inference. Held-out truth only scores dates.
    error<-z$estimate-z$true_infection_day
    vday<-p$data$vaccination_day[z$group];actual_post<-z$true_infection_day>vday
    early<-z$report_day>vday & z$report_day<=vday+14
    covered<-z$lower<=z$true_infection_day & z$upper>=z$true_infection_day
    date_scores[[i]]<-data.frame(dataset=j$dataset,scenario=j$scenario,seed=j$seed,arm=j$arm,
      reliable=f$diagnostic$reliable,n_cases=nrow(z),mean_error_days=mean(error),mae_days=mean(abs(error)),
      rmse_days=sqrt(mean(error^2)),coverage90=mean(covered),
      mean_interval_days=mean(z$upper-z$lower),parameter_draws=f$dates$parameter_draws,
      post_vax_brier=mean((z$probability_post_vax-actual_post)^2),
      post_vax_probability_error=mean(z$probability_post_vax-actual_post),
      n_reports_within14d_after_vax=sum(early),
      early_mae_days=if(any(early))mean(abs(error[early])) else NA_real_,
      early_coverage90=if(any(early))mean(covered[early]) else NA_real_,
      early_post_vax_brier=if(any(early))mean((z$probability_post_vax[early]-actual_post[early])^2) else NA_real_)
  }
}
for(i in which(refs$dataset %in% datasets)) {
  j<-refs[i,];f<-readRDS(file.path(b,j$path));stopifnot(f$data_hash==j$original_data_hash)
  add_fit(f,j$dataset,j$scenario,j$seed,j$arm,"previous benchmark")
}
bind_fill<-function(xs) {
  columns<-unique(unlist(lapply(xs,names)))
  do.call(rbind,lapply(xs,function(z){for(nm in setdiff(columns,names(z)))z[[nm]]<-NA;z[columns]}))
}
estimates<-bind_fill(estimates);diagnostics<-bind_fill(diagnostics);attempts<-bind_fill(attempts);daily<-bind_fill(daily)
estimates$scoreable<-estimates$supported & estimates$reliable
estimates$error<-ifelse(estimates$scoreable,estimates$estimate-estimates$truth,NA_real_)
estimates$covered<-ifelse(estimates$scoreable,estimates$lower<=estimates$truth & estimates$upper>=estimates$truth,NA)
estimates$width<-estimates$upper-estimates$lower
split_key<-function(z,vars)interaction(z[vars],drop=TRUE,lex.order=TRUE)
summary<-do.call(rbind,lapply(split(estimates,split_key(estimates,c("scenario","arm","band"))),function(z){
  k<-z$scoreable;n<-sum(k)
  data.frame(z[1,c("scenario","arm","band")],n_planned=20L,n_completed=nrow(z),n_valid=n,
    bias=if(n)mean(z$error[k]) else NA_real_,bias_mcse=if(n>1)sd(z$error[k])/sqrt(n) else NA_real_,
    rmse=if(n)sqrt(mean(z$error[k]^2)) else NA_real_,coverage90=if(n)mean(z$covered[k]) else NA_real_,
    median_width=if(n)median(z$width[k]) else NA_real_,row.names=NULL)
}))
# Wilson intervals convey the limited precision of 20-seed coverage estimates.
summary$coverage_lower<-summary$coverage_upper<-NA_real_
k<-summary$n_valid>0;n<-summary$n_valid[k];pp<-summary$coverage90[k];zz<-qnorm(.975)
centre<-(pp+zz^2/(2*n))/(1+zz^2/n);half<-zz*sqrt(pp*(1-pp)/n+zz^2/(4*n^2))/(1+zz^2/n)
summary$coverage_lower[k]<-pmax(0,centre-half);summary$coverage_upper[k]<-pmin(1,centre+half)
comparisons<-data.frame(new=c("estimated_corrected","estimated_corrected","true_corrected","estimated_corrected","estimated_corrected","true_corrected"),
  reference=c("true_corrected","estimated_complete","true_complete","IR","II","IR"))
paired<-list();score<-estimates[estimates$scoreable,]
for(i in 1:nrow(comparisons)) {
  a<-comparisons$new[i];r<-comparisons$reference[i]
  z<-merge(score[score$arm==a,],score[score$arm==r,],by=c("dataset","scenario","seed","band"),suffixes=c("_new","_ref"))
  if(!nrow(z))next
  stopifnot(max(abs(z$truth_new-z$truth_ref))<1e-10)
  paired[[i]]<-do.call(rbind,lapply(split(z,split_key(z,c("scenario","band"))),function(q){
    n<-nrow(q);delta<-q$error_new-q$error_ref;absolute<-abs(q$error_new)-abs(q$error_ref)
    data.frame(new_arm=a,reference_arm=r,q[1,c("scenario","band")],n_paired=n,
      mean_error_change=mean(delta),error_change_mcse=if(n>1)sd(delta)/sqrt(n) else NA_real_,
      absolute_error_change=mean(absolute),absolute_error_change_mcse=if(n>1)sd(absolute)/sqrt(n) else NA_real_,
      median_width_ratio=median(q$width_new/q$width_ref),coverage_change=mean(q$covered_new-q$covered_ref),row.names=NULL)
  }))
}
contrasts<-if(length(paired))do.call(rbind,paired) else data.frame()
date_scores<-if(length(date_scores))do.call(rbind,date_scores) else data.frame()
nowcasts<-do.call(rbind,nowcasts);status<-mf15_status(b)
report<-file.path(b,"report");dir.create(report,showWarnings=FALSE)
for(nm in c("estimates","diagnostics","attempts","summary","contrasts","date_scores","nowcasts","status"))
  write.csv(get(nm),file.path(report,paste0(nm,".csv")),row.names=FALSE)
con<-gzfile(file.path(report,"daily-ve.csv.gz"),"wt");write.csv(daily,con,row.names=FALSE);close(con)
# Label panels and report n explicitly, including for partial/pilot reports.
plotdata<-summary[summary$band %in% c("1-7","8-14","15+","90+") & summary$n_valid>0,]
plotdata$band<-factor(plotdata$band,levels=c("1-7","8-14","15+","90+"))
plotdata$panel<-factor(paste0(ifelse(plotdata$scenario=="waning","A. ","B. "),gsub("_"," ",plotdata$scenario)))
plotdata$arm<-factor(plotdata$arm,
  levels=c("estimated_corrected","estimated_complete","true_corrected","true_complete","IR","II","original_R7"),
  labels=c("Estimated + window","Estimated complete","True + window","True complete","Earlier IR","Earlier II","Earlier R7"))
g<-ggplot2::ggplot(plotdata,ggplot2::aes(band,100*bias,colour=arm,group=arm))+
  ggplot2::geom_hline(yintercept=0,colour="grey70")+ggplot2::geom_line(na.rm=TRUE)+ggplot2::geom_point()+
  ggplot2::facet_wrap(~panel)+ggplot2::labs(x="Days since vaccination",y="VE error (percentage points)",colour="Model",
    title=if(status$completed<160)"Partial comparison — not a 40-simulation validation" else "MF-08: reporting-window comparison",
    subtitle=paste(status$completed,"of 160 new fits completed; see summary.csv for n per comparison"))+
  ggplot2::guides(colour=ggplot2::guide_legend(nrow=2,byrow=TRUE))+
  ggplot2::theme_bw()+ggplot2::theme(legend.position="bottom")
ggplot2::ggsave(file.path(report,"ve-error.png"),g,width=11,height=6,dpi=150)
files<-list.files(report,full.names=TRUE);files<-files[basename(files)!="report-manifest.csv"]
write.csv(data.frame(file=basename(files),md5=unname(tools::md5sum(files))),file.path(report,"report-manifest.csv"),row.names=FALSE)
cat("Report saved to",report,"\n");print(status)
