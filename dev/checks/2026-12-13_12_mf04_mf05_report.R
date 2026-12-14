# Portable reporting: Rscript report.R <prepared-bundle>
args<-commandArgs(trailingOnly=TRUE)
if(length(args)!=1L)stop("Usage: Rscript report.R <bundle>")
bundle<-normalizePath(args[1],mustWork=TRUE)
Sys.setenv(MF45_FUNCTIONS_ONLY="1");source(file.path(bundle,"run.R"))
m45_require(c("posterior","jsonlite","ggplot2","scales"))
invisible(m45_verify(bundle,all=TRUE))
jobs<-read.csv(file.path(bundle,"design.csv"))
paths<-file.path(bundle,"results",sprintf("job_%04d",jobs$job),"summary.rds")
available<-file.exists(paths);status<-m45_status(bundle)
out<-file.path(bundle,"report");dir.create(out,showWarnings=FALSE)
jsonlite::write_json(status,file.path(out,"status.json"),pretty=TRUE,dataframe="rows")
write.csv(jobs[!available,],file.path(out,"missing-jobs.csv"),row.names=FALSE)
if(!any(available))stop("No completed fits. Missing-job list and status have been written.")
fits<-lapply(paths[available],readRDS);jj<-jobs[available,]
manifest<-readRDS(file.path(bundle,"manifest.rds"))
for(i in seq_along(fits)) {
  f<-fits[[i]];j<-jj[i,,drop=FALSE]
  stopifnot(identical(f$job,jobs[jobs$job==j$job,,drop=FALSE]),
    identical(f$data_hash,unname(manifest$hashes[j$json])),
    identical(f$fitter_hash,unname(manifest$hashes["run.R"])),
    f$diagnostic$job==j$job)
}
add_id<-function(i,tab) {
  base<-jj[rep(i,nrow(tab)),c("job","dataset","scenario","seed","censor","model")]
  rownames(base)<-NULL;rownames(tab)<-NULL;cbind(base,tab)
}
estimates<-do.call(rbind,lapply(seq_along(fits),function(i){
  z<-add_id(i,fits[[i]]$bands);z$reliable<-fits[[i]]$diagnostic$reliable;z
}))
diagnostics<-do.call(rbind,lapply(fits,`[[`,"diagnostic"))
attempts<-do.call(rbind,lapply(fits,`[[`,"attempts"))
estimates$scoreable<-estimates$supported & estimates$reliable
estimates$error<-ifelse(estimates$scoreable,estimates$estimate-estimates$truth,NA_real_)
estimates$covered<-ifelse(estimates$scoreable,estimates$lower<=estimates$truth & estimates$upper>=estimates$truth,NA)
estimates$width<-estimates$upper-estimates$lower
split_key<-function(x,vars)interaction(x[vars],drop=TRUE,lex.order=TRUE)
summarize_group<-function(z) {
  valid<-z$scoreable;n<-sum(valid)
  data.frame(z[1,c("scenario","censor","model","band")],n_planned=20L,n_completed=nrow(z),n_valid=n,
    n_zero_events=sum(z$events==0 & valid),
    bias=if(n)mean(z$error[valid]) else NA_real_,
    bias_mcse=if(n>1)sd(z$error[valid])/sqrt(n) else NA_real_,
    rmse=if(n)sqrt(mean(z$error[valid]^2)) else NA_real_,
    coverage90=if(n)mean(z$covered[valid]) else NA_real_,
    median_width=if(n)median(z$width[valid]) else NA_real_,
    median_mcse=if(n)median(z$mcse_median[valid]) else NA_real_,
    median_events=median(z$events),min_events=min(z$events),row.names=NULL)
}
summary<-do.call(rbind,lapply(split(estimates,split_key(estimates,c("scenario","censor","model","band"))),summarize_group))
z<-qnorm(.975);n<-summary$n_valid;p<-summary$coverage90
centre<-(p+z^2/(2*n))/(1+z^2/n);half<-z*sqrt(p*(1-p)/n+z^2/(4*n^2))/(1+z^2/n)
summary$coverage_lower<-pmax(0,centre-half);summary$coverage_upper<-pmin(1,centre+half)

pair_summary<-function(x,keys) {
  if(!nrow(x))return(data.frame())
  do.call(rbind,lapply(split(x,split_key(x,keys)),function(z){
    n<-nrow(z)
    data.frame(z[1,keys,drop=FALSE],n_paired=n,mean_error_change=mean(z$error_new-z$error_ref),
      error_change_mcse=if(n>1)sd(z$error_new-z$error_ref)/sqrt(n) else NA_real_,
      mean_absolute_error_change=mean(abs(z$error_new)-abs(z$error_ref)),
      absolute_error_change_mcse=if(n>1)sd(abs(z$error_new)-abs(z$error_ref))/sqrt(n) else NA_real_,
      median_width_ratio=median(z$width_new/z$width_ref),
      coverage_change=mean(z$covered_new-z$covered_ref),row.names=NULL)
  }))
}
score<-estimates[estimates$scoreable & estimates$common_support,]
model_pairs<-merge(score[score$model=="weekly",],score[score$model=="constant",],
  by=c("scenario","seed","dataset","censor","band"),suffixes=c("_new","_ref"))
model_contrasts<-pair_summary(model_pairs,c("scenario","censor","band"))
censor_pairs<-merge(score[score$censor!=7,],score[score$censor==7,],
  by=c("scenario","seed","dataset","model","band"),suffixes=c("_new","_ref"))
censor_contrasts<-pair_summary(censor_pairs,c("scenario","model","censor_new","band"))
daily<-do.call(rbind,lapply(seq_along(fits),function(i)add_id(i,fits[[i]]$daily)))
con<-gzfile(file.path(out,"daily-ve.csv.gz"),"wt");write.csv(daily,con,row.names=FALSE);close(con)
for(nm in c("estimates","diagnostics","attempts","summary","model_contrasts","censor_contrasts"))
  write.csv(get(nm),file.path(out,paste0(nm,".csv")),row.names=FALSE)
versions<-do.call(rbind,lapply(seq_along(fits),function(i)
  cbind(jj[i,c("job","dataset","censor","model")],as.data.frame(fits[[i]]$versions,stringsAsFactors=FALSE))))
write.csv(versions,file.path(out,"versions.csv"),row.names=FALSE)
if(file.exists(file.path(bundle,"compiled","compiler.json")))
  invisible(file.copy(file.path(bundle,"compiled","compiler.json"),file.path(out,"report-host-compiler.json"),overwrite=TRUE))
write.csv(jobs[jobs$job %in% diagnostics$job[!diagnostics$reliable],],file.path(out,"unreliable-jobs.csv"),row.names=FALSE)
complete<-nrow(diagnostics)==240L && all(diagnostics$reliable)
kind<-if(complete)"FULL COMPARISON" else "PILOT / PARTIAL — no final validation conclusion"
manifest<-readRDS(file.path(bundle,"manifest.rds"))
jsonlite::write_json(list(complete=complete,planned=240L,completed=nrow(diagnostics),
  reliable=sum(diagnostics$reliable),generated_utc=format(Sys.time(),tz="UTC",usetz=TRUE),
  primary_comparison=manifest$primary,common_support=manifest$common_support,
  report_hash=unname(tools::md5sum(file.path(bundle,"report.R")))),file.path(out,"report-manifest.json"),pretty=TRUE,auto_unbox=TRUE)

s<-summary[summary$band %in% c("15-29","30-44","45-59","60-89","90-119","120+") & summary$n_valid>0,]
s$band<-factor(s$band,levels=c("15-29","30-44","45-59","60-89","90-119","120+"))
settings<-expand.grid(censor=c(0,7,14),scenario=c("waning","no_waning"),stringsAsFactors=FALSE)
keys<-paste(settings$scenario,settings$censor)
labels<-paste(LETTERS[1:6],ifelse(settings$scenario=="waning","Waning","No waning"),
  "·",settings$censor,"days censoring")
s$panel<-factor(paste(s$scenario,s$censor),levels=keys,labels=labels)
colours<-c(constant="#444444",weekly="#0072B2")
theme<-ggplot2::theme_minimal(base_size=11)+ggplot2::theme(legend.position="bottom",
  strip.text=ggplot2::element_text(hjust=0,face="bold"),panel.grid.minor=ggplot2::element_blank())
save_plot<-function(name,p)ggplot2::ggsave(file.path(out,paste0(name,".png")),p,width=13,height=7,dpi=150)
caption<-paste0(kind,". Completed ",nrow(diagnostics),"/240 fits; per-cell sample sizes are in summary.csv.\n",
  "Common interpretation starts at day15. Intervals for VE are draw-level person-time-weighted summaries.")
p<-ggplot2::ggplot(s,ggplot2::aes(band,100*bias,colour=model,group=model))+
  ggplot2::geom_hline(yintercept=0,colour="grey60")+
  ggplot2::geom_errorbar(ggplot2::aes(ymin=100*(bias-qt(.975,pmax(1,n_valid-1))*bias_mcse),
    ymax=100*(bias+qt(.975,pmax(1,n_valid-1))*bias_mcse)),width=.1,position=ggplot2::position_dodge(.35))+
  ggplot2::geom_point(position=ggplot2::position_dodge(.35),size=1.6)+
  ggplot2::facet_wrap(~panel,ncol=3,drop=FALSE)+ggplot2::scale_colour_manual(values=colours)+
  ggplot2::labs(title="MF-04/MF-05: VE error",subtitle="Points: mean error; bars: approximate 95% Monte Carlo intervals",
    x="Days since vaccination",y="VE error (percentage points)",colour=NULL,caption=caption)+theme
save_plot("bias",p)
p<-ggplot2::ggplot(s,ggplot2::aes(band,coverage90,colour=model,group=model))+
  ggplot2::geom_hline(yintercept=.9,linetype="dashed",colour="grey60")+
  ggplot2::geom_errorbar(ggplot2::aes(ymin=coverage_lower,ymax=coverage_upper),width=.1,
    position=ggplot2::position_dodge(.35),alpha=.5)+
  ggplot2::geom_point(position=ggplot2::position_dodge(.35),size=1.6)+
  ggplot2::facet_wrap(~panel,ncol=3,drop=FALSE)+ggplot2::scale_colour_manual(values=colours)+
  ggplot2::scale_y_continuous(limits=c(0,1),labels=scales::label_percent())+
  ggplot2::labs(title="MF-04/MF-05: coverage of 90% intervals",subtitle="Bars: Wilson 95% intervals across simulations",
    x="Days since vaccination",y="Coverage",colour=NULL,caption=caption)+theme
save_plot("coverage",p)
p<-ggplot2::ggplot(s,ggplot2::aes(band,100*median_width,colour=model,group=model))+
  ggplot2::geom_point(size=1.6)+ggplot2::geom_line()+
  ggplot2::facet_wrap(~panel,ncol=3,drop=FALSE)+ggplot2::scale_colour_manual(values=colours)+
  ggplot2::labs(title="MF-04/MF-05: 90% interval widths",x="Days since vaccination",
    y="Median interval width (percentage points)",colour=NULL,caption=caption)+theme
save_plot("width",p)

# Review the worst final R-hat fit in each scenario/model combination.
trace_ids<-unlist(lapply(split(diagnostics,interaction(diagnostics$scenario,diagnostics$model)),
  function(z)z$job[which.max(z$max_rhat)]),use.names=FALSE)
traces<-do.call(rbind,lapply(seq_along(trace_ids),function(k){
  i<-match(trace_ids[k],jj$job);z<-fits[[i]]$trace;j<-jj[i,]
  z$panel<-paste0(LETTERS[k]," ",j$scenario," / ",j$model," / c",j$censor,
    " / seed ",j$seed,"\n",z$parameter[1]);z
}))
p<-ggplot2::ggplot(traces,ggplot2::aes(iteration,value,colour=factor(chain),group=chain))+
  ggplot2::geom_line(linewidth=.2,alpha=.55)+
  ggplot2::facet_wrap(~panel,ncol=2,scales="free_y")+
  ggplot2::labs(title="MF-04/MF-05: retained-chain trace checks",
    subtitle="Worst final R-hat fit in each scenario/model group; each fit's worst parameter",
    x="Retained iteration",y=NULL,colour="Chain",caption=kind)+theme
save_plot("traces",p)

capture.output({
  cat(kind,"\n");print(status)
  cat("\nNumerical checks\n");print(diagnostics)
  cat("\nDay90+ summaries\n");print(summary[summary$band=="90+",],row.names=FALSE)
  cat("\nWeekly minus constant, day90+\n");print(model_contrasts[model_contrasts$band=="90+",],row.names=FALSE)
  cat("\nOther censoring minus seven-day censoring, day90+\n");print(censor_contrasts[censor_contrasts$band=="90+",],row.names=FALSE)
},file=file.path(out,"report.txt"))
writeLines(capture.output(sessionInfo()),file.path(out,"session-info.txt"))
message(kind,": ",nrow(diagnostics)," fits, ",sum(diagnostics$reliable)," reliable. Saved ",out)
