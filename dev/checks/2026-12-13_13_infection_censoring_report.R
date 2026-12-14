# MF-05 combined report; run from project root: Rscript <this file> <out>.
args<-commandArgs(trailingOnly=TRUE);stopifnot(length(args)==1L)
out<-normalizePath(args[1]);b<-file.path(out,"bundle")
Sys.setenv(MF45_FUNCTIONS_ONLY=1);source(file.path(b,"run.R"))
m45_require(c("posterior","jsonlite","ggplot2","scales"))
manifest<-m45_verify(b,all=TRUE)
old<-Sys.getenv("MF5_REFERENCE_BUNDLE",manifest$reference_bundle)
old_manifest<-m45_verify(old,all=TRUE)
stopifnot(manifest$reference_manifest_md5==unname(tools::md5sum(file.path(old,"manifest.rds"))),
  identical(manifest$reference_fit_hashes,m45_hash(old,names(manifest$reference_fit_hashes))),
  identical(manifest$history_hashes,m45_hash(out,names(manifest$history_hashes))))
newjobs<-read.csv(file.path(b,"design.csv"));oldjobs<-read.csv(file.path(old,"design.csv"))
oldjobs$rule<-paste0("window_",oldjobs$censor)
fits<-list();estimates<-list();early<-list();diagnostics<-list();attempts<-list();daily<-list();versions<-list()
for(study in c("reference","infection")) {
  jobs<-if(study=="reference")oldjobs else newjobs
  root<-if(study=="reference")old else b
  mm<-if(study=="reference")old_manifest else manifest
  for(i in seq_len(nrow(jobs))) {
    j<-jobs[i,,drop=FALSE];path<-file.path(root,"results",sprintf("job_%04d",j$job),"summary.rds")
    if(!file.exists(path))next
    f<-readRDS(path)
    for(nm in c("job","dataset","scenario","seed","censor","model","fit_seed","input","json"))
      stopifnot(identical(f$job[[nm]],j[[nm]]))
    stopifnot(identical(f$data_hash,unname(mm$hashes[j$json])),
      identical(f$fitter_hash,unname(mm$hashes["run.R"])))
    id<-paste0(study,"_",sprintf("%04d",j$job));p<-readRDS(file.path(root,j$input))
    fits[[id]]<-list(fit=f,job=j,study=study)
    meta<-data.frame(fit_id=id,dataset=j$dataset,scenario=j$scenario,seed=j$seed,
      model=j$model,rule=j$rule,study=study)
    add<-function(tab)cbind(meta[rep(1,nrow(tab)),,drop=FALSE],tab,row.names=NULL)
    z<-f$bands;z$reference_person_days<-z$person_days;z$person_days<-NULL
    actual<-if(study=="reference")p$weights else p$actual_weights
    z$actual_person_days<-vapply(z$band,function(band)sum(actual[(0:(length(actual)-1L)) %in% m45_bands[[band]]]),numeric(1))
    z$reliable<-f$diagnostic$reliable
    estimates[[id]]<-add(z[z$common_support,,drop=FALSE]);early[[id]]<-add(z[!z$common_support,,drop=FALSE])
    diagnostics[[id]]<-cbind(fit_id=id,rule=j$rule,study=study,f$diagnostic,row.names=NULL)
    attempts[[id]]<-cbind(fit_id=id,rule=j$rule,study=study,f$attempts,row.names=NULL)
    daily[[id]]<-add(f$daily)
    versions[[id]]<-cbind(meta,as.data.frame(f$versions,stringsAsFactors=FALSE))
  }
}
if(!length(fits))stop("No completed fits")
for(nm in c("estimates","early","diagnostics","attempts","daily","versions"))assign(nm,do.call(rbind,get(nm)))
estimates$error<-ifelse(estimates$reliable,estimates$estimate-estimates$truth,NA_real_)
estimates$covered<-ifelse(estimates$reliable,estimates$lower<=estimates$truth & estimates$upper>=estimates$truth,NA)
estimates$width<-estimates$upper-estimates$lower
split_key<-function(x,vars)interaction(x[vars],drop=TRUE,lex.order=TRUE)
summary<-do.call(rbind,lapply(split(estimates,split_key(estimates,c("scenario","model","rule","band"))),function(z){
  valid<-z$reliable;n<-sum(valid)
  data.frame(z[1,c("scenario","model","rule","band")],n_planned=20L,n_completed=nrow(z),n_valid=n,
    n_zero_events=sum(z$events==0 & valid),bias=if(n)mean(z$error[valid]) else NA_real_,
    bias_mcse=if(n>1)sd(z$error[valid])/sqrt(n) else NA_real_,
    rmse=if(n)sqrt(mean(z$error[valid]^2)) else NA_real_,
    coverage90=if(n)mean(z$covered[valid]) else NA_real_,
    median_width=if(n)median(z$width[valid]) else NA_real_,
    median_events=median(z$events),min_events=min(z$events),
    median_actual_person_days=median(z$actual_person_days),row.names=NULL)
}))
zz<-qnorm(.975);n<-summary$n_valid;p<-summary$coverage90
centre<-(p+zz^2/(2*n))/(1+zz^2/n);half<-zz*sqrt(p*(1-p)/n+zz^2/(4*n^2))/(1+zz^2/n)
summary$coverage_lower<-pmax(0,centre-half);summary$coverage_upper<-pmin(1,centre+half)
pair_summary<-function(x,keys) {
  if(!nrow(x))return(data.frame())
  do.call(rbind,lapply(split(x,split_key(x,keys)),function(z){
    n<-nrow(z)
    data.frame(z[1,keys,drop=FALSE],n_paired=n,mean_error_change=mean(z$error_new-z$error_ref),
      error_change_mcse=if(n>1)sd(z$error_new-z$error_ref)/sqrt(n) else NA_real_,
      mean_absolute_error_change=mean(abs(z$error_new)-abs(z$error_ref)),
      absolute_error_change_mcse=if(n>1)sd(abs(z$error_new)-abs(z$error_ref))/sqrt(n) else NA_real_,
      median_width_ratio=median(z$width_new/z$width_ref),coverage_change=mean(z$covered_new-z$covered_ref),row.names=NULL)
  }))
}
score<-estimates[estimates$reliable,]
contrasts<-function(reference) {
  pairs<-merge(score[score$rule!=reference,],score[score$rule==reference,],
    by=c("scenario","dataset","seed","model","band"),suffixes=c("_new","_ref"))
  ans<-pair_summary(pairs,c("scenario","model","rule_new","band"));names(ans)[names(ans)=="rule_new"]<-"rule"
  ans$reference<-reference;ans
}
versus7<-contrasts("window_7");versus_oracle<-contrasts("report_origin")
mp<-merge(score[score$model=="weekly",],score[score$model=="constant",],
  by=c("scenario","dataset","seed","rule","band"),suffixes=c("_new","_ref"))
model_contrasts<-pair_summary(mp,c("scenario","rule","band"))
audit<-read.csv(file.path(b,"rule-audit.csv"));replay<-read.csv(file.path(b,"replay-audit.csv"))
rate_summary<-function(x){x<-x[is.finite(x)];n<-length(x);c(mean=if(n)mean(x) else NA_real_,mcse=if(n>1)sd(x)/sqrt(n) else NA_real_,n=n)}
rule_summary<-do.call(rbind,lapply(split(audit,split_key(audit,c("scenario","rule"))),function(z){
  sums<-colSums(z[,c("selected_people","affected_people","removed_cases","removed_prior_reports",
    "removed_genuine_post_reports","missed_prior_reports","true_prior_reports","true_post_reports",
    "censored_without_observed_report","removed_vaccinated_person_days")])
  rates<-unlist(lapply(c("sensitivity","post_report_loss","positive_predictive_value"),function(nm)
    stats::setNames(rate_summary(z[[nm]]),paste0(nm,"_",c("mean","mcse","n")))))
  data.frame(z[1,c("scenario","rule")],n_datasets=nrow(z),as.list(sums),as.list(rates),row.names=NULL)
}))
report<-file.path(out,"report");dir.create(report,showWarnings=FALSE)
for(nm in c("estimates","summary","diagnostics","attempts","model_contrasts","versions"))
  write.csv(get(nm),file.path(report,paste0(nm,".csv")),row.names=FALSE)
write.csv(early,file.path(report,"early-diagnostic-only.csv"),row.names=FALSE)
write.csv(versus7,file.path(report,"contrasts-versus-seven.csv"),row.names=FALSE)
write.csv(versus_oracle,file.path(report,"contrasts-versus-report-oracle.csv"),row.names=FALSE)
write.csv(rule_summary,file.path(report,"rule-summary.csv"),row.names=FALSE)
write.csv(audit,file.path(report,"rule-audit.csv"),row.names=FALSE)
write.csv(replay,file.path(report,"replay-audit.csv"),row.names=FALSE)
event_tables<-list();truth_tables<-list();relationships<-list()
for(i in seq_len(nrow(replay))) {
  q<-readRDS(file.path(out,"histories",paste0(replay$dataset[i],".rds")))
  meta<-replay[i,c("dataset","scenario","seed")];names(meta)[3]<-"replicate_seed"
  e<-q$events;names(e)[names(e)=="seed"]<-"seed_infection";e$event_id<-seq_len(nrow(e))
  event_tables[[i]]<-cbind(meta[rep(1,nrow(e)),,drop=FALSE],e,row.names=NULL)
  z<-q$people[q$people$vaccinated,c("ind_id","time_of_vaccination","time_of_reporting",
    "first_infection_day","report_infection_day","report_event_id","prior_infection",
    "observed_vaccinated_case","report_from_prior","report_from_post")]
  truth_tables[[i]]<-cbind(meta[rep(1,nrow(z)),,drop=FALSE],z,row.names=NULL)
  w14<-z$observed_vaccinated_case & (z$time_of_reporting-z$time_of_vaccination)<=14
  extra<-w14 & !z$report_from_prior
  relationships[[i]]<-data.frame(dataset=replay$dataset[i],scenario=replay$scenario[i],
    seed=replay$seed[i],report_oracle_subset_window14=all(!z$report_from_prior | w14),
    extra_window14_cases=sum(extra),extra_cases_all_genuine_post=all(z$report_from_post[extra]))
}
for(nm in c("event_tables","truth_tables")) {
  filename<-if(nm=="event_tables")"infection-events.csv.gz" else "vaccinated-truth.csv.gz"
  con<-gzfile(file.path(report,filename),"wt");write.csv(do.call(rbind,get(nm)),con,row.names=FALSE);close(con)
}
rm(event_tables,truth_tables)
write.csv(do.call(rbind,relationships),file.path(report,"rule-relationships.csv"),row.names=FALSE)
con<-gzfile(file.path(report,"daily-ve.csv.gz"),"wt");write.csv(daily,con,row.names=FALSE);close(con)
complete<-nrow(diagnostics)==400L && all(diagnostics$reliable)
kind<-if(complete)"FULL COMPARISON" else "PARTIAL: no final conclusion"
jsonlite::write_json(list(complete=complete,planned=400L,completed=nrow(diagnostics),
  reliable=sum(diagnostics$reliable),new_completed=sum(diagnostics$study=="infection"),
  replays=40L,reference_weights="uncensored; comparisons start day15",
  generated_utc=format(Sys.time(),tz="UTC",usetz=TRUE),
  reporter_md5=unname(tools::md5sum("dev/checks/2026-12-13_13_infection_censoring_report.R"))),
  file.path(report,"report-manifest.json"),pretty=TRUE,auto_unbox=TRUE)

rules<-c("window_0","window_7","window_14","prior_infection","report_origin")
labels<-c("0 days","7 days","14 days","All prior infections","Report-source oracle")
colours<-stats::setNames(c("#777777","#0072B2","#D55E00","#CC79A7","#009E73"),rules)
theme<-ggplot2::theme_minimal(base_size=11)+ggplot2::theme(legend.position="bottom",
  strip.text=ggplot2::element_text(hjust=0,face="bold"),panel.grid.minor=ggplot2::element_blank())
save_plot<-function(name,p)ggplot2::ggsave(file.path(report,paste0(name,".png")),p,width=13,height=8,dpi=150)
s<-summary[!summary$band %in% c("15+","90+"),]
s$band<-factor(s$band,levels=c("15-29","30-44","45-59","60-89","90-119","120+"))
s$rule<-factor(s$rule,levels=rules)
panels<-c("waning constant","waning weekly","no_waning constant","no_waning weekly")
s$panel<-factor(paste(s$scenario,s$model),levels=panels,
  labels=c("A Waning · constant","B Waning · weekly","C No waning · constant","D No waning · weekly"))
caption<-paste0(kind,". ",nrow(diagnostics),"/400 fits; 20 seeds planned per setting.\n",
  "All comparisons use the same uncensored-reference person-time weights. Outcomes remain reporting dates.")
base<-ggplot2::ggplot(s,ggplot2::aes(band,colour=rule,group=rule))+
  ggplot2::facet_wrap(~panel,ncol=2)+ggplot2::scale_colour_manual(values=colours,labels=labels,drop=FALSE)+theme
pos<-ggplot2::position_dodge(.65)
p<-base+ggplot2::geom_hline(yintercept=0,colour="grey60")+
  ggplot2::geom_errorbar(ggplot2::aes(ymin=100*(bias-qt(.975,pmax(1,n_valid-1))*bias_mcse),
    ymax=100*(bias+qt(.975,pmax(1,n_valid-1))*bias_mcse)),position=pos,width=.1,alpha=.6)+
  ggplot2::geom_point(ggplot2::aes(y=100*bias),position=pos,size=1.5)+
  ggplot2::labs(title="MF-05: infection-history censoring and VE error",
    subtitle="Bars: approximate 95% Monte Carlo intervals across simulations",
    x="Days since vaccination",y="VE error (percentage points)",colour=NULL,caption=caption)
save_plot("bias",p)
p<-base+ggplot2::geom_hline(yintercept=.9,colour="grey60",linetype="dashed")+
  ggplot2::geom_errorbar(ggplot2::aes(ymin=coverage_lower,ymax=coverage_upper),position=pos,width=.1,alpha=.4)+
  ggplot2::geom_point(ggplot2::aes(y=coverage90),position=pos,size=1.5)+
  ggplot2::scale_y_continuous(limits=c(0,1),labels=scales::label_percent())+
  ggplot2::labs(title="MF-05: coverage of 90% intervals",subtitle="Bars: Wilson 95% intervals across simulations",
    x="Days since vaccination",y="Coverage",colour=NULL,caption=caption)
save_plot("coverage",p)
p<-base+ggplot2::geom_line(ggplot2::aes(y=100*median_width),linewidth=.5)+
  ggplot2::geom_point(ggplot2::aes(y=100*median_width),size=1.3)+
  ggplot2::labs(title="MF-05: 90% interval widths",x="Days since vaccination",
    y="Median width (percentage points)",colour=NULL,caption=caption)
save_plot("width",p)

rs<-do.call(rbind,lapply(c("sensitivity","post_report_loss"),function(metric){
  q<-rule_summary[,c("scenario","rule",paste0(metric,c("_mean","_mcse","_n")))]
  names(q)[3:5]<-c("value","mcse","n");q$metric<-metric;q}))
rs$rule<-factor(rs$rule,levels=rules,labels=labels)
rs$panel<-factor(paste(rs$scenario,rs$metric),
  levels=c("waning sensitivity","waning post_report_loss","no_waning sensitivity","no_waning post_report_loss"),
  labels=c("A Waning · prior reports caught","B Waning · genuine post reports discarded",
    "C No waning · prior reports caught","D No waning · genuine post reports discarded"))
p<-ggplot2::ggplot(rs,ggplot2::aes(rule,value))+
  ggplot2::geom_errorbar(ggplot2::aes(ymin=pmax(0,value-qt(.975,pmax(1,n-1))*mcse),
    ymax=pmin(1,value+qt(.975,pmax(1,n-1))*mcse)),width=.15)+ggplot2::geom_point(size=2)+
  ggplot2::facet_wrap(~panel,ncol=2)+ggplot2::scale_y_continuous(limits=c(0,1),labels=scales::label_percent())+
  ggplot2::scale_x_discrete(labels=c("0 days","7 days","14 days","All prior\ninfections","Report-source\noracle"))+
  ggplot2::labs(title="MF-05: which reported cases each rule removes",x=NULL,y="Mean proportion across seeds",
    caption="Bars: approximate 95% Monte Carlo intervals for seed-level rates; zero-denominator seeds are excluded only from the relevant rate.")+theme
save_plot("rule-performance",p)

newdiag<-diagnostics[diagnostics$study=="infection",]
trace_ids<-unlist(lapply(split(newdiag,interaction(newdiag$scenario,newdiag$model)),
  function(z)z$fit_id[which.max(z$max_rhat)]),use.names=FALSE)
traces<-do.call(rbind,lapply(seq_along(trace_ids),function(k){q<-fits[[trace_ids[k]]];z<-q$fit$trace
  z$panel<-paste0(LETTERS[k]," ",q$job$scenario," / ",q$job$model," / ",q$job$rule,
    " / ",q$job$seed,"\n",z$parameter[1]);z}))
p<-ggplot2::ggplot(traces,ggplot2::aes(iteration,value,colour=factor(chain),group=chain))+
  ggplot2::geom_line(linewidth=.2,alpha=.55)+ggplot2::facet_wrap(~panel,ncol=2,scales="free_y")+
  ggplot2::labs(title="MF-05: retained-chain trace checks",subtitle="Worst final R-hat new fit in each scenario/model group",
    x="Retained iteration",y=NULL,colour="Chain",caption=kind)+theme
save_plot("traces",p)
capture.output({cat(kind,"\n");print(table(diagnostics$study,diagnostics$reliable))
  cat("\nRule classification\n");print(rule_summary,row.names=FALSE)
  cat("\nCombined 15+ and 90+ targets\n");print(summary[summary$band %in% c("15+","90+"),],row.names=FALSE)
  cat("\nPaired changes versus seven days\n");print(versus7[versus7$band %in% c("15+","90+"),],row.names=FALSE)
},file=file.path(report,"report.txt"))
writeLines(capture.output(sessionInfo()),file.path(report,"session-info.txt"))
message(kind,": ",nrow(diagnostics)," fits, ",sum(diagnostics$reliable)," reliable. Saved ",report)
