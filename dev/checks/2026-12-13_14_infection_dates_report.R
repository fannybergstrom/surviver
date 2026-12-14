# MF-08 reporting; run from project root: Rscript <this file> <out>.
args<-commandArgs(trailingOnly=TRUE);stopifnot(length(args)==1L)
out<-normalizePath(args[1]);b<-file.path(out,"bundle")
Sys.setenv(MF45_FUNCTIONS_ONLY=1);source(file.path(b,"run.R"))
m45_require(c("posterior","jsonlite","ggplot2","scales"))
manifest<-m45_verify(b,all=TRUE)
stopifnot(identical(manifest$history_hashes,m45_hash(manifest$history_root,names(manifest$history_hashes))))
refs<-read.csv(file.path(b,"references.csv"));new<-read.csv(file.path(b,"design.csv"))
stopifnot(identical(refs$summary_md5,unname(tools::md5sum(file.path(refs$bundle,refs$summary_path)))))
new$bundle<-b;new$study<-"new";refs$study<-"reference"
refs$outcome_clock<-refs$foi_clock<-"report"
cols<-c("job","dataset","scenario","seed","model","censor","fit_seed","input","json","arm","bundle","study","outcome_clock","foi_clock")
jobs<-rbind(new[cols],refs[cols]);rownames(jobs)<-NULL
manifests<-lapply(unique(jobs$bundle),function(root)m45_verify(root,all=TRUE));names(manifests)<-unique(jobs$bundle)
fits<-list();estimates<-list();diagnostics<-list();attempts<-list();daily<-list();versions<-list()
for(i in seq_len(nrow(jobs))) {
  j<-jobs[i,,drop=FALSE];path<-file.path(j$bundle,"results",sprintf("job_%04d",j$job),"summary.rds")
  if(!file.exists(path))next
  f<-readRDS(path);mm<-manifests[[j$bundle]]
  for(nm in c("job","dataset","scenario","seed","model","censor","fit_seed","input","json"))
    stopifnot(identical(f$job[[nm]],j[[nm]]))
  stopifnot(identical(f$data_hash,unname(mm$hashes[j$json])),identical(f$fitter_hash,unname(mm$hashes["run.R"])))
  id<-paste(j$arm,j$dataset,sep="_");fits[[id]]<-list(fit=f,job=j)
  meta<-data.frame(fit_id=id,dataset=j$dataset,scenario=j$scenario,seed=j$seed,
    arm=j$arm,study=j$study,outcome_clock=j$outcome_clock,foi_clock=j$foi_clock)
  add<-function(tab)cbind(meta[rep(1,nrow(tab)),,drop=FALSE],tab,row.names=NULL)
  p<-readRDS(file.path(j$bundle,j$input));z<-f$bands
  actual<-if(is.null(p$actual_weights))p$weights else p$actual_weights
  ref<-readRDS(file.path(b,"inputs",paste0(j$dataset,"_RR.rds")))
  z$actual_person_days<-vapply(z$band,function(bb)sum(actual[(0:(length(actual)-1)) %in% m45_bands[[bb]]]),numeric(1))
  z$reference_person_days<-vapply(z$band,function(bb)sum(ref$weights[(0:(length(ref$weights)-1)) %in% m45_bands[[bb]]]),numeric(1))
  # Saved R7 first-week summaries have different weights and no events by
  # construction. Keep an explicitly unsupported row with no scored estimate.
  if(j$arm=="original_R7") {
    k<-z$band=="1-7";z$supported[k]<-FALSE
    z[k,c("estimate","lower","upper","posterior_sd_loghr","mcse_median")]<-NA_real_
    ix<-(0:(length(ref$weights)-1)) %in% m45_bands[["1-7"]]
    z$truth[k]<-weighted.mean(ref$truth[ix],ref$weights[ix])
  }
  z$person_days<-NULL;z$reliable<-f$diagnostic$reliable
  estimates[[id]]<-add(z)
  diagnostics[[id]]<-cbind(fit_id=id,arm=j$arm,study=j$study,f$diagnostic,row.names=NULL)
  attempts[[id]]<-cbind(fit_id=id,arm=j$arm,study=j$study,f$attempts,row.names=NULL)
  dz<-f$daily;dz$reliable<-f$diagnostic$reliable
  if(j$arm=="original_R7")dz[dz$day<=7,c("median","lower","upper")]<-NA_real_
  daily[[id]]<-add(dz);versions[[id]]<-cbind(meta,as.data.frame(f$versions,stringsAsFactors=FALSE))
}
if(!length(fits))stop("No completed fits")
for(nm in c("estimates","diagnostics","attempts","daily","versions"))assign(nm,do.call(rbind,get(nm)))
estimates$scoreable<-estimates$supported & estimates$reliable
estimates$error<-ifelse(estimates$scoreable,estimates$estimate-estimates$truth,NA_real_)
estimates$covered<-ifelse(estimates$scoreable,estimates$lower<=estimates$truth & estimates$upper>=estimates$truth,NA)
estimates$width<-estimates$upper-estimates$lower
split_key<-function(x,vars)interaction(x[vars],drop=TRUE,lex.order=TRUE)
summary<-do.call(rbind,lapply(split(estimates,split_key(estimates,c("scenario","arm","band"))),function(z){
  valid<-z$scoreable;n<-sum(valid)
  data.frame(z[1,c("scenario","arm","band")],n_planned=20L,n_completed=nrow(z),n_valid=n,
    n_zero_events=sum(z$events==0 & valid),bias=if(n)mean(z$error[valid]) else NA_real_,
    bias_mcse=if(n>1)sd(z$error[valid])/sqrt(n) else NA_real_,rmse=if(n)sqrt(mean(z$error[valid]^2)) else NA_real_,
    coverage90=if(n)mean(z$covered[valid]) else NA_real_,median_width=if(n)median(z$width[valid]) else NA_real_,
    median_events=median(z$events),min_events=min(z$events),median_actual_person_days=median(z$actual_person_days),row.names=NULL)
}))
zz<-qnorm(.975);n<-summary$n_valid;p<-summary$coverage90
centre<-(p+zz^2/(2*n))/(1+zz^2/n);half<-zz*sqrt(p*(1-p)/n+zz^2/(4*n^2))/(1+zz^2/n)
summary$coverage_lower<-pmax(0,centre-half);summary$coverage_upper<-pmin(1,centre+half)

comparison_plan<-data.frame(comparison=c("II_vs_RR","IR_vs_RR","RI_vs_RR","II_vs_IR","II_vs_RI",
  "II_vs_R7","II_vs_report_oracle","seed_bridge"),
  new_arm=c("II","IR","RI","II","II","II","II","RR"),
  reference_arm=c("RR","RR","RR","IR","RI","original_R7","original_oracle","original_R0"))
score<-estimates[estimates$scoreable,];paired<-list()
for(i in seq_len(nrow(comparison_plan))) {
  plan<-comparison_plan[i,]
  pairs<-merge(score[score$arm==plan$new_arm,],score[score$arm==plan$reference_arm,],
    by=c("scenario","dataset","seed","band"),suffixes=c("_new","_ref"))
  if(!nrow(pairs))next
  paired[[plan$comparison]]<-do.call(rbind,lapply(split(pairs,split_key(pairs,c("scenario","band"))),function(z){
    n<-nrow(z)
    data.frame(comparison=plan$comparison,new_arm=plan$new_arm,reference_arm=plan$reference_arm,
      z[1,c("scenario","band")],n_paired=n,mean_error_change=mean(z$error_new-z$error_ref),
      error_change_mcse=if(n>1)sd(z$error_new-z$error_ref)/sqrt(n) else NA_real_,
      mean_absolute_error_change=mean(abs(z$error_new)-abs(z$error_ref)),
      absolute_error_change_mcse=if(n>1)sd(abs(z$error_new)-abs(z$error_ref))/sqrt(n) else NA_real_,
      median_width_ratio=median(z$width_new/z$width_ref),coverage_change=mean(z$covered_new-z$covered_ref),row.names=NULL)
  }))
}
contrasts<-if(length(paired))do.call(rbind,paired) else data.frame()
report<-file.path(out,"report");dir.create(report,showWarnings=FALSE)
for(nm in c("estimates","summary","diagnostics","attempts","daily","versions","contrasts")) {
  if(nm=="daily") {con<-gzfile(file.path(report,"daily-ve.csv.gz"),"wt");write.csv(daily,con,row.names=FALSE);close(con)}
  else write.csv(get(nm),file.path(report,paste0(nm,".csv")),row.names=FALSE)
}
for(name in c("clock-audit.csv","input-audit.csv","foi-audit.csv","references.csv"))
  invisible(file.copy(file.path(b,name),file.path(report,name),overwrite=TRUE))
timings<-lapply(seq_len(nrow(unique(new[c("dataset","scenario","seed")]))),function(i){
  j<-unique(new[c("dataset","scenario","seed")])[i,]
  h<-readRDS(file.path(manifest$history_root,"histories",paste0(j$dataset,".rds")))
  z<-h$people;keep<-z$infected & z$time_of_reporting<=attr(z,"study_end")
  q<-z[keep,c("ind_id","time_of_vaccination","time_of_reporting","report_infection_day","report_event_id")]
  q$delay<-q$time_of_reporting-q$report_infection_day
  q$vaccinated_at_report<-!is.na(q$time_of_vaccination) & q$time_of_vaccination<q$time_of_reporting
  q$vaccinated_at_infection<-!is.na(q$time_of_vaccination) & q$time_of_vaccination<q$report_infection_day
  cbind(j[rep(1,nrow(q)),,drop=FALSE],q,row.names=NULL)
})
con<-gzfile(file.path(report,"matched-case-timings.csv.gz"),"wt");write.csv(do.call(rbind,timings),con,row.names=FALSE);close(con)
complete<-nrow(diagnostics)==280L && all(diagnostics$reliable)
kind<-if(complete)"FULL COMPARISON" else "PARTIAL: no final conclusion"
jsonlite::write_json(list(complete=complete,planned=280L,completed=nrow(diagnostics),
  new_completed=sum(diagnostics$study=="new"),reliable=sum(diagnostics$reliable),
  generated_utc=format(Sys.time(),tz="UTC",usetz=TRUE),
  reporter_md5=unname(tools::md5sum("dev/checks/2026-12-13_14_infection_dates_report.R"))),
  file.path(report,"report-manifest.json"),pretty=TRUE,auto_unbox=TRUE)

primary<-c("RR","IR","RI","II")
colours<-c(RR="#777777",IR="#D55E00",RI="#CC79A7",II="#009E73")
labels<-c(RR="Report outcome / report FoI",IR="Infection outcome / report FoI",
  RI="Report outcome / infection FoI",II="Infection outcome / infection FoI")
theme<-ggplot2::theme_minimal(base_size=11)+ggplot2::theme(legend.position="bottom",
  strip.text=ggplot2::element_text(hjust=0,face="bold"),panel.grid.minor=ggplot2::element_blank())
save_plot<-function(name,p,height=6.5)ggplot2::ggsave(file.path(report,paste0(name,".png")),p,width=13,height=height,dpi=150)
s<-summary[summary$arm %in% primary & !summary$band %in% c("15+","90+"),]
s$band<-factor(s$band,levels=c("1-7","8-14","15-29","30-44","45-59","60-89","90-119","120+"))
s$arm<-factor(s$arm,levels=primary)
s$panel<-factor(s$scenario,levels=c("waning","no_waning"),labels=c("A Waning","B No waning"))
caption<-paste0(kind,". ",sum(diagnostics$study=="new"),"/160 new fits; 20 seeds planned per setting.\n",
  "Same observed case IDs and reference target weights. Both FoI proxies include the same initial seed infections.")
base<-ggplot2::ggplot(s,ggplot2::aes(band,colour=arm,group=arm))+
  ggplot2::facet_wrap(~panel,ncol=2,drop=FALSE)+ggplot2::scale_colour_manual(values=colours,labels=labels,drop=FALSE)+
  ggplot2::guides(colour=ggplot2::guide_legend(nrow=2,byrow=TRUE))+theme
pos<-ggplot2::position_dodge(.6)
p<-base+ggplot2::geom_hline(yintercept=0,colour="grey60")+
  ggplot2::geom_errorbar(ggplot2::aes(ymin=100*(bias-qt(.975,pmax(1,n_valid-1))*bias_mcse),
    ymax=100*(bias+qt(.975,pmax(1,n_valid-1))*bias_mcse)),position=pos,width=.1,alpha=.6)+
  ggplot2::geom_point(ggplot2::aes(y=100*bias),position=pos,size=1.5)+
  ggplot2::labs(title="MF-08: outcome timing and FoI timing",subtitle="Mean VE error; bars: approximate 95% Monte Carlo intervals",
    x="Days since vaccination",y="VE error (percentage points)",colour=NULL,caption=caption)
save_plot("bias",p)
p<-base+ggplot2::geom_hline(yintercept=.9,colour="grey60",linetype="dashed")+
  ggplot2::geom_errorbar(ggplot2::aes(ymin=coverage_lower,ymax=coverage_upper),position=pos,width=.1,alpha=.4)+
  ggplot2::geom_point(ggplot2::aes(y=coverage90),position=pos,size=1.5)+
  ggplot2::scale_y_continuous(limits=c(0,1),labels=scales::label_percent())+
  ggplot2::labs(title="MF-08: coverage of 90% intervals",subtitle="Bars: Wilson 95% intervals across simulations",
    x="Days since vaccination",y="Coverage",colour=NULL,caption=caption)
save_plot("coverage",p)
p<-base+ggplot2::geom_line(ggplot2::aes(y=100*median_width),linewidth=.5)+
  ggplot2::geom_point(ggplot2::aes(y=100*median_width),size=1.3)+
  ggplot2::labs(title="MF-08: 90% interval widths",x="Days since vaccination",
    y="Median width (percentage points)",colour=NULL,caption=caption)
save_plot("width",p)

curves<-daily[daily$arm %in% c("II","original_R7","original_oracle") & daily$day>=1 & daily$supported & daily$reliable,]
curve_summary<-do.call(rbind,lapply(split(curves,split_key(curves,c("scenario","arm","day"))),function(z)
  data.frame(z[1,c("scenario","arm","day")],estimate=mean(z$median),
    mcse=sd(z$median)/sqrt(nrow(z)),truth=z$truth[1],n=nrow(z),row.names=NULL)))
curve_summary$panel<-factor(curve_summary$scenario,levels=c("waning","no_waning"),labels=c("A Waning","B No waning"))
truth<-unique(curve_summary[c("panel","day","truth")])
p<-ggplot2::ggplot(curve_summary,ggplot2::aes(day,estimate,colour=arm))+
  ggplot2::geom_ribbon(ggplot2::aes(ymin=estimate-qt(.975,pmax(1,n-1))*mcse,
    ymax=estimate+qt(.975,pmax(1,n-1))*mcse,fill=arm),colour=NA,alpha=.12)+
  ggplot2::geom_line(linewidth=.6)+
  ggplot2::geom_line(data=truth,ggplot2::aes(day,truth),inherit.aes=FALSE,linetype="dashed",colour="black",linewidth=.7)+
  ggplot2::facet_wrap(~panel,ncol=2)+
  ggplot2::scale_colour_manual(values=c(II="#009E73",original_R7="#0072B2",original_oracle="#D55E00"),
    labels=c(II="True dates / infection FoI",original_R7="Original reports / 7-day rule",original_oracle="Original reports / report-source oracle"))+
  ggplot2::scale_fill_manual(values=c(II="#009E73",original_R7="#0072B2",original_oracle="#D55E00"),guide="none")+
  ggplot2::labs(title="MF-08: oracle infection dates and reporting references",
    subtitle="Lines: mean posterior median across seeds; bands: 95% Monte Carlo intervals for that mean; dashed: truth",
    x="Days since vaccination",y="VE",colour=NULL,
    caption=paste(kind,". Reporting references retain their original offsets/censoring. The seven-day reference starts on day8."))+theme
save_plot("ve-curves",p)

newdiag<-diagnostics[diagnostics$study=="new",]
trace_ids<-unlist(lapply(split(newdiag,interaction(newdiag$scenario,newdiag$arm,drop=TRUE)),
  function(z)z$fit_id[which.max(z$max_rhat)]),use.names=FALSE)
traces<-do.call(rbind,lapply(seq_along(trace_ids),function(k){q<-fits[[trace_ids[k]]];z<-q$fit$trace
  z$panel<-paste0(LETTERS[k]," ",q$job$scenario," / ",q$job$arm," / seed ",q$job$seed,"\n",z$parameter[1]);z}))
p<-ggplot2::ggplot(traces,ggplot2::aes(iteration,value,colour=factor(chain),group=chain))+
  ggplot2::geom_line(linewidth=.2,alpha=.55)+ggplot2::facet_wrap(~panel,ncol=2,scales="free_y")+
  ggplot2::labs(title="MF-08: retained-chain trace checks",subtitle="Worst final R-hat fit in each scenario/arm group",
    x="Retained iteration",y=NULL,colour="Chain",caption=kind)+theme
save_plot("traces",p,height=12)
capture.output({cat(kind,"\n");print(table(diagnostics$study,diagnostics$reliable))
  cat("\nEarly and combined targets\n");print(summary[summary$band %in% c("1-7","8-14","15+","90+"),],row.names=FALSE)
  cat("\nPaired comparisons\n");print(contrasts[contrasts$band %in% c("1-7","8-14","15+","90+"),],row.names=FALSE)
},file=file.path(report,"report.txt"))
write.csv(curve_summary,file.path(report,"curve-summary.csv"),row.names=FALSE)
writeLines(capture.output(sessionInfo()),file.path(report,"session-info.txt"))
message(kind,": ",nrow(diagnostics)," fits, ",sum(diagnostics$reliable)," reliable. Saved ",report)
