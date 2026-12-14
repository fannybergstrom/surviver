args<-commandArgs(trailingOnly=TRUE);stopifnot(length(args)==1L)
out<-normalizePath(args[1]);b<-file.path(out,"bundle")
Sys.setenv(MF8_FUNCTIONS_ONLY=1);source("dev/checks/2026-12-13_14_infection_dates.R")
pkgload::load_all(quiet=TRUE);invisible(m45_verify(b,all=TRUE))
j<-read.csv(file.path(b,"design.csv"));a<-read.csv(file.path(b,"input-audit.csv"))
c<-read.csv(file.path(b,"clock-audit.csv"));f<-read.csv(file.path(b,"foi-audit.csv"))
stopifnot(nrow(j)==160L,length(unique(j$dataset))==40L,!anyDuplicated(j$fit_seed),
  nrow(a)==160L,nrow(c)==40L,nrow(f)==80L,all(a$same_case_ids),
  all(c$same_case_ids),all(c$cases==c$distinct_report_generating_infections),
  all(f$unchanged_after_day7),all(f$seeded_foi_day1_min>1e-10))
for(id in unique(j$dataset)) {
  z<-a[a$dataset==id,];stopifnot(length(unique(z$cases))==1L)
  p<-lapply(mf8_arms$arm,function(arm){readRDS(file.path(b,"inputs",paste0(id,"_",arm,".rds")))})
  names(p)<-mf8_arms$arm
  for(q in p)stopifnot(identical(q$weights,p$RR$weights),identical(q$truth,p$RR$truth))
  stopifnot(identical(p$RR$actual_weights,p$RI$actual_weights),identical(p$IR$actual_weights,p$II$actual_weights),
    identical(p$RR$events,p$RI$events),identical(p$IR$events,p$II$events),
    all(p$II$actual_weights<=p$RR$actual_weights))
}
cat("PASS all 40 matched-case and fixed-target audits; FoI changes preserve endpoint risk sets\n")

pop<-data.frame(ind_id=letters[1:6],age=30,sex="Male",time_of_vaccination=c(20,20,170,20,20,NA),
  time_of_reporting=c(25,30,184,NA,27,4),vaccinated=c(rep(TRUE,5),FALSE),
  infected=c(TRUE,TRUE,TRUE,FALSE,TRUE,TRUE));attr(pop,"study_end")<-180
h<-list(people=data.frame(ind_id=pop$ind_id,report_infection_day=c(18,22,175,NA,20,1)))
p<-mf8_populations(pop,h)
rp<-expand_person_days(counting_process(p$report));ip<-expand_person_days(counting_process(p$infection))
stopifnot(identical(sort(rp$ind_id[rp$event==1]),c("a","b","e","f")),
  identical(sort(ip$ind_id[ip$event==1]),c("a","b","e","f")),
  nrow(rp)-nrow(ip)==25L,
  all(ip$vax_status[ip$event==1 & ip$ind_id %in% c("a","e")]==0L),
  ip$days_since_vax[ip$event==1 & ip$ind_id=="b"]==2L,
  is.na(p$infection$time_of_reporting[p$infection$ind_id=="c"]))
bad<-h;bad$people$report_infection_day[1]<-0
stopifnot(inherits(try(mf8_populations(pop,bad),silent=TRUE),"try-error"))
cat("PASS endpoint retiming, event-day vaccination, follow-up, excluded future reports and invalid-origin rejection\n")

sp<-data.frame(ind_id=as.character(1:10),age=rep(c(2,10,30,55,70),2))
se<-data.frame(ind_id=sp$ind_id,infection_day=0,seed=TRUE)
pr<-expand.grid(day=0:10,age_group=factor(default_age_labels,levels=default_age_labels),vax_status=0:1)
pr$n_infectious<-0
after<-mf8_seed_prevalence(pr,sp,se)
stopifnot(sum(after$n_infectious)==70,all(after$n_infectious[after$day>6]==0),
  all(after$n_infectious[after$vax_status==1]==0),all(after$n_infectious[after$day<=6 & after$vax_status==0]==2))
cat("PASS identical seed-source window with no extra outcome cases\n")

fixtures<-readRDS(file.path(b,"preflight-fixtures.rds"));set.seed(14082026);err<-0;nchecks<-0L
for(q in fixtures)for(k in 1:10) {
  x<-q$cells;d<-q$input$data$weekly;beta<-rnorm(d$C,-3,.25);g<-rnorm(d$T_vax,-1,.3);effect<-g;effect[1]<-0
  eta<-beta[x$calendar_bin]+g[x$tvax_bin]*x$vax_status
  full<-sum(x$Y*eta-x$n_persdays*x$Ibar*exp(eta))
  compact<-sum(d$Y_calendar*beta)+sum(d$Y_vax*effect)-sum(exp(beta)*as.numeric(d$exposure%*%exp(effect)))
  err<-max(err,abs(full-compact));stopifnot(abs(full-compact)<1e-7);nchecks<-nchecks+1L
}
stopifnot(length(fixtures)==16L,nchecks==160L)
cat("PASS four-arm likelihood checks against full cells:",nchecks,"checks; max difference",err,"\n")

rmfile<-file.path(out,"report/report-manifest.json")
if(file.exists(rmfile) && isTRUE(jsonlite::fromJSON(rmfile)$complete)) {
  e<-read.csv(file.path(out,"report/estimates.csv"));s<-read.csv(file.path(out,"report/summary.csv"))
  stopifnot(nrow(e)==2800L,nrow(s)==140L,all(s$n_completed==20L),
    all(s$n_valid[s$arm!="original_R7" | s$band!="1-7"]==20L),
    all(s$n_valid[s$arm=="original_R7" & s$band=="1-7"]==0L),
    all(is.na(e$error[!e$supported])))
  for(z in split(e[e$supported,],interaction(e$dataset[e$supported],e$band[e$supported],drop=TRUE)))
    stopifnot(length(unique(z$truth))==1L,length(unique(z$reference_person_days))==1L)
  cc<-read.csv(file.path(out,"report/contrasts.csv"))
  stopifnot(nrow(cc)==158L,all(cc$n_paired==20L),
    all(e$lower[e$scoreable]<=e$estimate[e$scoreable]),all(e$estimate[e$scoreable]<=e$upper[e$scoreable]))
  timings<-read.csv(gzfile(file.path(out,"report/matched-case-timings.csv.gz")))
  stopifnot(nrow(timings)==sum(c$cases),!anyDuplicated(paste(timings$dataset,timings$ind_id)),
    all(timings$time_of_reporting<=180),all(timings$report_infection_day>=1),
    all(timings$delay==timings$time_of_reporting-timings$report_infection_day),
    sum(timings$delay)==sum(c$person_days_removed),
    sum(timings$vaccinated_at_report & !timings$vaccinated_at_infection)==sum(c$reclassified_to_unvaccinated))
  cat("PASS full report: 280 fits, fixed targets, 20 paired seeds and excluded unsupported seven-day band\n")
  cat("PASS all matched-case infection/report dates, reclassifications and follow-up differences in the exported table\n")
}
