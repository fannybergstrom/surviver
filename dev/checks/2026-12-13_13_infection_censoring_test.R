args<-commandArgs(trailingOnly=TRUE);stopifnot(length(args)==1L)
out<-normalizePath(args[1]);b<-file.path(out,"bundle")
Sys.setenv(MF5_ANALYSIS_FUNCTIONS_ONLY=1)
source("dev/checks/2026-12-13_13_infection_censoring_analysis.R")
invisible(m45_verify(b,all=TRUE));pkgload::load_all(quiet=TRUE)
j<-read.csv(file.path(b,"design.csv"));a<-read.csv(file.path(b,"rule-audit.csv"))
r<-read.csv(file.path(b,"replay-audit.csv"))
stopifnot(nrow(j)==160L,length(unique(j$dataset))==40L,!anyDuplicated(j$fit_seed),
  nrow(a)==200L,nrow(r)==40L,all(r$identical_observations),all(r$identical_parameters),
  all(r$state_date_agreement))
stopifnot(all(a$removed_prior_reports+a$removed_genuine_post_reports==a$removed_cases),
  all(a$removed_prior_reports+a$missed_prior_reports==a$true_prior_reports),
  all(a$removed_cases<=a$affected_people),
  all(a$removed_cases[a$rule=="window_0"]==0L),
  all(a$removed_genuine_post_reports[a$rule=="report_origin"]==0L),
  all(a$missed_prior_reports[a$rule %in% mf5_rules]==0L))
cat("PASS all 40 exact replays, 160 jobs and 200 rule-classification audits\n")

# Reinfection can overwrite infection_day while retaining an earlier onset.
p<-data.frame(ind_id=letters[1:7],time_of_vaccination=c(rep(20,5),170,20),
  time_of_reporting=c(25,27,25,23,28,184,15),vaccinated=TRUE,infected=TRUE)
attr(p,"study_end")<-180
e<-data.frame(ind_id=c("a","b","b","c","c","d","e","f","g"),
  infection_day=c(18,5,22,18,21,20,23,171,10),seed=FALSE,
  symptomatic=c(TRUE,FALSE,TRUE,TRUE,FALSE,TRUE,TRUE,TRUE,TRUE),
  symptom_day=c(23,NA,25,22,NA,22,25,175,12))
z<-mf5_classify(p,e)
stopifnot(identical(z$ind_id[z$prior_infection],c("a","b","c","d","g")),
  identical(mf5_ids(z,"report_origin"),c("a","c","d")),
  identical(z$ind_id[z$report_from_post],c("b","e")))
aa<-mf5_audit_rule(p,z,mf5_ids(z,"prior_infection"),"prior_infection")
bb<-mf5_audit_rule(p,z,mf5_ids(z,"report_origin"),"report_origin")
stopifnot(aa$removed_prior_reports==3L,aa$removed_genuine_post_reports==1L,
  bb$removed_prior_reports==3L,bb$removed_genuine_post_reports==0L)
cat("PASS reinfection/onset attribution, vaccination-day boundary, future reports and already-ended follow-up\n")

raw<-readRDS(file.path(mf5_simulations,"waning_2026_random.rds"));h<-mf5_load(raw)
set.seed(13);rng_before<-.Random.seed
h$.mf5_record(data.frame(row.names=c("a","b")),c(TRUE,FALSE),18,c(TRUE,FALSE),c(5,3))
h$.mf5_seed(data.frame(row.names=c("a","b")),1L,0)
stopifnot(identical(rng_before,.Random.seed))
cat("PASS event observers consume no random draws\n")

fixtures<-readRDS(file.path(b,"preflight-fixtures.rds"));set.seed(13052026);err<-0;nchecks<-0L
for(f in fixtures)for(model in m45_models)for(k in 1:10) {
  cells<-f$cells;d<-f$input$data[[model]]
  beta<-rnorm(d$C,-3,.25);g<-rnorm(d$T_vax,-1,.3);effect<-g;effect[1]<-0
  ix<-if(model=="weekly")cells$calendar_bin else rep(1,nrow(cells))
  eta<-beta[ix]+g[cells$tvax_bin]*cells$vax_status
  full<-sum(cells$Y*eta-cells$n_persdays*cells$Ibar*exp(eta))
  compact<-sum(d$Y_calendar*beta)+sum(d$Y_vax*effect)-sum(exp(beta)*as.numeric(d$exposure%*%exp(effect)))
  err<-max(err,abs(full-compact));stopifnot(abs(full-compact)<1e-7);nchecks<-nchecks+1L
}
stopifnot(length(fixtures)==8L,nchecks==160L)
cat("PASS both oracle likelihoods against full cells:",nchecks,"checks; max difference",err,"\n")

for(id in unique(j$dataset)) {
  ref<-readRDS(file.path(mf5_previous,"inputs",paste0(id,"_c0.rds")))
  for(rule in mf5_rules) {
    q<-readRDS(file.path(b,"inputs",paste0(id,"_",rule,".rds")))
    stopifnot(identical(q$weights,ref$weights),identical(q$truth,ref$truth),
      all(q$actual_weights<=q$weights),all(q$events<=ref$events))
  }
}
cat("PASS fixed common reference weights/truth and case/person-time removal for all 80 oracle inputs\n")

report_manifest<-file.path(out,"report","report-manifest.json")
if(file.exists(report_manifest) && isTRUE(jsonlite::fromJSON(report_manifest)$complete)) {
  e<-read.csv(file.path(out,"report","estimates.csv"));s<-read.csv(file.path(out,"report","summary.csv"))
  stopifnot(nrow(e)==3200L,nrow(s)==160L,all(s$n_completed==20L),all(s$n_valid==20L),
    all(e$common_support),all(e$lower<=e$estimate),all(e$estimate<=e$upper))
  for(q in split(e,interaction(e$dataset,e$band,drop=TRUE)))
    stopifnot(nrow(q)==10L,length(unique(q$truth))==1L,length(unique(q$reference_person_days))==1L)
  for(nm in c("contrasts-versus-seven","contrasts-versus-report-oracle")) {
    q<-read.csv(file.path(out,"report",paste0(nm,".csv")))
    stopifnot(nrow(q)==128L,all(q$n_paired==20L))
  }
  events<-read.csv(gzfile(file.path(out,"report","infection-events.csv.gz")))
  people<-read.csv(gzfile(file.path(out,"report","vaccinated-truth.csv.gz")))
  relationships<-read.csv(file.path(out,"report","rule-relationships.csv"))
  stopifnot(nrow(relationships)==40L,all(relationships$report_oracle_subset_window14),
    all(relationships$extra_cases_all_genuine_post),
    sum(relationships$extra_window14_cases)==sum(a$removed_genuine_post_reports[a$rule=="window_14"]))
  stopifnot(nrow(events)==sum(r$infection_events),nrow(people)==sum(r$vaccinated))
  key<-paste(events$dataset,events$event_id)
  stopifnot(!anyDuplicated(key))
  reported<-people[people$observed_vaccinated_case,]
  ix<-match(paste(reported$dataset,reported$report_event_id),key)
  stopifnot(!anyNA(ix),all(events$symptomatic[ix]),
    all(events$infection_day[ix]==reported$report_infection_day),
    all(events$symptom_day[ix]<=reported$time_of_reporting),
    all((events$infection_day[ix]<=reported$time_of_vaccination)==reported$report_from_prior))
  cat("PASS full report: 400 fits, 20 paired seeds, identical targets under all five rules\n")
  cat("PASS exported complete event histories and report-source links for every observed vaccinated case\n")
}
