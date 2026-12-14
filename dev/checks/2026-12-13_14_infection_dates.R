# MF-08 oracle-date benchmark. prepare-one <out> <1:40> | assemble <out> |
# fit <out> <1:160> | status <out>. Run from package root.
Sys.setenv(MF5_FUNCTIONS_ONLY=1)
source("dev/checks/2026-12-13_13_infection_censoring.R")
mf8_histories<-file.path(mf5_root,"dev/results/2026-12-13_13_infection_censoring")
mf8_script<-"dev/checks/2026-12-13_14_infection_dates.R"
mf8_arms<-data.frame(arm=c("RR","IR","RI","II"),
  outcome_clock=c("report","infection","report","infection"),
  foi_clock=c("report","report","infection","infection"))

mf8_design<-function() {
  jobs<-do.call(rbind,lapply(seq_len(nrow(mf5_datasets)),function(i)
    merge(mf5_datasets[i,,drop=FALSE],mf8_arms,by=NULL)))
  rownames(jobs)<-NULL;jobs$censor<-0L;jobs$model<-"weekly"
  jobs$job<-seq_len(nrow(jobs));jobs$fit_seed<-1400000L+jobs$dataset_index*100L+match(jobs$arm,mf8_arms$arm)
  jobs$input<-paste0("inputs/",jobs$dataset,"_",jobs$arm,".rds")
  jobs$json<-paste0("inputs/",jobs$dataset,"_",jobs$arm,".json")
  jobs
}

mf8_populations<-function(pop,hist) {
  stopifnot(identical(as.character(pop$ind_id),as.character(hist$people$ind_id)))
  observed<-pop$infected & pop$time_of_reporting<=attr(pop,"study_end")
  origin<-hist$people$report_infection_day
  stopifnot(all(is.finite(origin[observed])),all(origin[observed]>=1),
    all(origin[observed]<=pop$time_of_reporting[observed]))
  rr<-ii<-pop
  rr$time_of_reporting<-ifelse(observed,pop$time_of_reporting,NA_real_)
  ii$time_of_reporting<-ifelse(observed,origin,NA_real_)
  rr$infected<-ii$infected<-observed
  list(report=rr,infection=ii,observed=observed)
}

mf8_seed_prevalence<-function(prevalence,pop,events,duration=7L) {
  seed<-events[events$seed & events$infection_day==0,,drop=FALSE]
  stopifnot(nrow(seed)==10L,!anyDuplicated(seed$ind_id))
  ag<-add_age_group(pop)$age_group[match(seed$ind_id,pop$ind_id)]
  tab<-table(ag)
  before<-sum(prevalence$n_infectious)
  for(g in names(tab)) {
    keep<-prevalence$day %in% (0:(duration-1L)) & as.character(prevalence$age_group)==g & prevalence$vax_status==0
    stopifnot(sum(keep)==duration)
    prevalence$n_infectious[keep]<-prevalence$n_infectious[keep]+as.numeric(tab[g])
  }
  stopifnot(sum(prevalence$n_infectious)-before==nrow(seed)*duration)
  prevalence
}

mf8_prepare_one<-function(out,index) {
  stopifnot(length(index)==1L,index %in% 1:40)
  pkgload::load_all(quiet=TRUE)
  j<-mf5_datasets[index,];rawfile<-file.path(mf5_simulations,paste0(j$dataset,".rds"))
  hf<-file.path(mf8_histories,"histories",paste0(j$dataset,".rds"))
  h<-readRDS(hf);raw<-readRDS(rawfile)
  stopifnot(h$verified,h$original_md5==unname(tools::md5sum(rawfile)))
  previous<-readRDS(file.path(mf5_previous,"manifest.rds"))
  hm<-readRDS(file.path(mf8_histories,"bundle/manifest.rds"))
  stopifnot(h$original_md5==unname(previous$original_simulation_hashes[j$dataset]),
    unname(tools::md5sum(hf))==unname(hm$history_hashes[file.path("histories",paste0(j$dataset,".rds"))]))
  pop<-ve_population(raw$sim);pops<-mf8_populations(pop,h);observed<-pops$observed
  ref<-readRDS(file.path(mf5_previous,"inputs",paste0(j$dataset,"_c0.rds")))
  sizes<-age_group_sizes(pop);fois<-list();unseeded<-list();foi_audits<-list()
  for(clock in c("report","infection")) {
    inc<-daily_incidence(pops[[clock]])
    stopifnot(sum(inc$n_cases)==sum(observed))
    prev<-daily_prevalence(inc,7,if(clock=="report")2 else 0)
    unseeded[[clock]]<-force_of_infection(prev,sizes,polymod_nl,theta=0,lag=1)
    prev<-mf8_seed_prevalence(prev,pop,h$events)
    fois[[clock]]<-force_of_infection(prev,sizes,polymod_nl,theta=0,lag=1)
    foi_audits[[clock]]<-data.frame(dataset=j$dataset,clock=clock,
      seeded_foi_day1_min=min(fois[[clock]]$Ibar[fois[[clock]]$day==1]),
      unchanged_after_day7=identical(fois[[clock]]$Ibar[fois[[clock]]$day>7],unseeded[[clock]]$Ibar[unseeded[[clock]]$day>7]))
    stopifnot(foi_audits[[clock]]$unchanged_after_day7,
      foi_audits[[clock]]$seeded_foi_day1_min>1e-10)
  }
  jobs<-mf8_design();jobs<-jobs[jobs$dataset==j$dataset,]
  b<-file.path(out,"bundle");dir.create(file.path(b,"inputs"),recursive=TRUE,showWarnings=FALSE)
  audits<-list();fixtures<-list();actual_weights<-list();actual_events<-list();pd_counts<-list()
  for(clock in c("report","infection")) {
    message("PREPARE ",j$dataset," ",clock)
    pd<-expand_person_days(counting_process(pops[[clock]]))
    # Compute cells once per endpoint clock, then replace the age/day offset.
    cells<-make_stan_data(pd,fois$report,calendar_bin_width=7L)$cells
    T<-length(ref$weights);stopifnot(max(cells$tvax_bin)==T,sum(cells$Y)==sum(observed),
      identical(sort(as.character(pd$ind_id[pd$event==1L])),sort(as.character(pop$ind_id[observed]))))
    byday<-function(x){ans<-numeric(T);v<-cells$vax_status==1L
      z<-rowsum(x[v],cells$tvax_bin[v],reorder=TRUE);ans[as.integer(rownames(z))]<-z[,1];ans}
    actual_weights[[clock]]<-byday(cells$n_persdays);actual_events[[clock]]<-byday(cells$Y)
    pd_counts[[clock]]<-nrow(pd)
    if(clock=="report")stopifnot(identical(actual_weights[[clock]],ref$weights),identical(actual_events[[clock]],ref$events))
    for(fc in c("report","infection")) {
      f<-fois[[fc]];key<-paste(cells$day,cells$age_group);fk<-paste(f$day,f$age_group)
      cells$Ibar<-f$Ibar[match(key,fk)];stopifnot(!anyNA(cells$Ibar))
      arm<-mf8_arms$arm[mf8_arms$outcome_clock==clock & mf8_arms$foi_clock==fc]
      data<-m45_data(cells,"weekly")
      if(arm=="RR") {
        check<-cells;u<-unseeded$report
        check$Ibar<-u$Ibar[match(key,paste(u$day,u$age_group))]
        stopifnot(identical(m45_data(check,"weekly"),ref$data$weekly),
          identical(data$exposure[-1,,drop=FALSE],ref$data$weekly$exposure[-1,,drop=FALSE]),
          identical(data$Y_calendar,ref$data$weekly$Y_calendar),identical(data$Y_vax,ref$data$weekly$Y_vax))
      }
      p<-list(dataset=j$dataset,scenario=j$scenario,seed=j$seed,censor=0L,arm=arm,
        outcome_clock=clock,foi_clock=fc,weights=ref$weights,actual_weights=actual_weights[[clock]],
        events=actual_events[[clock]],truth=ref$truth,data=list(weekly=data),
        weighting="Fixed uncensored reporting-reference person-time; actual likelihood risk sets follow the endpoint clock")
      q<-jobs[jobs$arm==arm,];m45_save(p,file.path(b,q$input));cmdstanr::write_stan_json(data,file.path(b,q$json))
      audits[[arm]]<-data.frame(dataset=j$dataset,scenario=j$scenario,seed=j$seed,arm=arm,
        outcome_clock=clock,foi_clock=fc,cases=sum(cells$Y),vaccinated_cases=sum(p$events),
        late_cases=sum(p$events[(0:(T-1))>=90]),person_days=nrow(pd),vaccinated_person_days=sum(p$actual_weights),
        first_week_cases=sum(p$events[2:8]),same_case_ids=TRUE,seed_infections_added=10L,
        event_cells_at_foi_floor=sum(cells$Y[cells$Ibar<=1e-10]),
        future_reports_excluded=sum(pop$infected & pop$time_of_reporting>attr(pop,"study_end")))
      if(j$seed %in% c(2026,12026))fixtures[[arm]]<-list(cells=as.data.frame(cells),input=p)
    }
    rm(pd);invisible(gc(FALSE))
  }
  delay<-pop$time_of_reporting[observed]-h$people$report_infection_day[observed]
  stopifnot(pd_counts$report-pd_counts$infection==sum(delay),
    sum(actual_events$report)-sum(actual_events$infection)==sum(h$people$report_from_prior),
    all(actual_weights$infection<=actual_weights$report))
  ca<-data.frame(dataset=j$dataset,scenario=j$scenario,seed=j$seed,cases=sum(observed),
    same_case_ids=TRUE,mean_delay=mean(delay),median_delay=median(delay),max_delay=max(delay),
    reclassified_to_unvaccinated=sum(h$people$report_from_prior),person_days_removed=sum(delay),
    known_infections_with_future_reports_excluded=sum(pop$infected & pop$time_of_reporting>attr(pop,"study_end")),
    distinct_report_generating_infections=length(unique(h$people$report_event_id[observed])))
  m45_save(list(input_audit=do.call(rbind,audits),clock_audit=ca,foi_audit=do.call(rbind,foi_audits),
    fixtures=fixtures),file.path(out,"prepared",paste0(j$dataset,".rds")))
}

mf8_references<-function() {
  a<-read.csv(file.path(mf5_previous,"design.csv"))
  a<-a[a$model=="weekly" & a$censor %in% c(0,7),]
  a$arm<-ifelse(a$censor==0,"original_R0","original_R7");a$bundle<-mf5_previous
  aa<-read.csv(file.path(mf8_histories,"bundle/design.csv"))
  aa<-aa[aa$model=="weekly" & aa$rule=="report_origin",]
  aa$arm<-"original_oracle";aa$bundle<-file.path(mf8_histories,"bundle")
  cols<-c("job","dataset","scenario","seed","model","censor","fit_seed","input","json","arm","bundle")
  rbind(a[cols],aa[cols])
}

mf8_assemble<-function(out) {
  b<-file.path(out,"bundle");stopifnot(!file.exists(file.path(b,"manifest.rds")))
  jobs<-mf8_design();stopifnot(all(file.exists(file.path(b,jobs$json))))
  prepared<-lapply(mf5_datasets$dataset,function(id)readRDS(file.path(out,"prepared",paste0(id,".rds"))))
  dir.create(file.path(b,"models"),showWarnings=FALSE)
  for(pair in list(c(file.path(mf5_previous,"run.R"),"run.R"),
    c(file.path(mf5_previous,"models/ve_mf04_mf05.stan"),"models/ve_mf04_mf05.stan"),c(mf8_script,"prepare.R")))
    stopifnot(file.copy(pair[1],file.path(b,pair[2])))
  write.csv(jobs,file.path(b,"design.csv"),row.names=FALSE)
  for(nm in c("input_audit","clock_audit","foi_audit"))write.csv(do.call(rbind,lapply(prepared,`[[`,nm)),
    file.path(b,paste0(gsub("_","-",nm),".csv")),row.names=FALSE)
  m45_save(unlist(lapply(prepared,`[[`,"fixtures"),recursive=FALSE),file.path(b,"preflight-fixtures.rds"))
  refs<-mf8_references();refs$summary_path<-file.path("results",sprintf("job_%04d",refs$job),"summary.rds")
  refs$summary_md5<-unname(tools::md5sum(file.path(refs$bundle,refs$summary_path)))
  stopifnot(nrow(refs)==120L,!anyNA(refs$summary_md5))
  write.csv(refs,file.path(b,"references.csv"),row.names=FALSE)
  previous<-m45_verify(mf5_previous,all=TRUE)
  hmanifest<-m45_verify(file.path(mf8_histories,"bundle"),all=TRUE)
  core<-c("run.R","models/ve_mf04_mf05.stan","prepare.R","design.csv","references.csv")
  manifest<-list(schema=1L,created="2026-12-13",jobs=160L,datasets=40L,core=core,
    hashes=m45_hash(b,c(core,jobs$input,jobs$json)),priors=m45_priors,plan=m45_plan,chains=4L,
    history_root=mf8_histories,history_hashes=hmanifest$history_hashes,
    original_simulation_hashes=previous$original_simulation_hashes,
    preparation_sources=m45_hash(mf5_root,c("R/prepare.R","R/foi.R","R/stan.R","data/polymod_nl.rda")),
    primary="Matched observed cases; RR/IR/RI/II factorial of endpoint and FoI clocks; all include identical seed prevalence",
    seeds="10 initial infections on day0, proxy prevalence on days0:6, added to both FoI clocks; no extra outcomes",
    weights="Fixed original uncensored reporting-reference person-time, including early bands",
    limitations="Oracle retiming conditional on reporting by day180. Does not add unreported/future cases, fit latent dates or use exact infectiousness/recovery histories.")
  m45_save(manifest,file.path(b,"manifest.rds"))
  readable<-manifest
  for(nm in c("hashes","history_hashes","original_simulation_hashes","preparation_sources"))readable[[nm]]<-as.list(readable[[nm]])
  jsonlite::write_json(readable,file.path(b,"manifest.json"),pretty=TRUE,auto_unbox=TRUE)
  invisible(m45_verify(b,all=TRUE));dir.create(file.path(b,"compiled"),showWarnings=FALSE)
  for(f in list.files(file.path(mf5_previous,"compiled"),full.names=TRUE))stopifnot(file.copy(f,file.path(b,"compiled",basename(f))))
  message("Prepared 160 new weekly fits and 120 saved reporting references.")
}

if(Sys.getenv("MF8_FUNCTIONS_ONLY","0")!="1") {
  args<-commandArgs(trailingOnly=TRUE);stopifnot(length(args)>=2L)
  stage<-args[1];out<-normalizePath(args[2],mustWork=FALSE);dir.create(out,recursive=TRUE,showWarnings=FALSE)
  if(stage=="prepare-one")mf8_prepare_one(out,as.integer(args[3]))
  else if(stage=="assemble")mf8_assemble(out)
  else if(stage=="fit"){ans<-m45_fit(file.path(out,"bundle"),as.integer(args[3]));if(!ans$diagnostic$reliable)quit(status=2L)}
  else if(stage=="status")print(m45_status(file.path(out,"bundle")))
  else stop("Unknown stage: ",stage)
}
