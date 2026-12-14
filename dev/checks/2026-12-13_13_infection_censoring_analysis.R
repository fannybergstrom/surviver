# MF-05: prepare-one <out> <1:40> | assemble <out> | fit <out> <1:160> | status <out>.
Sys.setenv(MF5_FUNCTIONS_ONLY="1")
source("dev/checks/2026-12-13_13_infection_censoring.R")
mf5_analysis_script<-"dev/checks/2026-12-13_13_infection_censoring_analysis.R"
mf5_rules<-c("prior_infection","report_origin")

mf5_design<-function() {
  jobs<-do.call(rbind,lapply(seq_len(nrow(mf5_datasets)),function(i)
    merge(mf5_datasets[i,,drop=FALSE],expand.grid(rule=mf5_rules,model=m45_models,stringsAsFactors=FALSE),by=NULL)))
  rownames(jobs)<-NULL;jobs$censor<-0L;jobs$job<-seq_len(nrow(jobs))
  jobs$fit_seed<-1300000L+jobs$dataset_index*100L+match(jobs$rule,mf5_rules)*10L+match(jobs$model,m45_models)
  jobs$input<-paste0("inputs/",jobs$dataset,"_",jobs$rule,".rds")
  jobs$json<-paste0("inputs/",jobs$dataset,"_",jobs$rule,"_",jobs$model,".json")
  jobs
}

mf5_ids<-function(z,rule) {
  keep<-switch(rule,prior_infection=z$prior_infection,report_origin=z$report_from_prior,
    stop("Unknown oracle: ",rule))
  as.character(z$ind_id[keep])
}

mf5_audit_rule<-function(pop,z,ids,rule) {
  selected<-as.character(z$ind_id) %in% ids
  end<-ifelse(z$infected & z$time_of_reporting<=attr(pop,"study_end"),
    z$time_of_reporting,attr(pop,"study_end"))
  affected<-selected & z$vaccinated & z$time_of_vaccination<end
  case<-z$observed_vaccinated_case
  n_pre<-sum(z$report_from_prior);n_post<-sum(z$report_from_post)
  removed_pre<-sum(affected & z$report_from_prior);removed_post<-sum(affected & z$report_from_post)
  data.frame(rule=rule,selected_people=sum(selected),affected_people=sum(affected),
    removed_cases=sum(affected & case),removed_prior_reports=removed_pre,
    removed_genuine_post_reports=removed_post,missed_prior_reports=n_pre-removed_pre,
    true_prior_reports=n_pre,true_post_reports=n_post,
    sensitivity=if(n_pre)removed_pre/n_pre else NA_real_,
    post_report_loss=if(n_post)removed_post/n_post else NA_real_,
    positive_predictive_value=if(removed_pre+removed_post)removed_pre/(removed_pre+removed_post) else NA_real_,
    censored_without_observed_report=sum(affected & !case),
    removed_vaccinated_person_days=sum((end-z$time_of_vaccination)[affected]))
}

mf5_prepare_one<-function(out,index) {
  stopifnot(length(index)==1L,index %in% 1:40)
  pkgload::load_all(quiet=TRUE)
  j<-mf5_datasets[index,];rawfile<-file.path(mf5_simulations,paste0(j$dataset,".rds"))
  raw<-readRDS(rawfile);hf<-file.path(out,"histories",paste0(j$dataset,".rds"));hist<-readRDS(hf)
  stopifnot(hist$verified,hist$original_md5==unname(tools::md5sum(rawfile)),
    hist$observer_md5==unname(tools::md5sum(mf5_script)))
  pop<-ve_population(raw$sim);z<-hist$people
  stopifnot(identical(as.character(pop$ind_id),as.character(z$ind_id)))
  foi<-force_of_infection(daily_prevalence(daily_incidence(pop),7,2),age_group_sizes(pop),polymod_nl,theta=0,lag=1)
  ref<-readRDS(file.path(mf5_previous,"inputs",paste0(j$dataset,"_c0.rds")))
  jobs<-mf5_design();jobs<-jobs[jobs$dataset==j$dataset,]
  b<-file.path(out,"bundle");dir.create(file.path(b,"inputs"),recursive=TRUE,showWarnings=FALSE)
  audits<-list();fixtures<-list()
  for(rule in c("window_0","window_7","window_14",mf5_rules)) {
    ids<-if(grepl("window_",rule))m45_censor_ids(pop,as.integer(sub("window_","",rule))) else mf5_ids(z,rule)
    a<-mf5_audit_rule(pop,z,ids,rule)
    audits[[rule]]<-cbind(j[,c("dataset","scenario","seed")],a)
    if(!rule %in% mf5_rules)next
    message("PREPARE ",j$dataset," ",rule)
    pd<-expand_person_days(counting_process(pop,censor_at_vaccination=ids))
    cells<-make_stan_data(pd,foi,calendar_bin_width=7L)$cells
    T<-length(ref$weights);stopifnot(max(cells$tvax_bin)==T)
    byday<-function(x){ans<-numeric(T);v<-cells$vax_status==1L
      q<-rowsum(x[v],cells$tvax_bin[v],reorder=TRUE);ans[as.integer(rownames(q))]<-q[,1];ans}
    actual_weights<-byday(cells$n_persdays);events<-byday(cells$Y)
    data<-lapply(stats::setNames(m45_models,m45_models),function(m)m45_data(cells,m))
    stopifnot(identical(data$weekly$exposure[,1],ref$data$weekly$exposure[,1]),
      identical(data$weekly$Y_vax[1],ref$data$weekly$Y_vax[1]),
      sum(ref$weights)-sum(actual_weights)==a$removed_vaccinated_person_days,
      sum(ref$events)-sum(events)==a$removed_cases,
      sum(cells$Y)==sum(pd$event),sum(cells$n_persdays)==nrow(pd))
    p<-list(dataset=j$dataset,scenario=j$scenario,seed=j$seed,censor=0L,rule=rule,
      weights=ref$weights,actual_weights=actual_weights,events=events,truth=ref$truth,data=data,
      weighting="Fixed uncensored reference person-time for all comparative targets; actual exposure remains rule-specific",
      audit=cbind(a,actual_person_days=sum(cells$n_persdays),actual_cases=sum(cells$Y),
        late_cases=sum(events[(0:(T-1))>=90]),reference_day15_person_days=sum(ref$weights[16:T]),
        actual_day15_person_days=sum(actual_weights[16:T])))
    q<-jobs[jobs$rule==rule,];m45_save(p,file.path(b,unique(q$input)))
    for(k in seq_len(nrow(q)))cmdstanr::write_stan_json(p$data[[q$model[k]]],file.path(b,q$json[k]))
    if(j$seed %in% c(2026,12026))fixtures[[rule]]<-list(cells=cells,input=p)
    rm(pd);invisible(gc(FALSE))
  }
  m45_save(list(audits=do.call(rbind,audits),fixtures=fixtures,
    history_md5=unname(tools::md5sum(hf))),file.path(out,"prepared",paste0(j$dataset,".rds")))
}

mf5_assemble<-function(out) {
  b<-file.path(out,"bundle");stopifnot(!file.exists(file.path(b,"manifest.rds")))
  previous<-m45_verify(mf5_previous,all=TRUE)
  jobs<-mf5_design();stopifnot(nrow(jobs)==160L,all(file.exists(file.path(b,jobs$json))))
  prepared<-lapply(mf5_datasets$dataset,function(id)readRDS(file.path(out,"prepared",paste0(id,".rds"))))
  histories<-lapply(mf5_datasets$dataset,function(id)readRDS(file.path(out,"histories",paste0(id,".rds"))))
  stopifnot(all(vapply(histories,function(h)h$verified,logical(1))))
  dir.create(file.path(b,"models"),showWarnings=FALSE)
  for(pair in list(c(file.path(mf5_previous,"run.R"),"run.R"),
    c(file.path(mf5_previous,"models/ve_mf04_mf05.stan"),"models/ve_mf04_mf05.stan"),
    c(mf5_script,"replay.R"),c(mf5_analysis_script,"prepare.R")))
    stopifnot(file.copy(pair[1],file.path(b,pair[2])))
  write.csv(jobs,file.path(b,"design.csv"),row.names=FALSE)
  audits<-do.call(rbind,lapply(prepared,`[[`,"audits"))
  write.csv(audits,file.path(b,"rule-audit.csv"),row.names=FALSE)
  write.csv(do.call(rbind,lapply(histories,`[[`,"audit")),file.path(b,"replay-audit.csv"),row.names=FALSE)
  m45_save(unlist(lapply(prepared,`[[`,"fixtures"),recursive=FALSE),file.path(b,"preflight-fixtures.rds"))
  oldjobs<-read.csv(file.path(mf5_previous,"design.csv"))
  oldpaths<-file.path("results",sprintf("job_%04d",oldjobs$job),"summary.rds")
  core<-c("run.R","models/ve_mf04_mf05.stan","design.csv","replay.R","prepare.R")
  paths<-c(core,unique(jobs$input),jobs$json)
  manifest<-list(schema=1L,created="2026-12-13",jobs=160L,datasets=40L,core=core,
    hashes=m45_hash(b,paths),priors=m45_priors,plan=m45_plan,chains=4L,
    reference_bundle=mf5_previous,reference_manifest_md5=unname(tools::md5sum(file.path(mf5_previous,"manifest.rds"))),
    reference_fit_hashes=m45_hash(mf5_previous,oldpaths),
    history_hashes=m45_hash(out,file.path("histories",paste0(mf5_datasets$dataset,".rds"))),
    original_simulation_hashes=previous$original_simulation_hashes,
    primary="Fixed uncensored-reference weights, days15+ and90+; both constant and weekly models",
    oracle_definitions=c(prior_infection="Any infection by vaccination day; all such vaccinees censored at vaccination",
      report_origin="Observed vaccinated report arose from infection by vaccination day; censor at vaccination"),
    caveat="Infection-day <= vaccination-day means infection already present at the start of the next simulation chunk. Reports remain outcomes; no infection-to-report delay model is fitted.")
  m45_save(manifest,file.path(b,"manifest.rds"))
  jsonlite::write_json(manifest,file.path(b,"manifest.json"),pretty=TRUE,auto_unbox=TRUE)
  invisible(m45_verify(b,all=TRUE))
  # Reuse the identical local executable; scientific model and fitter unchanged.
  dir.create(file.path(b,"compiled"),showWarnings=FALSE)
  for(f in list.files(file.path(mf5_previous,"compiled"),full.names=TRUE))
    stopifnot(file.copy(f,file.path(b,"compiled",basename(f))))
  message("Prepared 160 new fits; 240 reference fits will be reused with verified hashes.")
}

if(Sys.getenv("MF5_ANALYSIS_FUNCTIONS_ONLY","0")!="1") {
  args<-commandArgs(trailingOnly=TRUE);stopifnot(length(args)>=2L)
  stage<-args[1];out<-normalizePath(args[2],mustWork=TRUE)
  if(stage=="prepare-one")mf5_prepare_one(out,as.integer(args[3]))
  else if(stage=="assemble")mf5_assemble(out)
  else if(stage=="fit") {
    ans<-m45_fit(file.path(out,"bundle"),as.integer(args[3]));if(!ans$diagnostic$reliable)quit(status=2L)
  } else if(stage=="status")print(m45_status(file.path(out,"bundle")))
  else stop("Unknown stage: ",stage)
}
