# MF-05 history replay. Run from package root: replay <out> <dataset index 1:40>.
# Replays use the exact archived simulator, with deterministic event observers
# inserted into function bodies in memory. Original simulator files are untouched.
mf5_root <- normalizePath(getwd())
.libPaths(c(file.path(mf5_root,"dev/results/2026-12-07_08_calendar/library"),
  file.path(mf5_root,"dev/results/2026-12-07_10_targeted_vaccination/library"),.libPaths()))
Sys.setenv(MF45_FUNCTIONS_ONLY="1")
mf5_previous <- file.path(mf5_root,"dev/results/2026-12-13_12_mf04_mf05/bundle")
source(file.path(mf5_previous,"run.R"))
mf5_simulations <- file.path(mf5_root,"dev/results/2026-12-07_10_targeted_vaccination")
mf5_hp <- normalizePath(Sys.getenv("HERMES_PATH",file.path(mf5_simulations,"ibm_hermes")))
mf5_datasets <- unique(m45_design()[,c("dataset_index","dataset","scenario","seed")])
mf5_script <- "dev/checks/2026-12-13_13_infection_censoring.R"

mf5_load <- function(reference) {
  base<-reference$provenance$base_commit
  files<-c("lib/ibm_core.R","lib/ibm_waning_scenario.R")
  actual<-unname(tools::md5sum(file.path(mf5_hp,files)))
  stopifnot(identical(actual,unname(reference$provenance$source_md5)))
  changes<-system2("git",c("-C",shQuote(mf5_hp),"diff","--name-only",base),stdout=TRUE)
  stopifnot(!length(setdiff(changes,files)))
  h<-new.env(parent=globalenv())
  withr::with_dir(mf5_hp,{
    sys.source("lib/ibm_core.R",envir=h)
    sys.source("lib/ibm_waning_scenario.R",envir=h)
  })
  h$.mf5_events<-list();h$.mf5_n<-0L
  h$.mf5_record<-function(pop,infected,day,symptoms,onsets) {
    ii<-which(infected);if(!length(ii))return(invisible(NULL))
    h$.mf5_n<-h$.mf5_n+1L
    h$.mf5_events[[h$.mf5_n]]<-data.frame(ind_id=rownames(pop)[ii],
      infection_day=as.numeric(day),seed=FALSE,symptomatic=symptoms[ii],
      symptom_day=ifelse(symptoms[ii],day+onsets[ii],NA_real_))
    invisible(NULL)
  }
  h$.mf5_seed<-function(pop,ii,day) {
    if(!length(ii))return(invisible(NULL))
    h$.mf5_n<-h$.mf5_n+1L
    h$.mf5_events[[h$.mf5_n]]<-data.frame(ind_id=rownames(pop)[ii],
      infection_day=as.numeric(day),seed=TRUE,symptomatic=FALSE,symptom_day=NA_real_)
    invisible(NULL)
  }
  # Match exact parsed assignments; fail rather than instrument unfamiliar code.
  for(nm in c("run_ibm","rerun_ibm")) {
    n_event<-0L;n_seed<-0L
    visit<-function(x) {
      if(!is.call(x))return(x)
      if(identical(x[[1]],as.name("<-"))) {
        lhs<-paste(deparse(x[[2]],width.cutoff=500L),collapse="")
        if(lhs=="pop_data$time_of_symptom_onset[new_infections & symptoms]") {
          n_event<<-n_event+1L
          return(bquote({.(x);.mf5_record(pop_data,new_infections,day,symptoms,symptom_onsets)}))
        }
        if(lhs=="pop_data$time_of_infection[seed_ids]") {
          n_seed<<-n_seed+1L;day_expr<-x[[3]]
          return(bquote({.(x);.mf5_seed(pop_data,seed_ids,.(day_expr))}))
        }
      }
      for(i in seq_along(x)[-1L])if(is.call(x[[i]]))x[[i]]<-visit(x[[i]])
      x
    }
    body(h[[nm]])<-visit(body(h[[nm]]));stopifnot(n_event==1L,n_seed==1L)
  }
  h
}

mf5_classify <- function(pop,events) {
  events$event_id<-seq_len(nrow(events))
  # Reports are drawn from the final stored symptom onset. A later asymptomatic
  # reinfection need not overwrite that onset, so final infection_day is unsafe.
  sy<-events[events$symptomatic,];last<-sy[!duplicated(sy$ind_id,fromLast=TRUE),]
  z<-as.data.frame(pop);z$report_infection_day<-last$infection_day[match(z$ind_id,last$ind_id)]
  z$report_event_id<-last$event_id[match(z$ind_id,last$ind_id)]
  first<-tapply(events$infection_day,events$ind_id,min)
  z$first_infection_day<-as.numeric(first[as.character(z$ind_id)])
  z$prior_infection<-z$vaccinated & !is.na(z$first_infection_day) &
    z$first_infection_day<=z$time_of_vaccination
  z$observed_vaccinated_case<-z$vaccinated & z$infected &
    z$time_of_reporting>z$time_of_vaccination & z$time_of_reporting<=attr(pop,"study_end")
  z$report_from_prior<-z$observed_vaccinated_case &
    z$report_infection_day<=z$time_of_vaccination
  z$report_from_post<-z$observed_vaccinated_case &
    z$report_infection_day>z$time_of_vaccination
  stopifnot(all(!is.na(z$report_infection_day[z$infected])),
    all((z$report_from_prior | z$report_from_post)==z$observed_vaccinated_case),
    !any(z$report_from_prior & z$report_from_post))
  z
}

mf5_replay <- function(out,index) {
  stopifnot(length(index)==1L,!is.na(index),index %in% 1:40)
  j<-mf5_datasets[index,];stopifnot(nrow(j)==1L)
  source_file<-file.path(mf5_simulations,paste0(j$dataset,".rds"))
  dest<-file.path(out,"histories",paste0(j$dataset,".rds"))
  if(file.exists(dest)) {
    old<-readRDS(dest);stopifnot(identical(old$original_md5,unname(tools::md5sum(source_file))))
    message("REUSE history ",j$dataset);return(invisible(old))
  }
  raw<-readRDS(source_file);h<-mf5_load(raw)
  od<-file.path(out,"replay-raw",j$dataset);dir.create(od,recursive=TRUE,showWarnings=FALSE)
  message("REPLAY ",j$dataset," ",Sys.time());start<-Sys.time()
  grDevices::pdf(file.path(od,"replay-diagnostic.pdf"))
  sc<-tryCatch(h$simulate_waning_scenario(ve_floor=raw$sim$params$ve_floor,rng_seed=j$seed,
    vaccine_priority="random",single_dose=TRUE,output_dir=od),finally=grDevices::dev.off())
  tables<-list(demographic=sc$demographic_data,vaccination=sc$vaccination_data,
    incidence=sc$incidence_data_reduced)
  for(nm in names(tables))stopifnot(identical(tables[[nm]][setdiff(names(tables[[nm]]),"time")],raw$sim[[nm]]))
  stopifnot(identical(sc$params[setdiff(names(sc$params),"output_dir")],raw$sim$params),
    identical(sc$study_end,raw$sim$study_end))
  events<-do.call(rbind,h$.mf5_events);rownames(events)<-NULL
  final<-readRDS(file.path(od,"pop_data_intervention16.rds"))
  pop<-ve_population(raw$sim);z<-mf5_classify(pop,events)
  sy<-events[events$symptomatic,];last<-sy[!duplicated(sy$ind_id,fromLast=TRUE),]
  ix<-match(last$ind_id,rownames(final))
  stopifnot(identical(as.numeric(last$symptom_day),as.numeric(final$time_of_symptom_onset[ix])))
  latest<-tapply(events$infection_day,events$ind_id,max)
  stopifnot(identical(as.numeric(latest),as.numeric(final$time_of_infection[match(names(latest),rownames(final))])))
  prev<-readRDS(file.path(od,"pop_data.rds"));states<-character()
  stopifnot(unname(tools::md5sum(file.path(od,"pop_data.rds")))==raw$audit$initial_hash)
  for(k in 1:16) {
    cur<-readRDS(file.path(od,paste0("pop_data_intervention",k,".rds")))
    ii<-which(!is.na(cur$time_of_vaccination) & is.na(prev$time_of_vaccination))
    states[rownames(prev)[ii]]<-prev$health[ii];prev<-cur
  }
  v<-z$vaccinated
  stopifnot(identical(unname(states[as.character(z$ind_id[v])] %in% c("I","R")),unname(z$prior_infection[v])))
  audit<-data.frame(dataset=j$dataset,scenario=j$scenario,seed=j$seed,
    identical_observations=TRUE,identical_parameters=TRUE,state_date_agreement=TRUE,
    infection_events=nrow(events),ever_infected=length(unique(events$ind_id)),
    reinfected_people=sum(table(events$ind_id)>1L),vaccinated=sum(v),
    prior_infection_at_vaccination=sum(z$prior_infection),
    vaccinated_cases=sum(z$observed_vaccinated_case),prior_origin_cases=sum(z$report_from_prior),
    post_origin_cases=sum(z$report_from_post),
    prior_people_with_post_origin_report=sum(z$prior_infection & z$report_from_post),
    final_date_misclassifies=sum(z$observed_vaccinated_case &
      (final$time_of_infection[match(z$ind_id,rownames(final))]<=z$time_of_vaccination)!=z$report_from_prior),
    elapsed_seconds=as.numeric(difftime(Sys.time(),start,units="secs")))
  ans<-list(events=events,people=z,audit=audit,state_at_vaccination=states,
    original_md5=unname(tools::md5sum(source_file)),
    observer_md5=unname(tools::md5sum(mf5_script)),
    simulator_sources=raw$provenance$source_md5,R=R.version.string,
    rng_kind=RNGkind(),verified=TRUE)
  m45_save(ans,dest)
  # Compact event history and per-person truth are retained; large simulator
  # state matrices are discarded only after every reproduction audit passes.
  unlink(od,recursive=TRUE);print(audit);invisible(ans)
}

if(Sys.getenv("MF5_FUNCTIONS_ONLY","0")!="1") {
  args<-commandArgs(trailingOnly=TRUE)
  stopifnot(length(args)>=2L)
  stage<-args[1];out<-normalizePath(args[2],mustWork=FALSE)
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  if(stage=="replay") {
    pkgload::load_all(quiet=TRUE);mf5_replay(out,as.integer(args[3]))
  }
  else stop("Stage not implemented: ",stage)
}
