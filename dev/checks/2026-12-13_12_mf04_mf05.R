# MF-04/MF-05. CLI: Rscript <this file> prepare|compile|fit|status <bundle> [job]
# A prepared bundle contains run.R, report.R, model, all inputs and Slurm
# scripts. Cluster fitting needs no simulator, package checkout or raw data.

m45_priors <- list(gamma_initial_mean=-1,gamma_initial_sd=1,
  sigma_gamma_prior_scale=.5,sigma_beta_prior_scale=.5)
m45_plan <- data.frame(attempt=1:3,warmup=c(1000L,2000L,2000L),
  sampling=c(1000L,1000L,2000L),adapt_delta=c(.995,.999,.999),depth=c(12L,13L,14L))
m45_bands <- list(`1-7`=1:7,`8-14`=8:14,`15-29`=15:29,`30-44`=30:44,
  `45-59`=45:59,`60-89`=60:89,`90-119`=90:119,`120+`=120:1000,
  `15+`=15:1000,`90+`=90:1000)
m45_models <- c("constant","weekly")
m45_script <- "dev/checks/2026-12-13_12_mf04_mf05.R"
m45_report_script <- "dev/checks/2026-12-13_12_mf04_mf05_report.R"
m45_stan <- "dev/checks/models/ve_mf04_mf05.stan"

m45_save <- function(x,path) {
  dir.create(dirname(path),recursive=TRUE,showWarnings=FALSE)
  tmp <- tempfile("atomic-",tmpdir=dirname(path))
  saveRDS(x,tmp,compress="gzip");stopifnot(file.rename(tmp,path))
}
m45_hash <- function(root,paths) stats::setNames(unname(tools::md5sum(file.path(root,paths))),paths)
m45_require <- function(pkgs) {
  missing <- pkgs[!vapply(pkgs,requireNamespace,logical(1),quietly=TRUE)]
  if(length(missing))stop("Install required R packages: ",paste(missing,collapse=", "))
}
m45_censor_ids <- function(pop,window) {
  if(window==0L)return(character())
  gap<-pop$time_of_reporting-pop$time_of_vaccination
  keep<-pop$vaccinated & pop$infected & !is.na(gap) & gap>0 & gap<=window &
    pop$time_of_reporting<=attr(pop,"study_end")
  as.character(pop$ind_id[keep])
}
m45_design <- function() {
  sims <- expand.grid(seed=2026L+1000L*(0:19),scenario=c("waning","no_waning"),stringsAsFactors=FALSE)
  sims$dataset_index <- seq_len(nrow(sims))
  sims$dataset <- paste(sims$scenario,sims$seed,"random",sep="_")
  jobs <- do.call(rbind,lapply(seq_len(nrow(sims)),function(i)
    merge(sims[i,,drop=FALSE],expand.grid(censor=c(0L,7L,14L),model=m45_models,stringsAsFactors=FALSE),by=NULL)))
  rownames(jobs)<-NULL
  jobs$job <- seq_len(nrow(jobs))
  jobs$fit_seed <- 1200000L+jobs$dataset_index*100L+match(jobs$censor,c(0,7,14))*10L+match(jobs$model,m45_models)
  jobs$input <- paste0("inputs/",jobs$dataset,"_c",jobs$censor,".rds")
  jobs$json <- paste0("inputs/",jobs$dataset,"_c",jobs$censor,"_",jobs$model,".json")
  jobs
}

m45_data <- function(cells,model) {
  stopifnot(all((cells$tvax_bin>1L)==(cells$vax_status==1L)))
  C <- if(model=="weekly")max(cells$calendar_bin) else 1L
  T <- max(cells$tvax_bin)
  w <- if(model=="weekly")cells$calendar_bin else rep(1L,nrow(cells))
  key <- w+(cells$tvax_bin-1L)*C
  exp_sum <- rowsum(cells$n_persdays*cells$Ibar,key,reorder=TRUE)
  exposure <- matrix(0,C,T)
  exposure[as.integer(rownames(exp_sum))] <- exp_sum[,1]
  sum_by <- function(x,g,n) {
    a<-numeric(n); z<-rowsum(x,g,reorder=TRUE); a[as.integer(rownames(z))]<-z[,1];a
  }
  c(list(use_calendar=as.integer(model=="weekly"),C=C,T_vax=T,
    Y_calendar=array(sum_by(cells$Y,w,C),dim=C),Y_vax=sum_by(cells$Y,cells$tvax_bin,T),
    exposure=exposure),m45_priors)
}

m45_verify <- function(bundle,job=NULL,all=FALSE) {
  manifest <- readRDS(file.path(bundle,"manifest.rds"))
  paths <- names(manifest$hashes)
  if(!all)paths<-unique(c(manifest$core,if(!is.null(job))c(job$input,job$json)))
  stopifnot(all(paths %in% names(manifest$hashes)))
  if(!identical(manifest$hashes[paths],m45_hash(bundle,paths)))stop("Bundle inputs/code changed; use a fresh bundle.")
  manifest
}

m45_prepare <- function(bundle,sim_root) {
  m45_require(c("pkgload","cmdstanr","jsonlite"))
  if(file.exists(file.path(bundle,"manifest.rds")))stop("Bundle exists. Use a fresh directory or resume compile/fit.")
  pkgload::load_all(quiet=TRUE)
  dir.create(file.path(bundle,"inputs"),recursive=TRUE,showWarnings=FALSE)
  dir.create(file.path(bundle,"models"),showWarnings=FALSE)
  jobs<-m45_design()
  for(pair in list(c(m45_script,"run.R"),c(m45_report_script,"report.R"),c(m45_stan,"models/ve_mf04_mf05.stan")))
    stopifnot(file.copy(pair[1],file.path(bundle,pair[2])))
  dir.create(file.path(bundle,"slurm"),showWarnings=FALSE)
  for(f in list.files("dev/checks/slurm/mf04-mf05",full.names=TRUE))stopifnot(file.copy(f,file.path(bundle,"slurm",basename(f))))
  ids<-unique(jobs$dataset)
  sim_hash<-stats::setNames(unname(tools::md5sum(file.path(sim_root,paste0(ids,".rds")))),ids)
  stopifnot(!anyNA(sim_hash))
  audits<-list(); checks<-list()
  for(id in ids) {
    message("PREPARE ",id)
    raw<-readRDS(file.path(sim_root,paste0(id,".rds")));sim<-raw$sim
    stopifnot(raw$policy=="random",sim$params$single_dose)
    pop<-ve_population(sim)
    foi<-force_of_infection(daily_prevalence(daily_incidence(pop),7,2),age_group_sizes(pop),polymod_nl,theta=0,lag=1)
    prepared<-list(); common_cells<-NULL
    for(window in c(0L,7L,14L)) {
      ids_censored<-m45_censor_ids(pop,window)
      pd<-expand_person_days(counting_process(pop,censor_at_vaccination=ids_censored))
      cells<-make_stan_data(pd,foi,calendar_bin_width=7L)$cells
      cells$dsv<-cells$tvax_bin-1L
      stopifnot(sum(cells$Y)==sum(pd$event),sum(cells$n_persdays)==nrow(pd))
      common<-as.data.frame(cells[cells$vax_status==0L | cells$dsv>14L,])
      if(window==0L)common_cells<-common else stopifnot(identical(common_cells,common))
      T<-max(cells$tvax_bin)
      byday<-function(x) {
        z<-numeric(T);v<-cells$vax_status==1L;a<-rowsum(x[v],cells$tvax_bin[v],reorder=TRUE)
        z[as.integer(rownames(a))]<-a[,1];z
      }
      p<-list(dataset=id,scenario=raw$scenario,seed=raw$seed,censor=window,
        weights=byday(cells$n_persdays),events=byday(cells$Y),truth=true_ve(0:(T-1L),sim$params),
        data=lapply(stats::setNames(m45_models,m45_models),function(m)m45_data(cells,m)))
      p$audit<-data.frame(dataset=id,scenario=raw$scenario,seed=raw$seed,censor=window,
        censored_people=length(ids_censored),person_days=sum(cells$n_persdays),cases=sum(cells$Y),
        vaccinated_cases=sum(p$events),late_cases=sum(p$events[(0:(T-1))>=90]),
        common_support_cases=sum(cells$Y[cells$vax_status==1L & cells$dsv>14]),
        common_support_person_days=sum(cells$n_persdays[cells$vax_status==1L & cells$dsv>14]),
        same_data_from_day15=TRUE)
      input<-unique(jobs$input[jobs$dataset==id & jobs$censor==window]);stopifnot(length(input)==1)
      m45_save(p,file.path(bundle,input))
      for(m in m45_models) {
        j<-jobs[jobs$dataset==id & jobs$censor==window & jobs$model==m,]
        cmdstanr::write_stan_json(p$data[[m]],file.path(bundle,j$json))
      }
      audits[[paste(id,window)]]<-p$audit
      # Keep full cells for independent likelihood tests on normal and sparse
      # seeds; these checks never enter the fitting data or model targets.
      if(raw$seed %in% c(2026,12026))checks[[paste(id,window)]]<-list(cells=cells,input=p)
      prepared[[as.character(window)]]<-p
      rm(pd);invisible(gc(FALSE))
    }
    for(w in c("7","14"))stopifnot(identical(prepared[["0"]]$weights[16:T],prepared[[w]]$weights[16:T]),
      identical(prepared[["0"]]$events[16:T],prepared[[w]]$events[16:T]),
      prepared[["0"]]$audit$cases-prepared[[w]]$audit$cases==prepared[[w]]$audit$censored_people)
  }
  write.csv(jobs,file.path(bundle,"design.csv"),row.names=FALSE)
  write.csv(do.call(rbind,audits),file.path(bundle,"input-audit.csv"),row.names=FALSE)
  m45_save(checks,file.path(bundle,"preflight-fixtures.rds"))
  core<-c("run.R","models/ve_mf04_mf05.stan","design.csv")
  paths<-c(core,unique(jobs$input),jobs$json)
  manifest<-list(schema=1L,created="2026-12-13",jobs=240L,datasets=40L,core=core,
    hashes=m45_hash(bundle,paths),original_simulation_hashes=sim_hash,
    preparation_sources=m45_hash(getwd(),c("R/prepare.R","R/foi.R","R/stan.R","data/polymod_nl.rda")),
    priors=m45_priors,plan=m45_plan,chains=4L,foi="POLYMOD; theta0, duration7, reporting_shift2, lag1; full population before censoring",
    common_support="day15 onward; person-time and events identical across windows",
    censoring_rule="Reported within the post-vaccination window AND by study end; censor at vaccination",
    primary="weekly versus constant, seven-day censoring; paired across 20 seeds per scenario",
    sensitivities="0-day and 14-day censoring; compare day15+ and day90+ with identical reference weights",
    R=R.version.string,raw_simulations_required_for_fitting=FALSE)
  m45_save(manifest,file.path(bundle,"manifest.rds"))
  jsonlite::write_json(manifest,file.path(bundle,"manifest.json"),pretty=TRUE,auto_unbox=TRUE)
  m45_verify(bundle,all=TRUE)
  message("Prepared 240 jobs from 40 simulations; all common-support audits passed.")
}

m45_compile <- function(bundle) {
  m45_require(c("cmdstanr","posterior","jsonlite"));m45_verify(bundle)
  dir.create(file.path(bundle,"compiled"),showWarnings=FALSE)
  src<-file.path(bundle,"models","ve_mf04_mf05.stan")
  model<-cmdstanr::cmdstan_model(src,dir=file.path(bundle,"compiled"),
    stanc_options=list(O1=TRUE),cpp_options=list(PRECOMPILED_HEADERS=FALSE))
  jsonlite::write_json(list(R=R.version.string,platform=R.version$platform,
    cmdstan=as.character(cmdstanr::cmdstan_version()),cmdstanr=as.character(packageVersion("cmdstanr")),
    model_md5=unname(tools::md5sum(src)),exe=model$exe_file(),
    exe_md5=unname(tools::md5sum(model$exe_file())),os=unname(Sys.info()["sysname"]),stanc_options="O1"),
    file.path(bundle,"compiled","compiler.json"),pretty=TRUE,auto_unbox=TRUE)
  invisible(model)
}

m45_summaries <- function(draws,p) {
  m<-unclass(posterior::as_draws_matrix(draws));n<-nrow(m);T<-length(p$weights)
  gamma<-matrix(NA_real_,n,T)
  gamma[,1]<-m45_priors$gamma_initial_mean+m45_priors$gamma_initial_sd*m[,"gamma1_raw"]
  for(t in 2:T)gamma[,t]<-gamma[,t-1]+m[,"sigma_gamma"]*m[,paste0("gamma_innov_raw[",t-1,"]")]
  hr<-exp(gamma);ve<-draws[,,paste0("VE[",1:T,"]"),drop=FALSE]
  stopifnot(max(abs((1-hr)-matrix(ve,nrow=n))/(1+abs(1-hr)))<1e-7)
  day<-0:(T-1L);bands<-list();bd<-array(NA_real_,c(dim(draws)[1:2],length(m45_bands)),
    dimnames=list(NULL,NULL,names(m45_bands)))
  for(b in names(m45_bands)) {
    keep<-day %in% m45_bands[[b]];w<-p$weights*keep;w<-w/sum(w)
    average_hr<-as.numeric(hr %*% w);x<-1-average_hr
    bd[,,b]<-matrix(x,nrow=dim(draws)[1])
    s<-posterior::summarise_draws(posterior::as_draws_array(bd[,,b,drop=FALSE]),
      median=median,lower=~quantile(.x,.05,names=FALSE),upper=~quantile(.x,.95,names=FALSE),
      rhat=posterior::rhat,ess_bulk=posterior::ess_bulk,ess_tail=posterior::ess_tail,
      mcse=~as.numeric(posterior::mcse_quantile(.x,.5)))
    bands[[b]]<-data.frame(band=b,supported=min(m45_bands[[b]])>p$censor,
      common_support=min(m45_bands[[b]])>=15,truth=sum(p$truth*w),
      events=sum(p$events[keep]),person_days=sum(p$weights[keep]),estimate=s$median,
      lower=s$lower,upper=s$upper,posterior_sd_loghr=sd(log(average_hr)),
      rhat=s$rhat,ess_bulk=s$ess_bulk,ess_tail=s$ess_tail,mcse_median=s$mcse)
  }
  daily<-as.data.frame(posterior::summarise_draws(ve,median=median,
    lower=~quantile(.x,.05,names=FALSE),upper=~quantile(.x,.95,names=FALSE)))
  daily$day<-as.integer(sub("VE\\[([0-9]+)\\]","\\1",daily$variable))-1L
  daily$truth<-p$truth[daily$day+1L];daily$supported<-daily$day>p$censor
  list(bands=do.call(rbind,bands),band_draws=bd,daily=daily)
}

m45_qc <- function(draws,chain,bands) {
  s<-as.data.frame(posterior::summarise_draws(draws));s<-s[s$variable!="lp__",]
  q<-data.frame(max_rhat=max(c(s$rhat,bands$rhat)),min_bulk=min(c(s$ess_bulk,bands$ess_bulk)),
    min_tail=min(c(s$ess_tail,bands$ess_tail)),divergences=sum(chain$num_divergent),
    depth_hits=sum(chain$num_max_treedepth),min_ebfmi=min(chain$ebfmi),
    worst_parameter=s$variable[which.max(s$rhat)])
  q$reliable<-with(q,is.finite(max_rhat)&&max_rhat<1.01 && min_bulk>=400 && min_tail>=400 &&
    divergences==0 && depth_hits==0 && min_ebfmi>=.3)
  list(diagnostic=q,parameters=s)
}

m45_fit <- function(bundle,index) {
  m45_require(c("cmdstanr","posterior","jsonlite"))
  jobs<-read.csv(file.path(bundle,"design.csv"));stopifnot(length(index)==1L,!is.na(index),index %in% jobs$job)
  job<-jobs[jobs$job==index,,drop=FALSE];manifest<-m45_verify(bundle,job)
  dest<-file.path(bundle,"results",sprintf("job_%04d",index));dir.create(dest,recursive=TRUE,showWarnings=FALSE)
  final<-file.path(dest,"summary.rds")
  if(file.exists(final)) {
    old<-readRDS(final)
    stopifnot(identical(old$data_hash,unname(manifest$hashes[job$json])),
      identical(old$fitter_hash,unname(manifest$hashes["run.R"])))
    message("REUSE job ",index);return(old)
  }
  exe<-file.path(bundle,"compiled",paste0("ve_mf04_mf05",if(.Platform$OS.type=="windows")".exe" else ""))
  if(!file.exists(exe))stop("Compile on this platform before fitting: Rscript run.R compile <bundle>")
  compiler<-jsonlite::fromJSON(file.path(bundle,"compiled","compiler.json"))
  if(compiler$os!=Sys.info()[["sysname"]])stop("Compiled executable is for another OS; recompile on this cluster.")
  stopifnot(identical(compiler$exe_md5,unname(tools::md5sum(exe))),
    identical(compiler$model_md5,unname(manifest$hashes["models/ve_mf04_mf05.stan"])))
  mod<-cmdstanr::cmdstan_model(exe_file=exe)
  p<-readRDS(file.path(bundle,job$input));data<-p$data[[job$model]]
  stopifnot(identical(manifest$priors,m45_priors),identical(manifest$plan,m45_plan))
  set.seed(job$fit_seed)
  uv<-data$Y_vax[1];denom<-sum(data$exposure[,1]);stopifnot(uv>0,denom>0)
  init<-lapply(1:4,function(i){
    list(log_beta=log(uv/denom)+rnorm(1,0,.1),gamma1_raw=rnorm(1,0,.1),
      gamma_innov_raw=rnorm(data$T_vax-1,0,.05),sigma_gamma=runif(1,.1,.2),
      beta_innov_raw=rnorm((data$C-1)*data$use_calendar,0,.05),
      sigma_beta=array(if(data$use_calendar)runif(1,.1,.3) else numeric(),dim=data$use_calendar))
  })
  run_id<-paste(format(Sys.time(),"%Y%m%dT%H%M%S"),Sys.info()[["nodename"]],Sys.getpid(),sep="_")
  rawdir<-file.path(bundle,"raw",sprintf("job_%04d",index),run_id)
  dir.create(rawdir,recursive=TRUE,showWarnings=FALSE);attempts<-list()
  for(a in seq_len(nrow(m45_plan))) {
    plan<-m45_plan[a,];out<-file.path(rawdir,paste0("attempt_",a));dir.create(out)
    message("START job ",index," ",job$dataset," c",job$censor," ",job$model," attempt ",a)
    start<-Sys.time()
    fit<-mod$sample(data=file.path(bundle,job$json),seed=job$fit_seed,init=init,
      chains=4,parallel_chains=4,iter_warmup=plan$warmup,iter_sampling=plan$sampling,
      adapt_delta=plan$adapt_delta,max_treedepth=plan$depth,output_dir=out,
      refresh=0,show_messages=FALSE,sig_figs=10)
    elapsed<-as.numeric(difftime(Sys.time(),start,units="secs"))
    draws<-fit$draws();chain<-fit$diagnostic_summary()
    stopifnot(identical(as.integer(dim(draws)[1:2]),c(plan$sampling,4L)))
    summaries<-m45_summaries(draws,p);qc<-m45_qc(draws,chain,summaries$bands)
    diagnostic<-cbind(job[,c("job","dataset","scenario","seed","censor","model","fit_seed")],
      plan,elapsed_seconds=elapsed,qc$diagnostic)
    attempts[[a]]<-diagnostic
    m45_save(list(draws=draws,chain=chain,init=init,plan=plan,diagnostic=diagnostic),file.path(out,"posterior.rds"))
    print(diagnostic)
    if(qc$diagnostic$reliable || a==nrow(m45_plan))break
  }
  vals<-draws[,,qc$diagnostic$worst_parameter]
  trace<-data.frame(iteration=rep(seq_len(nrow(vals)),ncol(vals)),
    chain=rep(seq_len(ncol(vals)),each=nrow(vals)),value=as.numeric(vals),
    parameter=qc$diagnostic$worst_parameter)
  ans<-c(summaries,list(job=job,diagnostic=diagnostic,attempts=do.call(rbind,attempts),
    chain=chain,trace=trace,raw_run=file.path("raw",sprintf("job_%04d",index),run_id),
    data_hash=unname(manifest$hashes[job$json]),fitter_hash=unname(manifest$hashes["run.R"]),
    versions=list(R=R.version.string,platform=R.version$platform,cmdstan=as.character(cmdstanr::cmdstan_version()),
      cmdstanr=as.character(packageVersion("cmdstanr")),posterior=as.character(packageVersion("posterior")))))
  m45_save(ans,final);message("DONE job ",index," reliable=",qc$diagnostic$reliable)
  ans
}

m45_status <- function(bundle) {
  jobs<-read.csv(file.path(bundle,"design.csv"))
  paths<-file.path(bundle,"results",sprintf("job_%04d",jobs$job),"summary.rds")
  done<-file.exists(paths);good<-rep(FALSE,nrow(jobs))
  for(i in which(done))good[i]<-readRDS(paths[i])$diagnostic$reliable
  data.frame(planned=nrow(jobs),completed=sum(done),reliable=sum(good),
    unreliable=sum(done & !good),remaining=sum(!done))
}

if(Sys.getenv("MF45_FUNCTIONS_ONLY","0")!="1") {
  args<-commandArgs(trailingOnly=TRUE)
  if(length(args)<2L)stop("Usage: Rscript run.R prepare|compile|fit|status <bundle> [job]")
  stage<-args[1];bundle<-normalizePath(args[2],mustWork=FALSE)
  if(stage=="prepare")m45_prepare(bundle,normalizePath(Sys.getenv("MF45_SIMULATIONS",
    "dev/results/2026-12-07_10_targeted_vaccination"),mustWork=TRUE))
  else if(stage=="compile")m45_compile(bundle)
  else if(stage=="fit") {
    stopifnot(length(args)==3L)
    ans<-m45_fit(bundle,as.integer(args[3]));if(!ans$diagnostic$reliable)quit(status=2L)
  } else if(stage=="status")print(m45_status(bundle))
  else stop("Unknown stage: ",stage)
}
