# MF-08 latent infection dates. prepare-one <out> <1:40> | assemble <out> |
# compile <out> | fit <out> <1:160> | status <out>. Run from package root.
mf15_invocation<-grep("^--file=",commandArgs(),value=TRUE)
mf15_runtime_dir<-if(length(mf15_invocation))dirname(normalizePath(sub("^--file=","",mf15_invocation[1]),mustWork=FALSE)) else ""
if(file.exists(file.path(mf15_runtime_dir,"helpers.R"))) {
  Sys.setenv(MF45_FUNCTIONS_ONLY=1);source(file.path(mf15_runtime_dir,"helpers.R"))
} else {
  Sys.setenv(MF8_FUNCTIONS_ONLY=1)
  source("dev/checks/2026-12-13_14_infection_dates.R")
}
mf15_script<-"dev/checks/2026-12-13_15_reporting_window.R"
mf15_stan<-"dev/checks/models/ve_reporting_window.stan"
mf15_previous<-if(exists("mf5_root"))file.path(mf5_root,"dev/results/2026-12-13_14_infection_dates") else NA_character_
mf15_arms<-data.frame(arm=c("estimated_corrected","estimated_complete","true_corrected","true_complete"),
  known_date=c(0L,0L,1L,1L),correct_window=c(1L,0L,1L,0L))

mf15_kernel<-function(shape=10,scale=.5,report_mean=2,report_max=6L,max_delay=40L) {
  incubation<-pgamma((0:max_delay)+1,shape=shape,scale=scale)-pgamma(0:max_delay,shape=shape,scale=scale)
  reporting<-dpois(0:report_max,report_mean);reporting<-reporting/sum(reporting)
  f<-numeric(max_delay+1L)
  for(d in 0:max_delay)for(k in 0:min(d,report_max))f[d+1L]<-f[d+1L]+incubation[d-k+1L]*reporting[k+1L]
  stopifnot(1-sum(f)<1e-12);f/sum(f)
}

mf15_design<-function() {
  jobs<-do.call(rbind,lapply(seq_len(nrow(mf5_datasets)),function(i)
    merge(mf5_datasets[i,,drop=FALSE],mf15_arms,by=NULL)))
  rownames(jobs)<-NULL;jobs$job<-seq_len(nrow(jobs));jobs$model<-"weekly_delay";jobs$censor<-0L
  jobs$fit_seed<-1500000L+jobs$dataset_index*100L+match(jobs$arm,mf15_arms$arm)
  jobs$input<-paste0("inputs/",jobs$dataset,"_",jobs$arm,".rds")
  jobs$json<-paste0("inputs/",jobs$dataset,"_",jobs$arm,".json");jobs
}

mf15_observed<-function(sim,seeds,kernel) {
  pop<-ve_population(sim);T<-as.integer(attr(pop,"study_end"))
  observed<-pop$infected & pop$time_of_reporting<=T
  q<-pop;q$time_of_reporting<-ifelse(observed,pop$time_of_reporting,NA_real_);q$infected<-observed
  inc<-daily_incidence(q);prev<-mf8_seed_prevalence(daily_prevalence(inc,7,2),pop,seeds)
  foi<-force_of_infection(prev,age_group_sizes(pop),polymod_nl,theta=0,lag=1)
  people<-add_age_group(q);people$group_age<-as.character(people$age_group)
  people$vday<-ifelse(people$vaccinated,people$time_of_vaccination,T)
  people$seeded<-as.integer(as.character(people$ind_id) %in% as.character(seeds$ind_id))
  key<-paste(people$group_age,people$vday,people$seeded)
  groups<-unique(people[c("group_age","vday","seeded")]);groups$group<-seq_len(nrow(groups))
  people$group<-match(key,paste(groups$group_age,groups$vday,groups$seeded))
  G<-nrow(groups);V<-161L;exposure<-matrix(NA_real_,G,T);vb<-matrix(1L,G,T)
  for(g in 1:G) {
    z<-foi[as.character(foi$age_group)==groups$group_age[g],];z<-z[order(z$day),]
    stopifnot(identical(z$day,1:T));exposure[g,]<-z$Ibar
    vb[g,]<-as.integer(pmax(0,(1:T)-groups$vday[g])+1L)
  }
  cases<-people[observed,c("ind_id","group","time_of_reporting")]
  names(cases)[3]<-"report_day"
  totals<-tabulate(people$group,G);nonreports<-totals-tabulate(cases$group,G)
  cdf<-cumsum(kernel)[pmin(T-(1:T),length(kernel)-1L)+1L]
  data<-list(G=G,T=T,V=V,C=as.integer(ceiling(T/7)),calendar=as.integer(ceiling((1:T)/7)),
    vaccination_day=as.integer(groups$vday),initial_seed=groups$seeded,vax_bin=vb,foi=exposure,
    n_unreported=nonreports,reporting_cdf=cdf,symptom_prob=.8,report_prob=.9)
  stopifnot(all(vb<=V),sum(nonreports)+nrow(cases)==nrow(people))
  list(data=data,cases=cases,groups=groups,group_size=totals,people=people,kernel=kernel)
}

mf15_operator<-function(common,known_date,correct_window,true_days=NULL) {
  d<-common$data;f<-common$kernel
  cdf<-if(correct_window) d$reporting_cdf else rep(1,d$T)
  clock<-if(known_date)true_days else common$cases$report_day
  stopifnot(length(clock)==nrow(common$cases),all(is.finite(clock)),all(clock>=1 & clock<=d$T))
  rows<-aggregate(list(count=rep(1L,length(clock))),list(group=common$cases$group,day=clock),sum)
  cols<-weights<-vector("list",nrow(rows));pointer<-integer(nrow(rows)+1L);pointer[1]<-1L
  for(i in seq_len(nrow(rows))) {
    tt<-if(known_date)rows$day[i] else seq.int(max(1,rows$day[i]-length(f)+1L),rows$day[i])
    w<-if(known_date)cdf[tt] else f[rows$day[i]-tt+1L]
    if(!known_date && !correct_window)w<-w/d$reporting_cdf[tt]
    cols[[i]]<-as.integer(rows$group[i]+(tt-1L)*d$G);weights[[i]]<-as.numeric(w)
    pointer[i+1L]<-pointer[i]+length(w)
  }
  d$reporting_cdf<-cdf;d$R<-nrow(rows);d$case_count<-as.numeric(rows$count)
  d$Z<-sum(lengths(weights));d$observation_weight<-unlist(weights,use.names=FALSE)
  d$observation_column<-unlist(cols,use.names=FALSE);d$observation_pointer<-pointer
  list(data=d,rows=rows)
}

# Numeric copy for probability checks and posterior date reconstruction.
mf15_mass<-function(data,log_beta,gamma1_raw,sigma_gamma,gamma_innov_raw,sigma_beta,beta_innov_raw) {
  gamma<-c(-1+gamma1_raw,-1+gamma1_raw+sigma_gamma*cumsum(gamma_innov_raw));gamma[1]<-0
  walk<-c(0,cumsum(beta_innov_raw));beta<-log_beta+sigma_beta*(walk-mean(walk))
  ans<-matrix(0,data$G,data$T)
  for(g in seq_len(data$G)) {
    h<-data$foi[g,]*exp(beta[data$calendar]+gamma[data$vax_bin[g,]])
    v<-data$vaccination_day[g]
    pre<-seq_len(data$T)<=v
    post<- -expm1(-sum(h[!pre]))
    before<-function(x)if(length(x))c(0,head(cumsum(x),-1)) else numeric()
    if(!data$initial_seed[g])ans[g,pre]<-(1-data$symptom_prob*post)*exp(-before(h[pre]))*(-expm1(-h[pre]))
    ans[g,!pre]<-exp(-before(h[!pre]))*(-expm1(-h[!pre]))
  }
  ans
}

mf15_event_probability<-function(data,mass) {
  value<-as.numeric(mass)[data$observation_column]*data$observation_weight
  vapply(seq_len(data$R),function(i)sum(value[seq.int(data$observation_pointer[i],data$observation_pointer[i+1L]-1L)]),numeric(1))*data$symptom_prob*data$report_prob
}

mf15_prepare_one<-function(out,index) {
  pkgload::load_all(quiet=TRUE);stopifnot(length(index)==1L,index %in% 1:40)
  j<-mf5_datasets[index,];rawfile<-file.path(mf5_simulations,paste0(j$dataset,".rds"))
  hf<-file.path(mf8_histories,"histories",paste0(j$dataset,".rds"));h<-readRDS(hf);raw<-readRDS(rawfile)
  hm<-readRDS(file.path(mf8_histories,"bundle/manifest.rds"))
  stopifnot(h$verified,h$original_md5==unname(tools::md5sum(rawfile)),
    unname(tools::md5sum(hf))==unname(hm$history_hashes[file.path("histories",paste0(j$dataset,".rds"))]))
  seeds<-h$events[h$events$seed & h$events$infection_day==0,c("ind_id","infection_day","seed")]
  kernel<-mf15_kernel(shape=raw$sim$params$shape_symptom_onset,scale=raw$sim$params$scale_symptom_onset)
  common<-mf15_observed(raw$sim,seeds,kernel)
  truth_days<-h$people$report_infection_day[match(common$cases$ind_id,h$people$ind_id)]
  stopifnot(all(truth_days>=1 & truth_days<=common$cases$report_day))
  ref<-readRDS(file.path(mf15_previous,"bundle/inputs",paste0(j$dataset,"_RR.rds")))
  common_file<-file.path("observed",paste0(j$dataset,".rds"));m45_save(common,file.path(out,"bundle",common_file))
  jobs<-mf15_design();jobs<-jobs[jobs$dataset==j$dataset,];audits<-list()
  b<-file.path(out,"bundle");dir.create(file.path(b,"inputs"),recursive=TRUE,showWarnings=FALSE)
  for(i in seq_len(nrow(jobs))) {
    job<-jobs[i,];op<-mf15_operator(common,job$known_date,job$correct_window,if(job$known_date)truth_days else NULL)
    events<-rep(NA_real_,161)
    if(job$known_date) {
      # Only infections strictly after vaccination contribute vaccine-day events.
      vi<-common$people$time_of_vaccination[match(common$cases$ind_id,common$people$ind_id)]
      keep<-!is.na(vi) & truth_days>vi
      events<-tabulate(as.integer(truth_days[keep]-vi[keep]+1L),161)
    }
    p<-list(dataset=j$dataset,scenario=j$scenario,seed=j$seed,censor=0L,arm=job$arm,
      weights=ref$weights,events=events,truth=ref$truth,data=op$data,case_rows=op$rows,
      common_file=common_file,known_date=job$known_date,correct_window=job$correct_window,
      log_beta_init=-3,original_md5=h$original_md5,history_md5=unname(tools::md5sum(hf)))
    m45_save(p,file.path(b,job$input));cmdstanr::write_stan_json(op$data,file.path(b,job$json))
    audits[[i]]<-data.frame(dataset=j$dataset,scenario=j$scenario,seed=j$seed,arm=job$arm,
      cases=sum(op$data$case_count),noncases=sum(op$data$n_unreported),groups=op$data$G,
      likelihood_rows=op$data$R,sparse_terms=op$data$Z,individual_truth_in_date_likelihood=as.logical(job$known_date))
  }
  m45_save(list(audit=do.call(rbind,audits),truth_days=truth_days,kernel=kernel),
    file.path(out,"prepared",paste0(j$dataset,".rds")))
  # Used only by the post-fit validation report, never passed to Stan.
  future<-sum(h$people$infected & h$people$time_of_reporting>180,na.rm=TRUE)
  m45_save(list(cases=transform(common$cases,true_infection_day=truth_days),
    actual_future_reports=future),file.path(out,"bundle/validation",paste0(j$dataset,".rds")))
}

mf15_dates<-function(draws,p,common,n_draws=200L) {
  m<-unclass(posterior::as_draws_matrix(draws));ix<-unique(as.integer(round(seq(1,nrow(m),length.out=min(n_draws,nrow(m))))))
  d<-p$data;row_id<-rep(seq_len(d$R),diff(d$observation_pointer));tt<-(d$observation_column-1L)%/%d$G+1L
  gg<-(d$observation_column-1L)%%d$G+1L;total<-numeric(d$Z);future<-numeric(length(ix))
  probability_cdf<-cumsum(common$kernel)[pmin(d$T-(1:d$T),length(common$kernel)-1L)+1L]
  for(k in seq_along(ix)) {
    z<-m[ix[k],];mass<-mf15_mass(d,z['log_beta'],z['gamma1_raw'],z['sigma_gamma'],
      z[paste0('gamma_innov_raw[',1:(d$V-1),']')],z['sigma_beta[1]'],z[paste0('beta_innov_raw[',1:(d$C-1),']')])
    raw<-as.numeric(mass)[d$observation_column]*d$observation_weight
    denom<-as.numeric(rowsum(raw,row_id,reorder=FALSE));stopifnot(all(is.finite(denom)),all(denom>0))
    total<-total+raw/denom[row_id]
    if(p$correct_window) {
      rho<-d$symptom_prob*d$report_prob
      future[k]<-sum(d$n_unreported*as.numeric(rho*(mass%*%(1-probability_cdf)))/(1-as.numeric(rho*(mass%*%probability_cdf))))
    }
  }
  prob<-total/length(ix);events<-numeric(d$V);post<-tt>d$vaccination_day[gg]
  if(any(post)) {
    bin<-tt[post]-d$vaccination_day[gg[post]]+1L
    z<-rowsum(prob[post]*d$case_count[row_id[post]],bin,reorder=TRUE);events[as.integer(rownames(z))]<-z[,1]
  }
  date_rows<-do.call(rbind,lapply(seq_len(d$R),function(i){
    k<-seq.int(d$observation_pointer[i],d$observation_pointer[i+1L]-1L);cdf<-cumsum(prob[k])
    data.frame(p$case_rows[i,,drop=FALSE],estimate=sum(tt[k]*prob[k]),
      lower=tt[k][which(cdf>=.05)[1]],upper=tt[k][which(cdf>=.95)[1]],
      probability_post_vax=sum(prob[k][post[k]]),row.names=NULL)
  }))
  list(rows=date_rows,expected_events=events,parameter_draws=length(ix),
    expected_future_reports=if(p$correct_window)mean(future) else 0,
    future_reports_parameter_mcse=if(p$correct_window)sd(future)/sqrt(length(ix)) else 0)
}

mf15_verify<-function(b,all=FALSE,job=NULL) {
  x<-readRDS(file.path(b,"manifest.rds"));paths<-if(all)names(x$hashes) else
    c("run.R","helpers.R","models/ve_reporting_window.stan",if(!is.null(job))c(job$input,job$json,paste0("observed/",job$dataset,".rds")))
  stopifnot(identical(x$hashes[paths],m45_hash(b,paths)),identical(x$plan,m45_plan),identical(x$priors,m45_priors));x
}

mf15_compile<-function(b) {
  manifest<-mf15_verify(b,all=TRUE);dir.create(file.path(b,"compiled"),showWarnings=FALSE)
  stan<-file.path(b,"compiled/ve_reporting_window.stan")
  stopifnot(file.copy(file.path(b,"models/ve_reporting_window.stan"),stan,overwrite=TRUE))
  mod<-cmdstanr::cmdstan_model(stan,cpp_options=list(stan_threads=FALSE),stanc_options=list("O1"=TRUE),force_recompile=TRUE,quiet=TRUE)
  x<-list(os=Sys.info()[["sysname"]],machine=Sys.info()[["machine"]],R=R.version.string,
    cmdstan=as.character(cmdstanr::cmdstan_version()),cmdstanr=as.character(packageVersion("cmdstanr")),
    model_md5=unname(manifest$hashes["models/ve_reporting_window.stan"]),exe_md5=unname(tools::md5sum(mod$exe_file())))
  jsonlite::write_json(x,file.path(b,"compiled/compiler.json"),pretty=TRUE,auto_unbox=TRUE);invisible(x)
}

mf15_fit<-function(b,index) {
  jobs<-read.csv(file.path(b,"design.csv"));stopifnot(length(index)==1L,index %in% jobs$job)
  job<-jobs[jobs$job==index,,drop=FALSE];manifest<-mf15_verify(b,job=job)
  dest<-file.path(b,"results",sprintf("job_%04d",index));dir.create(dest,recursive=TRUE,showWarnings=FALSE)
  final<-file.path(dest,"summary.rds")
  if(file.exists(final)) {
    old<-readRDS(final);stopifnot(identical(old$data_hash,unname(manifest$hashes[job$json])),
      identical(old$fitter_hash,unname(manifest$hashes["run.R"])));message("REUSE ",index);return(old)
  }
  exe<-file.path(b,"compiled/ve_reporting_window");compiler<-jsonlite::fromJSON(file.path(b,"compiled/compiler.json"))
  stopifnot(compiler$os==Sys.info()[["sysname"]],compiler$machine==Sys.info()[["machine"]],
    compiler$exe_md5==unname(tools::md5sum(exe)),compiler$model_md5==unname(manifest$hashes["models/ve_reporting_window.stan"]))
  mod<-cmdstanr::cmdstan_model(exe_file=exe);p<-readRDS(file.path(b,job$input));d<-p$data
  set.seed(job$fit_seed)
  init<-lapply(1:4,function(i)list(log_beta=p$log_beta_init+rnorm(1,0,.1),gamma1_raw=rnorm(1,.5,.1),
    gamma_innov_raw=rnorm(d$V-1,0,.05),sigma_gamma=runif(1,.1,.2),
    beta_innov_raw=rnorm(d$C-1,0,.05),sigma_beta=array(runif(1,.1,.2),dim=1)))
  run_id<-paste(format(Sys.time(),"%Y%m%dT%H%M%S"),Sys.info()[["nodename"]],Sys.getpid(),sep="_")
  rawdir<-file.path(b,"raw",sprintf("job_%04d",index),run_id);dir.create(rawdir,recursive=TRUE)
  attempts<-list()
  for(a in seq_len(nrow(m45_plan))) {
    plan<-m45_plan[a,];out<-file.path(rawdir,paste0("attempt_",a));dir.create(out)
    message("START ",index," ",job$dataset," ",job$arm," attempt ",a);start<-Sys.time()
    fit<-mod$sample(data=file.path(b,job$json),seed=job$fit_seed,init=init,chains=4,parallel_chains=4,
      iter_warmup=plan$warmup,iter_sampling=plan$sampling,adapt_delta=plan$adapt_delta,max_treedepth=plan$depth,
      output_dir=out,refresh=100,show_messages=FALSE,sig_figs=10)
    draws<-fit$draws();chain<-fit$diagnostic_summary();summaries<-m45_summaries(draws,p)
    qc<-m45_qc(draws,chain,summaries$bands)
    diagnostic<-cbind(job[,c("job","dataset","scenario","seed","arm","fit_seed")],plan,
      elapsed_seconds=as.numeric(difftime(Sys.time(),start,units="secs")),qc$diagnostic)
    attempts[[a]]<-diagnostic
    m45_save(list(draws=draws,chain=chain,init=init,diagnostic=diagnostic),file.path(out,"posterior.rds"));print(diagnostic)
    if(qc$diagnostic$reliable || a==nrow(m45_plan))break
  }
  dates<-mf15_dates(draws,p,readRDS(file.path(b,p$common_file)))
  if(p$known_date)stopifnot(max(abs(p$events-dates$expected_events))<1e-7)
  for(bb in names(m45_bands))summaries$bands$events[summaries$bands$band==bb]<-
    sum(dates$expected_events[(0:(d$V-1)) %in% m45_bands[[bb]]])
  ans<-c(summaries,list(job=job,diagnostic=diagnostic,attempts=do.call(rbind,attempts),chain=chain,dates=dates,
    raw_run=file.path("raw",sprintf("job_%04d",index),run_id),data_hash=unname(manifest$hashes[job$json]),
    fitter_hash=unname(manifest$hashes["run.R"]),versions=list(R=R.version.string,platform=R.version$platform,
      cmdstan=as.character(cmdstanr::cmdstan_version()),cmdstanr=as.character(packageVersion("cmdstanr")),
      posterior=as.character(packageVersion("posterior")))))
  m45_save(ans,final);message("DONE ",index," reliable=",qc$diagnostic$reliable);ans
}

mf15_status<-function(b) {
  jobs<-read.csv(file.path(b,"design.csv"));paths<-file.path(b,"results",sprintf("job_%04d",jobs$job),"summary.rds")
  done<-file.exists(paths);good<-rep(FALSE,nrow(jobs))
  for(i in which(done))good[i]<-isTRUE(readRDS(paths[i])$diagnostic$reliable)
  data.frame(planned=nrow(jobs),completed=sum(done),reliable=sum(good),unreliable=sum(done & !good),remaining=sum(!done))
}

mf15_assemble<-function(out) {
  b<-file.path(out,"bundle");jobs<-mf15_design()
  prepared<-lapply(mf5_datasets$dataset,function(id)readRDS(file.path(out,"prepared",paste0(id,".rds"))))
  audit<-do.call(rbind,lapply(prepared,`[[`,"audit"))
  stopifnot(nrow(audit)==160L,sum(audit$cases[audit$arm=="estimated_corrected"])==58064L,
    all(audit$cases+audit$noncases==10000L))
  write.csv(jobs,file.path(b,"design.csv"),row.names=FALSE);write.csv(audit,file.path(b,"input-audit.csv"),row.names=FALSE)
  pairs<-list(c(mf15_script,"run.R"),c(m45_script,"helpers.R"),
    c("dev/checks/2026-12-13_15_reporting_window_report.R","report.R"),c(mf15_stan,"models/ve_reporting_window.stan"))
  for(pair in pairs) {
    dest<-file.path(b,pair[2]);dir.create(dirname(dest),recursive=TRUE,showWarnings=FALSE)
    stopifnot(file.copy(pair[1],dest,overwrite=TRUE))
  }
  dir.create(file.path(b,"slurm"),showWarnings=FALSE)
  sf<-list.files("dev/checks/slurm/mf08-reporting-window",full.names=TRUE)
  stopifnot(length(sf)>=5L,all(file.copy(sf,file.path(b,"slurm"),overwrite=TRUE)))
  dir.create(file.path(b,"references"),showWarnings=FALSE);references<-list();k<-0L
  for(arm in c("IR","II","original_R7")) {
    root<-if(arm=="original_R7")mf5_previous else file.path(mf15_previous,"bundle")
    jj<-read.csv(file.path(root,"design.csv"))
    jj<-if(arm=="original_R7")jj[jj$model=="weekly" & jj$censor==7,] else jj[jj$arm==arm,]
    stopifnot(nrow(jj)==40L)
    for(i in 1:nrow(jj)) {
      j<-jj[i,];src<-file.path(root,"results",sprintf("job_%04d",j$job),"summary.rds");fit<-readRDS(src)
      mm<-readRDS(file.path(root,"manifest.rds"));stopifnot(fit$diagnostic$reliable,
        identical(fit$data_hash,unname(mm$hashes[j$json])),identical(fit$fitter_hash,unname(mm$hashes["run.R"])))
      # Copy compact summaries with original hashes; never refit the benchmark.
      fit$band_draws<-NULL;rel<-paste0("references/",j$dataset,"_",arm,".rds");m45_save(fit,file.path(b,rel))
      k<-k+1L;references[[k]]<-data.frame(dataset=j$dataset,scenario=j$scenario,seed=j$seed,
        arm=arm,path=rel,original_summary_md5=unname(tools::md5sum(src)),original_data_hash=fit$data_hash)
    }
  }
  write.csv(do.call(rbind,references),file.path(b,"references.csv"),row.names=FALSE)
  paths<-list.files(b,recursive=TRUE,pattern="\\.(R|stan|rds|json|csv|sh|sbatch|md)$")
  paths<-paths[!grepl("^(compiled|raw|results|report|logs)/|^manifest\\.",paths)]
  rawpaths<-file.path(mf5_simulations,paste0(mf5_datasets$dataset,".rds"))
  historypaths<-file.path(mf8_histories,"histories",paste0(mf5_datasets$dataset,".rds"))
  manifest<-list(created_utc=format(Sys.time(),tz="UTC",usetz=TRUE),design="40 simulations x 4 arms",
    priors=m45_priors,plan=m45_plan,hashes=m45_hash(b,paths),
    original_simulation_md5=tools::md5sum(rawpaths),history_md5=tools::md5sum(historypaths),
    packaged_reference_md5=unname(tools::md5sum("inst/extdata/ve_fits.rds")),
    fixed_delay="floor Gamma(10,.5) + Poisson(2) truncated to 0:6; independent; known",
    fixed_ascertainment=.72,foi="seed-augmented reporting proxy; POLYMOD; theta=0; lag=1",
    truth_boundary="Individual infection dates only in true-control operators and held-out validation; never estimated Stan inputs")
  m45_save(manifest,file.path(b,"manifest.rds"))
  jsonlite::write_json(manifest,file.path(b,"manifest.json"),pretty=TRUE,auto_unbox=TRUE)
  invisible(mf15_verify(b,all=TRUE))
}

if(Sys.getenv("MF15_FUNCTIONS_ONLY","0")!="1") {
  args<-commandArgs(trailingOnly=TRUE)
  if(length(args)<2L)stop("Usage: Rscript run.R prepare-one|assemble|compile|fit|status <out-or-bundle> [index]")
  stage<-args[1];dest<-normalizePath(args[2],mustWork=FALSE)
  if(stage=="prepare-one")mf15_prepare_one(dest,as.integer(args[3]))
  else if(stage=="assemble")mf15_assemble(dest)
  else if(stage=="compile")mf15_compile(dest)
  else if(stage=="fit") {ans<-mf15_fit(dest,as.integer(args[3]));if(!ans$diagnostic$reliable)quit(status=2L)}
  else if(stage=="status")print(mf15_status(dest)) else stop("Unknown stage")
}
