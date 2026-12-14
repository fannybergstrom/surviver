# Focused checks of the delay likelihood, observation window and data boundary.
Sys.setenv(MF15_FUNCTIONS_ONLY=1)
source("dev/checks/2026-12-13_15_reporting_window.R")
pkgload::load_all(quiet=TRUE)
kernel<-mf15_kernel()
expected<-numeric(41)
for(d in 0:40)for(k in 0:min(d,6))expected[d+1]<-expected[d+1]+
  extraDistr::ddgamma(d-k,shape=10,scale=.5)*dpois(k,2)/sum(dpois(0:6,2))
stopifnot(abs(sum(kernel)-1)<1e-14,max(abs(kernel-expected))<1e-13)
raw<-readRDS(file.path(mf5_simulations,"waning_2026_random.rds"))
h<-readRDS(file.path(mf8_histories,"histories/waning_2026_random.rds"))
seeds<-h$events[h$events$seed & h$events$infection_day==0,]
common<-mf15_observed(raw$sim,seeds,kernel);d<-common$data
pars<-list(log_beta=-3,gamma1_raw=.4,sigma_gamma=.1,gamma_innov_raw=sin(1:160)/10,
  sigma_beta=.15,beta_innov_raw=cos(1:25)/10)
mass<-do.call(mf15_mass,c(list(d),pars));rho<-d$symptom_prob*d$report_prob
stopifnot(all(is.finite(mass)),all(mass>=0),all(rho*rowSums(mass)<1))
# Independently integrate two independent infection episodes and the rule that
# only the last symptomatic episode supplies the final stored onset.
for(g in 1:d$G) {
  gamma<-c(-.6,-.6+.1*cumsum(pars$gamma_innov_raw));gamma[1]<-0
  walk<-c(0,cumsum(pars$beta_innov_raw));beta<--3+.15*(walk-mean(walk))
  hazard<-d$foi[g,]*exp(beta[d$calendar]+gamma[d$vax_bin[g,]])
  v<-d$vaccination_day[g];pre<-seq_len(v);post<-if(v<d$T)(v+1):d$T else integer()
  before<-function(x)c(0,head(cumsum(x),-1))
  qpre<-if(!d$initial_seed[g])exp(-before(hazard[pre]))*(-expm1(-hazard[pre])) else rep(0,length(pre))
  qpost<-if(length(post))exp(-before(hazard[post]))*(-expm1(-hazard[post])) else numeric()
  independent<-numeric(d$T);independent[pre]<-qpre*(1-.8*sum(qpost));independent[post]<-qpost
  stopifnot(max(abs(independent-mass[g,]))<1e-12)
}
# Every report day plus no report is a normalized categorical distribution.
all_reports<-common;all_reports$cases<-expand.grid(group=1:d$G,report_day=1:d$T)
truth<-h$people$report_infection_day[match(common$cases$ind_id,h$people$ind_id)]
for(correct in c(FALSE,TRUE)) {
  op<-mf15_operator(all_reports,FALSE,correct)
  p<-mf15_event_probability(op$data,mass)
  summed<-rowsum(p,op$rows$group,reorder=TRUE)[,1]
  noncase<-1-rho*as.numeric(mass%*%op$data$reporting_cdf)
  stopifnot(max(abs(summed+noncase-1))<1e-12,all(noncase>0))
  # With zero delay, marginalizing an infection date gives the known-date likelihood.
  zero<-common;zero$kernel<-1;zero$data$reporting_cdf<-rep(1,d$T)
  a<-mf15_operator(zero,FALSE,correct);b<-mf15_operator(zero,TRUE,correct,zero$cases$report_day)
  stopifnot(identical(a$data,b$data),identical(a$rows,b$rows))
}
# Destroy future report information. It must not change any estimated-fit input.
changed<-raw$sim;ix<-which(changed$incidence$time_of_reporting>180)
stopifnot(length(ix)>0L);changed$incidence<-changed$incidence[-ix,,drop=FALSE]
redacted<-mf15_observed(changed,seeds,kernel)
stopifnot(identical(common$data,redacted$data),identical(common$cases,redacted$cases),
  all(is.na(common$people$time_of_reporting[!common$people$infected])),
  nrow(common$people)==10000L,sum(d$n_unreported)+nrow(common$cases)==10000L)
estimated<-mf15_operator(common,FALSE,TRUE)
true_a<-mf15_operator(common,TRUE,TRUE,truth)
true_b<-mf15_operator(common,TRUE,TRUE,pmax(1,truth-1))
stopifnot(!identical(true_a$data,true_b$data),identical(estimated,mf15_operator(common,FALSE,TRUE)),
  !any(grepl('truth|infection_day|report_infection',names(estimated$data))))
cat("PASS: exact delay kernel, two-episode probabilities, normalized windows, zero-delay identity, and no future-date leakage.\n")
# Extreme pre-vaccination hazards must not erase a later, small episode.
stress<-d;stress$foi[,1:19]<-1e20
stress_mass<-do.call(mf15_mass,c(list(stress),pars))
stopifnot(all(is.finite(stress_mass)),all(rho*rowSums(stress_mass)<=1),all(stress_mass>=0))

b<-"dev/results/2026-12-13_15_reporting_window/bundle"
if(file.exists(file.path(b,"manifest.rds"))) {
  manifest<-mf15_verify(b,all=TRUE);jobs<-read.csv(file.path(b,"design.csv"))
  stopifnot(nrow(jobs)==160L,all(table(jobs$dataset)==4L),all(table(jobs$arm)==40L),
    unname(tools::md5sum("inst/extdata/ve_fits.rds"))=="6aedff72d4c4a79e5fba8734e71e4e29",
    identical(unname(tools::md5sum(names(manifest$original_simulation_md5))),unname(manifest$original_simulation_md5)),
    identical(unname(tools::md5sum(names(manifest$history_md5))),unname(manifest$history_md5)))
  for(id in unique(jobs$dataset)) {
    jj<-jobs[jobs$dataset==id,];ps<-lapply(jj$input,function(x)readRDS(file.path(b,x)))
    c0<-readRDS(file.path(b,ps[[1]]$common_file));v<-readRDS(file.path(b,"validation",paste0(id,".rds")))
    stopifnot(nrow(c0$people)==10000L,sum(c0$data$n_unreported)+nrow(c0$cases)==10000L,
      identical(v$cases$ind_id,c0$cases$ind_id),all(v$cases$true_infection_day<=v$cases$report_day))
    for(i in 1:4) {
      p<-ps[[i]];j<-jsonlite::read_json(file.path(b,jj$json[i]),simplifyVector=TRUE)
      stopifnot(!any(grepl("truth|infection_day|report_infection",names(j))),
        identical(ps[[1]]$weights,p$weights),identical(ps[[1]]$truth,p$truth),
        sum(p$data$case_count)==nrow(c0$cases),identical(p$data$foi,c0$data$foi))
    }
    a<-ps[[which(jj$arm=="estimated_corrected")]];q<-mf15_operator(c0,FALSE,TRUE)
    stopifnot(identical(a$data,q$data))
  }
  cat("PASS: all 160 frozen inputs, fixed targets, 40 matched cohorts, original file hashes, and estimated JSON truth boundary.\n")
}

# Optional independent target-density check against retained Stan draws.
check_posterior<-Sys.getenv("MF15_CHECK_POSTERIOR","")
if(nzchar(check_posterior)) {
  draws<-readRDS(check_posterior)$draws;m<-unclass(posterior::as_draws_matrix(draws))
  p<-readRDS(file.path(b,"inputs/waning_2026_random_estimated_corrected.rds"));d<-p$data
  ix<-as.integer(round(seq(1,nrow(m),length.out=10)));difference<-numeric(length(ix))
  for(k in seq_along(ix)) {
    z<-m[ix[k],];a<-z[paste0("gamma_innov_raw[",1:160,"]")];bb<-z[paste0("beta_innov_raw[",1:25,"]")]
    mass<-mf15_mass(d,z['log_beta'],z['gamma1_raw'],z['sigma_gamma'],a,z['sigma_beta[1]'],bb)
    loglik<-sum(d$n_unreported*log1p(-rho*as.numeric(mass%*%d$reporting_cdf)))+
      sum(d$case_count*log(mf15_event_probability(d,mass)))
    prior<-dnorm(z['log_beta'],0,2,log=TRUE)+dnorm(z['gamma1_raw'],log=TRUE)+sum(dnorm(a,log=TRUE))+
      sum(dnorm(bb,log=TRUE))+dnorm(z['sigma_gamma'],0,.5,log=TRUE)+dnorm(z['sigma_beta[1]'],0,.5,log=TRUE)
    jacobian<-log(z['sigma_gamma'])+log(z['sigma_beta[1]'])
    difference[k]<-loglik+prior+jacobian-z['lp__']
  }
  stopifnot(diff(range(difference))<1e-3)
  cat("PASS: independent R and Stan target densities agree up to a constant; range",diff(range(difference)),"\n")
}
