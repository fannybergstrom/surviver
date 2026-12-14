# Report MF-06 Bayesian confirmation. Raw fits remain under the run root.
# MF06_REPORT_PARTIAL=1 is for internal report checks only; final output
# requires every planned fit. No fitting settings change in this script.
Sys.setenv(MF06_BAYES_STAGE="functions")
source("dev/checks/2026-12-07_11_bayesian_targeted.R")
report <- file.path(root,"report"); dir.create(report,showWarnings=FALSE)
design <- mf06_ids()
grid <- merge(design,data.frame(model=c("no_FoI","HERMES","POLYMOD")),all=TRUE)
grid$path <- file.path(root,"fits",grid$id,grid$model,"summary.rds")
complete <- file.exists(grid$path)
partial <- Sys.getenv("MF06_REPORT_PARTIAL", "0")=="1"
if (!partial) stopifnot(all(complete),sum(complete)==240L)
grid <- grid[complete,]
stopifnot(nrow(grid)>0)
results <- lapply(grid$path,readRDS)
combine <- function(nm) dplyr::bind_rows(lapply(results,`[[`,nm))
diagnostics <- combine("diagnostics"); attempts <- combine("attempts")
estimates <- combine("bands")
estimates$error <- estimates$estimate-estimates$truth
estimates$covered <- estimates$lower<=estimates$truth & estimates$upper>=estimates$truth
estimates$width <- estimates$upper-estimates$lower
estimates$zero_events <- estimates$events==0
stopifnot(!anyNA(estimates$estimate),all(estimates$width>0))

# Posterior expected cases by week/status, using every retained draw.
# These are in-sample expected-mean intervals, not predictive intervals.
weekly_cases <- function(i) {
  z <- results[[i]]$diagnostics
  fitdir <- file.path(root,"fits",z$id,z$model)
  cache <- file.path(fitdir,"weekly-expected.rds")
  code_hash <- tools::md5sum("dev/checks/2026-12-07_11_bayesian_targeted_report.R")
  fit_hash <- tools::md5sum(file.path(fitdir,"summary.rds"))
  if(file.exists(cache)) {
    old <- readRDS(cache)
    if(identical(old$code_hash,code_hash) && identical(old$fit_hash,fit_hash)) return(old$weekly)
  }
  p <- readRDS(file.path(root,"inputs",paste0(z$id,".rds")))
  d <- p$inputs[[z$model]]
  draws <- readRDS(file.path(fitdir,paste0("attempt_",z$attempt),"draws.rds"))
  m <- unclass(posterior::as_draws_matrix(draws))
  n <- nrow(m)
  gamma <- matrix(NA_real_,n,d$T_vax)
  gamma[,1] <- d$gamma_initial_mean+d$gamma_initial_sd*m[,"gamma1_raw"]
  for(t in 2:d$T_vax) gamma[,t] <- gamma[,t-1]+m[,"sigma_gamma"]*m[,paste0("gamma_innov_raw[",t-1,"]")]
  walk <- matrix(0,n,d$T_calendar)
  for(t in 2:d$T_calendar) walk[,t] <- walk[,t-1]+m[,paste0("beta_innov_raw[",t-1,"]")]
  beta <- m[,"log_beta"]+m[,"sigma_beta"]*(walk-rowMeans(walk))
  age <- d$age_prior_sd*sqrt(d$K/(d$K-1)) *
    (m[,paste0("age_raw[",1:(d$K-1),"]"),drop=FALSE] %*% t(d$age_basis))
  stopifnot(max(abs(rowSums(age)))<1e-8,
    max(abs(rowSums(beta-m[,"log_beta"])))<1e-8)
  eta <- beta[,d$calendar_bin,drop=FALSE]+sweep(gamma[,d$tvax_bin,drop=FALSE],2,d$vax,"*")
  mu <- exp(eta)*(exp(age) %*% t(d$exposure))
  stopifnot(all(is.finite(mu)))
  group <- (d$calendar_bin-1)*2+d$vax+1
  sums <- rowsum(t(mu),group,reorder=TRUE)
  keys <- as.integer(rownames(sums))
  observed <- rowsum(d$Y_group,group,reorder=TRUE)[,1]
  a <- data.frame(scenario=z$scenario,policy=z$policy,seed=z$seed,id=z$id,model=z$model,
    reliable=z$reliable,week=(keys-1)%/%2+1,vax_status=(keys-1)%%2,observed=observed,
    mean=rowMeans(sums),lower=apply(sums,1,quantile,.05,names=FALSE),
    upper=apply(sums,1,quantile,.95,names=FALSE))
  stopifnot(sum(a$observed)==sum(p$cells$Y),
    abs(sum(a$mean)-mean(rowSums(mu)))<1e-7)
  saveRDS(list(code_hash=code_hash,fit_hash=fit_hash,weekly=a),cache)
  a
}
weekly <- dplyr::bind_rows(lapply(seq_along(results),weekly_cases))
case_metrics <- weekly |> dplyr::group_by(scenario,policy,seed,id,model,reliable) |>
  dplyr::summarise(weekly_count_rmse=sqrt(mean((mean-observed)^2)),
    mean_total_cases=sum(mean),observed_total_cases=sum(observed),.groups="drop")
case_summary <- case_metrics |> dplyr::filter(reliable) |>
  dplyr::group_by(scenario,policy,model) |>
  dplyr::summarise(n_valid=dplyr::n(),mean_weekly_count_rmse=mean(weekly_count_rmse),
    rmse_mcse=sd(weekly_count_rmse)/sqrt(dplyr::n()),.groups="drop")

wilson <- function(s) {
  z <- qnorm(.975); n <- s$n_valid; ph <- s$coverage90
  centre <- (ph+z^2/(2*n))/(1+z^2/n)
  half <- z*sqrt(ph*(1-ph)/n+z^2/(4*n^2))/(1+z^2/n)
  s$coverage_wilson_lower <- centre-half
  s$coverage_wilson_upper <- centre+half
  s
}
summarise_estimates <- function(x) {
  x |> dplyr::group_by(scenario,policy,model,band) |>
    dplyr::summarise(n_planned=20L,n_available=dplyr::n(),n_valid=sum(reliable),
      n_zero_events=sum(zero_events & reliable),
      n_positive_both_late=sum(positive_events_both_late_bands & reliable),
      bias=mean(error[reliable]),bias_mcse=sd(error[reliable])/sqrt(n_valid),
      rmse=sqrt(mean(error[reliable]^2)),mae=mean(abs(error[reliable])),
      coverage90=mean(covered[reliable]),
      median_width=median(width[reliable]),mean_width=mean(width[reliable]),
      median_posterior_sd_loghr=median(posterior_sd_loghr[reliable]),
      median_mcse=median(mcse_median[reliable]),max_mcse=max(mcse_median[reliable]),
      median_events=median(events),min_events=min(events),.groups="drop") |> wilson()
}
summary <- summarise_estimates(estimates)
supported <- summarise_estimates(estimates[estimates$positive_events_both_late_bands,])

base <- estimates[estimates$model=="no_FoI",c("scenario","policy","seed","band",
  "error","covered","width","posterior_sd_loghr","reliable")]
names(base)[5:9] <- paste0(names(base)[5:9],"_no_FoI")
pairs <- merge(estimates[estimates$model!="no_FoI",],base,
  by=c("scenario","policy","seed","band"))
pairs$pair_valid <- pairs$reliable & pairs$reliable_no_FoI
summarise_pairs <- function(x) {
  x[x$pair_valid,] |> dplyr::group_by(scenario,policy,model,band) |>
    dplyr::summarise(n_paired=dplyr::n(),mean_error_change=mean(error-error_no_FoI),
      error_change_mcse=sd(error-error_no_FoI)/sqrt(dplyr::n()),
      mean_absolute_error_change=mean(abs(error)-abs(error_no_FoI)),
      absolute_error_change_mcse=sd(abs(error)-abs(error_no_FoI))/sqrt(dplyr::n()),
      coverage_change=mean(covered-covered_no_FoI),
      median_width_ratio=median(width/width_no_FoI),
      geometric_width_ratio=exp(mean(log(width/width_no_FoI))),
      width_logratio_mcse=sd(log(width/width_no_FoI))/sqrt(dplyr::n()),
      median_loghr_sd_ratio=median(posterior_sd_loghr/posterior_sd_loghr_no_FoI),
      geometric_loghr_sd_ratio=exp(mean(log(posterior_sd_loghr/posterior_sd_loghr_no_FoI))),
      loghr_sd_logratio_mcse=sd(log(posterior_sd_loghr/posterior_sd_loghr_no_FoI))/sqrt(dplyr::n()),
      .groups="drop")
}
contrasts <- summarise_pairs(pairs)
supported_contrasts <- summarise_pairs(pairs[pairs$positive_events_both_late_bands,])

# Does the FoI benefit differ between oldest-first and the random control?
# Pair both model contrasts by their original simulation seed.
policy_pairs <- pairs[pairs$pair_valid,c("scenario","seed","policy","model","band",
  "error","error_no_FoI","covered","covered_no_FoI","posterior_sd_loghr","posterior_sd_loghr_no_FoI")]
policy_pairs$absolute_error_change <- abs(policy_pairs$error)-abs(policy_pairs$error_no_FoI)
policy_pairs$log_sd_ratio <- log(policy_pairs$posterior_sd_loghr/policy_pairs$posterior_sd_loghr_no_FoI)
policy_pairs$coverage_gain <- policy_pairs$covered-policy_pairs$covered_no_FoI
interaction <- merge(policy_pairs[policy_pairs$policy=="oldest_first",],
  policy_pairs[policy_pairs$policy=="random",],by=c("scenario","seed","model","band"),
  suffixes=c("_oldest","_random"))
policy_contrasts <- interaction |> dplyr::group_by(scenario,model,band) |>
  dplyr::summarise(n_seed_pairs=dplyr::n(),
    absolute_error_benefit_difference=mean(absolute_error_change_oldest-absolute_error_change_random),
    absolute_error_benefit_difference_mcse=sd(absolute_error_change_oldest-absolute_error_change_random)/sqrt(dplyr::n()),
    relative_precision_ratio=exp(mean(log_sd_ratio_oldest-log_sd_ratio_random)),
    precision_logratio_mcse=sd(log_sd_ratio_oldest-log_sd_ratio_random)/sqrt(dplyr::n()),
    coverage_gain_difference=mean(coverage_gain_oldest-coverage_gain_random),
    coverage_gain_difference_mcse=sd(coverage_gain_oldest-coverage_gain_random)/sqrt(dplyr::n()),
    .groups="drop")

# Compare the positive-late-event subset with the earlier screen on the
# identical seeds. All-seed Bayesian results remain the primary summary.
old <- read.csv(file.path(sim_root,"late-by-seed.csv"))
new <- estimates[estimates$band=="90+",c("scenario","policy","seed","model","estimate","truth","error","reliable","positive_events_both_late_bands")]
method_comparison <- merge(new,old,by=c("scenario","policy","seed","model"))
method_comparison <- method_comparison |> dplyr::group_by(scenario,policy,model) |>
  dplyr::summarise(n_common=sum(reliable & valid),
    poisson_mean_error=mean(late_error[reliable & valid]),
    bayesian_mean_error=mean(error[reliable & valid]),.groups="drop")

tables <- c("diagnostics","attempts","estimates","summary","supported","pairs","contrasts","supported_contrasts","policy_contrasts","method_comparison", "weekly", "case_metrics", "case_summary")
for(n in tables) write.csv(get(n),file.path(report,paste0(n,".csv")),row.names=FALSE)
input_audit <- read.csv(file.path(root,"input-audit.csv"))
write.csv(input_audit,file.path(report,"input-audit.csv"),row.names=FALSE)

# Retain representative worst-mixing traces and daily estimates for
# reproducible inspection without archiving all posterior draws in Git.
daily <- dplyr::bind_rows(lapply(seq_along(results),function(i)
  cbind(grid[rep(i,nrow(results[[i]]$daily_ve)),c("scenario","policy","seed","model")],results[[i]]$daily_ve)))
con <- gzfile(file.path(report,"daily-ve.csv.gz"),"wt")
write.csv(daily,con,row.names=FALSE); close(con)
selected <- unique(c(which.max(diagnostics$max_rhat),which.min(diagnostics$min_ess_bulk),
  which.min(diagnostics$min_ebfmi)))
traces <- dplyr::bind_rows(lapply(selected,function(i) {
  z <- diagnostics[i,]; dir <- file.path(root,"fits",z$id,z$model,paste0("attempt_",z$attempt))
  d <- readRDS(file.path(dir,"draws.rds")); variable <- z$worst_rhat_parameter
  vals <- d[,,variable]
  data.frame(id=z$id,model=z$model,parameter=variable,
    iteration=rep(seq_len(nrow(vals)),ncol(vals)),chain=factor(rep(seq_len(ncol(vals)),each=nrow(vals))),value=as.numeric(vals))
}))
con <- gzfile(file.path(report,"worst-traces.csv.gz"),"wt")
write.csv(traces,con,row.names=FALSE);close(con)

colours <- c(no_FoI="#444444",HERMES="#0072B2",POLYMOD="#D55E00")
labels <- c(no_FoI="No FoI",HERMES="HERMES FoI",POLYMOD="POLYMOD FoI")
settings <- c("waning oldest_first","waning random","no_waning oldest_first","no_waning random")
panel_labels <- c("A  Waning VE · oldest first","B  Waning VE · random vaccination",
                  "C  No waning · oldest first","D  No waning · random vaccination")
plot_data <- function(x) {
  x$setting <- factor(paste(x$scenario,x$policy),levels=settings,labels=panel_labels)
  x$band <- factor(x$band,levels=mf06_bands)
  x
}
s <- plot_data(summary[summary$band!="90+",])
c <- plot_data(contrasts[contrasts$band!="90+",])
theme <- ggplot2::theme_minimal(base_size=11)+ggplot2::theme(legend.position="bottom",
  panel.grid.minor=ggplot2::element_blank(),strip.text=ggplot2::element_text(hjust=0,face="bold"))
save_plot <- function(name,p,width=11,height=7) ggplot2::ggsave(file.path(report,paste0(name,".png")),p,width=width,height=height,dpi=160)
caption <- if(partial) "INTERNAL PARTIAL REPORT: the planned comparison is not complete." else
  "20 seeds per setting. Bands are person-time-weighted within each posterior draw; days 1–7 excluded."
p <- ggplot2::ggplot(s,ggplot2::aes(band,100*bias,colour=model,group=model))+
  ggplot2::geom_hline(yintercept=0,colour="grey60")+
  ggplot2::geom_errorbar(ggplot2::aes(ymin=100*(bias-qt(.975,pmax(n_valid-1,1))*bias_mcse),
    ymax=100*(bias+qt(.975,pmax(n_valid-1,1))*bias_mcse)),width=.1,position=ggplot2::position_dodge(.5))+
  ggplot2::geom_point(position=ggplot2::position_dodge(.5),size=1.8)+
  ggplot2::facet_wrap(~setting,ncol=2)+ggplot2::scale_colour_manual(values=colours,labels=labels)+
  ggplot2::labs(title="MF-06: weekly Bayesian estimation error",subtitle="Points: mean error across seeds; bars: approximate 95% Monte Carlo intervals",
    x="Days since vaccination",y="Mean VE error (percentage points)",colour=NULL,caption=caption)+theme
save_plot("bias",p)

p <- ggplot2::ggplot(s,ggplot2::aes(band,coverage90,colour=model,group=model))+
  ggplot2::geom_hline(yintercept=.9,linetype="dashed",colour="grey60")+
  ggplot2::geom_errorbar(ggplot2::aes(ymin=coverage_wilson_lower,ymax=coverage_wilson_upper),
    width=.1,position=ggplot2::position_dodge(.5),alpha=.6)+
  ggplot2::geom_point(position=ggplot2::position_dodge(.5),size=1.8)+
  ggplot2::facet_wrap(~setting,ncol=2)+ggplot2::scale_colour_manual(values=colours,labels=labels)+
  ggplot2::scale_y_continuous(limits=c(0,1),labels=scales::label_percent())+
  ggplot2::labs(title="MF-06: coverage of Bayesian 90% intervals",subtitle="Includes zero-case periods; bars: Wilson 95% intervals for coverage across seeds",
    x="Days since vaccination",y="Coverage",colour=NULL,caption=caption)+theme
save_plot("coverage",p)

c$lo <- exp(log(c$geometric_loghr_sd_ratio)-qt(.975,pmax(c$n_paired-1,1))*c$loghr_sd_logratio_mcse)
c$hi <- exp(log(c$geometric_loghr_sd_ratio)+qt(.975,pmax(c$n_paired-1,1))*c$loghr_sd_logratio_mcse)
p <- ggplot2::ggplot(c,ggplot2::aes(band,geometric_loghr_sd_ratio,colour=model,group=model))+
  ggplot2::geom_hline(yintercept=1,linetype="dashed",colour="grey60")+
  ggplot2::geom_errorbar(ggplot2::aes(ymin=lo,ymax=hi),width=.1,position=ggplot2::position_dodge(.35))+
  ggplot2::geom_point(position=ggplot2::position_dodge(.35),size=1.8)+
  ggplot2::facet_wrap(~setting,ncol=2)+ggplot2::scale_colour_manual(values=colours,labels=labels)+
  ggplot2::labs(title="MF-06: posterior precision compared with no FoI",subtitle="Geometric mean paired posterior SD ratio for band-average log-HR; below 1 means lower posterior SD",
    x="Days since vaccination",y="FoI / no-FoI posterior SD",colour=NULL,caption=paste(caption,"\nBars: approximate 95% Monte Carlo intervals. Assess coverage alongside precision."))+theme
save_plot("precision",p)

trace_keys <- unique(paste(traces$id,traces$model,traces$parameter,sep=" · "))
traces$panel <- factor(paste(traces$id,traces$model,traces$parameter,sep=" · "),
  levels=trace_keys,labels=paste(LETTERS[seq_along(trace_keys)],trace_keys))
p <- ggplot2::ggplot(traces,ggplot2::aes(iteration,value,colour=chain))+
  ggplot2::geom_line(linewidth=.25,alpha=.8)+ggplot2::facet_wrap(~panel,scales="free_y",ncol=1)+
  ggplot2::labs(title="MF-06: traces selected by worst final diagnostics",x="Retained iteration",y=NULL,colour="Chain")+theme
save_plot("traces",p,height=max(4,2.5*length(selected)))

manifest <- readRDS(file.path(root,"manifest.rds"))
stopifnot(identical(manifest$model_hash,tools::md5sum(mf06_model_file)),
  identical(manifest$script_hash,tools::md5sum("dev/checks/2026-12-07_11_bayesian_targeted.R")),
  identical(manifest$source_hashes,tools::md5sum(names(manifest$source_hashes))),
  identical(manifest$simulation_hashes,tools::md5sum(names(manifest$simulation_hashes))))
run_manifest <- list(run_date="2026-12-07",stage="MF-06 weekly Bayesian confirmation",partial=partial,
  datasets_planned=80L,fits_planned=240L,fits_complete=nrow(grid),fits_reliable=sum(diagnostics$reliable),
  seeds=sort(unique(design$seed)),models=c("no_FoI","HERMES","POLYMOD"),age_adjusted_all_models=TRUE,
  calendar_bin_width=7L,chains=4L,priors=mf06_priors,intercept_prior="Normal(0,2) in each arm's offset units",
  age_prior="Exchangeable zero-sum log-age effects, each marginal SD 2",sampling_plan=mf06_plan,
  input_hashes=as.list(manifest$simulation_hashes),source_hashes=as.list(manifest$source_hashes),
  stan_hash=unname(manifest$model_hash),script_hash=unname(manifest$script_hash),
  report_hash=unname(tools::md5sum("dev/checks/2026-12-07_11_bayesian_targeted_report.R")),
  cmdstan=as.character(cmdstanr::cmdstan_version()),cmdstanr=as.character(packageVersion("cmdstanr")),R=R.version.string)
if(file.exists(file.path(root,"compiler-note.json")))
  run_manifest$compiler_note <- jsonlite::fromJSON(file.path(root,"compiler-note.json"))
jsonlite::write_json(run_manifest,file.path(report,"run-manifest.json"),pretty=TRUE,auto_unbox=TRUE)
saveRDS(manifest,file.path(report,"run-input-manifest.rds"))
writeLines(capture.output(sessionInfo()),file.path(report,"session-info.txt"))
capture.output({
  cat("Completed fits:",nrow(grid),"; reliable:",sum(diagnostics$reliable),"\n")
  cat("\nFinal numerical diagnostics\n");print(summary(diagnostics[,c("max_rhat","min_ess_bulk","min_ess_tail","divergences","max_treedepth_hits","min_ebfmi")]))
  cat("\nLate estimates: all reliable seeds\n");print(as.data.frame(summary[summary$band=="90+",]),row.names=FALSE)
  cat("\nLate paired contrasts: all reliable seeds\n");print(as.data.frame(contrasts[contrasts$band=="90+",]),row.names=FALSE)
  cat("\nExtra FoI benefit under oldest-first versus random (negative absolute-error difference favours targeting)\n");print(as.data.frame(policy_contrasts[policy_contrasts$band=="90+",]),row.names=FALSE)
  cat("\nLate estimates: both late bands have cases\n");print(as.data.frame(supported[supported$band=="90+",]),row.names=FALSE)
  cat("\nOriginal screen versus Bayesian fits, common estimable seeds\n");print(as.data.frame(method_comparison),row.names=FALSE)
},file=file.path(report,"report.txt"))
message("Reported ",nrow(grid)," fits; ",sum(diagnostics$reliable)," pass final diagnostics.")
