# Deterministic preflight for the compact MF-06 Bayesian likelihood.
Sys.setenv(MF06_BAYES_STAGE = "functions")
source("dev/checks/2026-12-07_11_bayesian_targeted.R")
stopifnot(nrow(read.csv(file.path(root,"input-audit.csv"))) == 80L)
set.seed(6112026)
max_difference <- 0
for (scenario in c("waning","no_waning")) for (policy in c("random","oldest_first")) {
  for (seed in c(2026,12026)) {
    p <- readRDS(file.path(root,"inputs",paste0(scenario,"_",seed,"_",policy,".rds")))
    z <- p$cells
    k <- nlevels(z$age_group); q <- mf06_age_basis(k)
    stopifnot(max(abs(crossprod(q)-diag(k-1))) < 1e-12, max(abs(colSums(q))) < 1e-12,
      max(abs(diag(q %*% t(q))*k/(k-1)-1)) < 1e-12)
    for (model in c("no_FoI","HERMES","POLYMOD")) {
      d <- p$inputs[[model]]
      offset <- if (model == "no_FoI") rep(1,nrow(z)) else z[[model]]
      for (i in 1:10) {
        beta <- rnorm(d$T_calendar,-6,.3)
        gamma <- rnorm(d$T_vax,-1,.3)
        age <- as.numeric(2*sqrt(k/(k-1))*q %*% rnorm(k-1,0,.3))
        full_eta <- beta[z$calendar_bin]+gamma[z$tvax_bin]*z$vax_status+age[as.integer(z$age_group)]
        cell_loglik <- sum(z$Y*full_eta - z$n_persdays*offset*exp(full_eta))
        eta <- beta[d$calendar_bin]+gamma[d$tvax_bin]*d$vax
        compact <- sum(d$Y_group*eta)+sum(d$Y_age*age)-sum(exp(eta)*as.numeric(d$exposure %*% exp(age)))
        delta <- abs(compact-cell_loglik)
        max_difference <- max(max_difference,delta)
        stopifnot(delta < 1e-7, abs(sum(age)) < 1e-12)
      }
    }
  }
}
cat("PASS exact full-cell versus compact likelihood: 240 parameter/model/data checks; maximum difference",max_difference,"\n")
cat("PASS orthogonal age basis, sum-to-zero constraint and equal marginal age-prior variances\n")

# Synthetic chain arrays test draw-level weighting and uncertainty propagation.
set.seed(13)
it <- 300; chains <- 4; tv <- 161
vars <- c("gamma1_raw", "sigma_gamma", paste0("gamma_innov_raw[",1:(tv-1),"]"),paste0("VE[",1:tv,"]"))
raw <- array(NA_real_,c(it,chains,length(vars)),dimnames=list(NULL,NULL,vars))
raw[,,"gamma1_raw"] <- matrix(rnorm(it*chains),it)
raw[,,"sigma_gamma"] <- matrix(runif(it*chains,.05,.2),it)
g <- matrix(-1+raw[,,"gamma1_raw"],it)
raw[,,"VE[1]"] <- 1-exp(g)
for(t in 2:tv) {
  v <- paste0("gamma_innov_raw[",t-1,"]")
  raw[,,v] <- matrix(rnorm(it*chains),it)
  g <- g+raw[,,"sigma_gamma"]*raw[,,v]
  raw[,,paste0("VE[",t,"]")] <- 1-exp(g)
}
fixture <- list(weights=seq_len(tv),events=rep(1,tv),truth=rep(.8,tv))
s <- mf06_band_draws(posterior::as_draws_array(raw),fixture)
expected <- apply(raw[,,paste0("VE[",(120:160)+1,"]"),drop=FALSE],c(1,2),
  function(x)weighted.mean(x,fixture$weights[(120:160)+1]))
stopifnot(max(abs(s$draws[,,"120+"]-expected))<1e-10,
 abs(s$bands$estimate[s$bands$band=="120+"]-median(expected))<1e-10,
 abs(s$bands$lower[s$bands$band=="120+"]-quantile(expected,.05))<1e-10,
 abs(s$bands$upper[s$bands$band=="120+"]-quantile(expected,.95))<1e-10,
 all(is.finite(s$bands$posterior_sd_loghr)))
cat("PASS band posterior medians/intervals average individual draws with person-time weights\n")
