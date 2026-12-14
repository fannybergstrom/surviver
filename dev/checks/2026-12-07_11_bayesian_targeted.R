# MF-06 Bayesian confirmation on the same 80 saved simulations.
# Run from the package root, with R_LIBS pointing to pkgload if necessary.
# MF06_BAYES_STAGE: functions, prepare, compile, fit, report, all.
# MF06_BAYES_SHARD=1..N and MF06_BAYES_SHARDS=N partition dataset IDs.
# MF06_BAYES_MODELS selects comma-separated no_FoI,HERMES,POLYMOD.
# All fitting inputs/settings are immutable once a run directory is created.

mf06_bands <- c("8-13", "14-29", "30-44", "45-59", "60-89", "90-119", "120+")
mf06_model_file <- "dev/checks/models/ve_calendar_age.stan"
mf06_plan <- data.frame(attempt = 1:3, adapt_delta = c(.995, .999, .999),
  max_treedepth = c(12L, 13L, 14L), warmup = c(1000L, 2000L, 2000L),
  sampling = c(1000L, 1000L, 2000L))
mf06_priors <- list(gamma_initial_mean = -1, gamma_initial_sd = 1,
  sigma_gamma_prior_scale = .5, sigma_beta_prior_scale = .5, age_prior_sd = 2)

mf06_atomic <- function(object, path) {
  saveRDS(object, paste0(path, ".tmp"), compress = "gzip")
  stopifnot(file.rename(paste0(path, ".tmp"), path))
}

mf06_ids <- function() {
  x <- expand.grid(policy = c("random", "oldest_first"),
    seed = 2026L + 1000L*(0:19), scenario = c("waning", "no_waning"), stringsAsFactors = FALSE)
  x$id <- paste(x$scenario, x$seed, x$policy, sep = "_")
  x$dataset_index <- seq_len(nrow(x))
  x
}

# Orthogonal basis gives exchangeable marginal N(0, age_prior_sd^2)
# effects constrained to sum to zero, independent of the overall intercept.
mf06_age_basis <- function(k) {
  x <- stats::contr.helmert(k)
  sweep(x, 2, sqrt(colSums(x^2)), "/")
}

mf06_collapse <- function(cells, exposure_name) {
  stopifnot(all((cells$tvax_bin > 1) == (cells$vax_status == 1)))
  key <- cells$calendar_bin + (cells$tvax_bin-1L)*max(cells$calendar_bin)
  keys <- sort(unique(key)); group <- match(key, keys)
  first <- match(keys, key); k <- nlevels(cells$age_group)
  offset <- if (exposure_name == "no_FoI") rep(1, nrow(cells)) else cells[[exposure_name]]
  weighted <- cells$n_persdays * offset
  exposure <- matrix(0, nrow = length(keys), ncol = k)
  for (a in seq_len(k)) {
    keep <- as.integer(cells$age_group) == a
    z <- rowsum(weighted[keep], group[keep], reorder = TRUE)
    exposure[as.integer(rownames(z)), a] <- z[, 1]
  }
  list(G = length(keys), K = k, T_vax = max(cells$tvax_bin),
    T_calendar = max(cells$calendar_bin),
    Y_group = as.numeric(rowsum(cells$Y, group, reorder = TRUE)),
    Y_age = as.numeric(rowsum(cells$Y, as.integer(cells$age_group), reorder = TRUE)),
    exposure = exposure, age_basis = mf06_age_basis(k),
    tvax_bin = as.integer(cells$tvax_bin[first]),
    calendar_bin = as.integer(cells$calendar_bin[first]),
    vax = as.numeric(cells$vax_status[first]))
}

mf06_prepare <- function(root, sim_root) {
  pkgload::load_all(quiet = TRUE)
  dir.create(file.path(root, "inputs"), recursive = TRUE, showWarnings = FALSE)
  design <- mf06_ids()
  hashes <- tools::md5sum(file.path(sim_root, paste0(design$id, ".rds")))
  stopifnot(!anyNA(hashes))
  scientific <- c("R/prepare.R", "R/foi.R", "R/contact_hermes.R", "R/stan.R", "data/polymod_nl.rda")
  manifest <- list(design = design, simulation_hashes = hashes,
    source_hashes = tools::md5sum(scientific), model_hash = tools::md5sum(mf06_model_file),
    priors = mf06_priors, sampling_plan = mf06_plan, chains = 4L,
    script_hash = tools::md5sum("dev/checks/2026-12-07_11_bayesian_targeted.R"))
  path <- file.path(root, "manifest.rds")
  if (file.exists(path)) stopifnot(identical(readRDS(path), manifest))
  else mf06_atomic(manifest, path)
  audit <- list()
  old_estimates <- read.csv(file.path(sim_root, "estimates.csv"))
  for (j in seq_len(nrow(design))) {
    id <- design$id[j]; message("PREPARE ", id)
    r <- readRDS(file.path(sim_root, paste0(id, ".rds")))
    path <- file.path(root, "inputs", paste0(id, ".rds"))
    if (file.exists(path)) { audit[[id]] <- readRDS(path)$audit; next }
    sim <- r$sim; pop <- ve_population(sim)
    prevalence <- daily_prevalence(daily_incidence(pop), 7, 2)
    n <- age_group_sizes(pop)
    hermes <- force_of_infection(prevalence, n, contact_matrix_hermes(sim$demographic, sim$params), theta = 0, lag = 1)
    polymod <- force_of_infection(prevalence, n, polymod_nl, theta = 0, lag = 1)
    pd <- expand_person_days(counting_process(pop,
      censor_at_vaccination = reported_soon_after_vaccination(pop, 7)))
    cells <- make_stan_data(pd, hermes, calendar_bin_width = 7L)$cells
    cells$dsv <- cells$tvax_bin-1L
    key <- function(x) paste(x$day, x$age_group)
    cells$HERMES <- cells$Ibar
    cells$POLYMOD <- polymod$Ibar[match(key(cells), key(polymod))]
    cells$band <- cut(cells$dsv, c(0, 8, 14, 30, 45, 60, 90, 120, Inf),
      c("1-7", mf06_bands), right = FALSE)
    stopifnot(!anyNA(cells$POLYMOD), sum(cells$Y) == sum(pd$event),
      sum(cells$n_persdays) == nrow(pd), sum(cells$Y[cells$vax_status == 1 & cells$dsv <= 7]) == 0)
    weights <- as.numeric(tapply(cells$n_persdays[cells$vax_status==1],
      factor(cells$dsv[cells$vax_status==1], levels = 0:max(cells$dsv)), sum))
    weights[is.na(weights)] <- 0
    events <- as.numeric(tapply(cells$Y[cells$vax_status==1],
      factor(cells$dsv[cells$vax_status==1], levels = 0:max(cells$dsv)), sum))
    events[is.na(events)] <- 0
    truth <- true_ve(0:max(cells$dsv), sim$params)
    prior <- old_estimates[old_estimates$scenario == r$scenario & old_estimates$policy == r$policy &
      old_estimates$seed == r$seed & old_estimates$model == "no_FoI", ]
    for (b in mf06_bands) {
      keep <- cells$vax_status == 1 & !is.na(cells$band) & cells$band == b
      old <- prior[prior$band == b, ]
      stopifnot(sum(cells$Y[keep]) == old$events, sum(cells$n_persdays[keep]) == old$person_days,
        abs(weighted.mean(true_ve(cells$dsv[keep], sim$params), cells$n_persdays[keep])-old$truth) < 1e-12)
    }
    inputs <- lapply(c("no_FoI", "HERMES", "POLYMOD"), function(m) c(mf06_collapse(cells, m), mf06_priors))
    names(inputs) <- c("no_FoI", "HERMES", "POLYMOD")
    for (d in inputs) stopifnot(sum(d$Y_group) == sum(cells$Y), sum(d$Y_age) == sum(cells$Y))
    a <- cbind(design[j, ], cells = nrow(cells), collapsed_groups = inputs[[1]]$G,
      person_days = sum(cells$n_persdays), cases = sum(cells$Y),
      vaccinated_cases = sum(events), late_cases = sum(events[(0:max(cells$dsv)) >= 90]),
      same_as_poisson_screen = TRUE)
    prepared <- list(design = design[j, ], inputs = inputs, cells = cells,
      weights = weights, events = events, truth = truth, audit = a)
    mf06_atomic(prepared, path); audit[[id]] <- a
    rm(pd); invisible(gc(FALSE))
  }
  write.csv(do.call(rbind, audit), file.path(root, "input-audit.csv"), row.names = FALSE)
  stopifnot(identical(hashes, tools::md5sum(names(hashes))))
  invisible(manifest)
}

mf06_compile <- function(root) {
  dir.create(file.path(root, "model"), recursive = TRUE, showWarnings = FALSE)
  target <- file.path(root, "model", "ve_calendar_age.stan")
  if (file.exists(target)) stopifnot(identical(unname(tools::md5sum(target)), unname(tools::md5sum(mf06_model_file))))
  else stopifnot(file.copy(mf06_model_file, target))
  cmdstanr::cmdstan_model(target,
    cpp_options = list(stan_cpp_optims = TRUE, PRECOMPILED_HEADERS = FALSE))
}

mf06_band_draws <- function(draws, prepared) {
  # Average VE for each posterior draw first, then form its interval.
  ve <- draws[, , paste0("VE[", seq_along(prepared$weights), "]"), drop = FALSE]
  raw <- unclass(posterior::as_draws_matrix(draws))
  gamma <- matrix(NA_real_, nrow(raw), length(prepared$weights))
  gamma[,1] <- mf06_priors$gamma_initial_mean + mf06_priors$gamma_initial_sd * raw[,"gamma1_raw"]
  for (t in 2:ncol(gamma)) gamma[,t] <- gamma[,t-1] + raw[,"sigma_gamma"] * raw[,paste0("gamma_innov_raw[",t-1,"]")]
  hr <- exp(gamma)
  stopifnot(max(abs((1-hr)-matrix(ve,nrow=nrow(raw)))/(1+abs(1-hr))) < 1e-7)
  day <- seq_along(prepared$weights)-1L
  labels <- c(mf06_bands, "90+")
  ans <- array(NA_real_, c(dim(ve)[1:2], length(labels)), dimnames = list(NULL, NULL, labels))
  summary <- list()
  for (b in labels) {
    keep <- if (b == "90+") day >= 90 else as.character(cut(day,
      c(8, 14, 30, 45, 60, 90, 120, Inf), mf06_bands, right = FALSE)) == b
    keep[is.na(keep)] <- FALSE
    w <- prepared$weights*keep
    stopifnot(sum(w) > 0)
    w <- w/sum(w)
    average_hr <- as.numeric(hr %*% w)
    a <- 1-average_hr
    ans[, , b] <- matrix(a, nrow = dim(ve)[1])
    s <- posterior::summarise_draws(posterior::as_draws_array(ans[, , b, drop = FALSE]),
      median = stats::median, lower = ~quantile(.x,.05,names=FALSE), upper = ~quantile(.x,.95,names=FALSE),
      sd = stats::sd, rhat = posterior::rhat, ess_bulk = posterior::ess_bulk,
      ess_tail = posterior::ess_tail,
      mcse_median = ~as.numeric(posterior::mcse_quantile(.x, .5)))
    loghr <- log(average_hr)
    summary[[b]] <- data.frame(band = b, truth = sum(prepared$truth*w),
      events = sum(prepared$events[keep]), person_days = sum(prepared$weights[keep]),
      estimate = s$median, lower = s$lower, upper = s$upper, posterior_sd_ve = s$sd,
      posterior_sd_loghr = sd(loghr), rhat = s$rhat, ess_bulk = s$ess_bulk,
      ess_tail = s$ess_tail, mcse_median = s$mcse_median,
      positive_events_both_late_bands = sum(prepared$events[day>=90 & day<120]) > 0 && sum(prepared$events[day>=120]) > 0)
  }
  list(bands = do.call(rbind, summary), draws = ans)
}

mf06_quality <- function(draws, chain, bands) {
  s <- posterior::summarise_draws(draws)
  # Exclude lp__ only; include every scalar parameter and derived VE day.
  s <- s[s$variable != "lp__", ]
  d <- data.frame(max_rhat = max(c(s$rhat, bands$rhat)),
    min_ess_bulk = min(c(s$ess_bulk,bands$ess_bulk)),
    min_ess_tail = min(c(s$ess_tail,bands$ess_tail)),
    divergences = sum(chain$num_divergent), max_treedepth_hits = sum(chain$num_max_treedepth),
    min_ebfmi = min(chain$ebfmi), worst_rhat_parameter = s$variable[which.max(s$rhat)])
  d$reliable <- with(d, is.finite(max_rhat) && max_rhat < 1.01 && min_ess_bulk >= 400 &&
    min_ess_tail >= 400 && divergences == 0 && max_treedepth_hits == 0 && min_ebfmi >= .3)
  list(diagnostics = d, parameters = s)
}

mf06_fit <- function(root, shard = 1L, shards = 1L, models = c("no_FoI", "HERMES", "POLYMOD")) {
  stopifnot(length(shard)==1L, length(shards)==1L, !is.na(shard), !is.na(shards),
    shard >= 1L, shards >= shard)
  manifest <- readRDS(file.path(root, "manifest.rds"))
  stopifnot(identical(manifest$model_hash, tools::md5sum(mf06_model_file)),
    identical(manifest$script_hash, tools::md5sum("dev/checks/2026-12-07_11_bayesian_targeted.R")),
    identical(manifest$priors, mf06_priors), identical(manifest$sampling_plan, mf06_plan),
    all(models %in% c("no_FoI", "HERMES", "POLYMOD")))
  mod <- mf06_compile(root)
  design <- mf06_ids()
  jobs <- design[(design$dataset_index-1L) %% shards == shard-1L, ]
  for (j in seq_len(nrow(jobs))) {
    id <- jobs$id[j]; p <- readRDS(file.path(root, "inputs", paste0(id, ".rds")))
    for (model in models) {
      dest <- file.path(root, "fits", id, model)
      dir.create(dest, recursive = TRUE, showWarnings = FALSE)
      final <- file.path(dest, "summary.rds")
      if (file.exists(final)) { message("REUSE ", id, " ", model); next }
      data <- p$inputs[[model]]
      seed <- 500000L + jobs$dataset_index[j]*100L + match(model, c("no_FoI", "HERMES", "POLYMOD"))
      set.seed(seed)
      initial_beta <- log(sum(data$Y_group[data$vax==0])/sum(data$exposure[data$vax==0, ]))
      init <- lapply(1:4, function(i) list(log_beta = initial_beta+rnorm(1,0,.1),
        gamma1_raw = rnorm(1,0,.1), gamma_innov_raw = rnorm(data$T_vax-1,0,.05),
        sigma_gamma = runif(1,.1,.2), beta_innov_raw = rnorm(data$T_calendar-1,0,.05),
        sigma_beta = runif(1,.1,.3), age_raw = rnorm(data$K-1,0,.1)))
      attempts <- list()
      for (a in seq_len(nrow(mf06_plan))) {
        plan <- mf06_plan[a, ]; attempt_dir <- file.path(dest, paste0("attempt_", a))
        dir.create(attempt_dir, showWarnings = FALSE)
        metadata <- file.path(attempt_dir, "run.rds")
        message("START ", id, " ", model, " attempt ", a, " ", Sys.time())
        csv <- list.files(attempt_dir, "[.]csv$", full.names = TRUE)
        if (file.exists(file.path(attempt_dir,"complete.rds"))) {
          saved <- readRDS(file.path(attempt_dir,"complete.rds"))
          draws <- readRDS(file.path(attempt_dir,"draws.rds"))
          chain <- saved$chain; elapsed <- saved$elapsed
        } else {
          # An incomplete interrupted attempt must not be mistaken for a fit.
          if (length(csv)) unlink(csv)
          mf06_atomic(list(plan = plan, seed = seed, init = init, data_hash = tools::md5sum(file.path(root,"inputs",paste0(id,".rds")))), metadata)
          start <- Sys.time()
          fit <- mod$sample(data = data, seed = seed, init = init,
            chains = 4, parallel_chains = 4, iter_warmup = plan$warmup, iter_sampling = plan$sampling,
            adapt_delta = plan$adapt_delta, max_treedepth = plan$max_treedepth,
            output_dir = attempt_dir, refresh = 0, show_messages = FALSE, sig_figs = 10)
          elapsed <- as.numeric(difftime(Sys.time(),start,units="secs"))
          draws <- fit$draws(); chain <- fit$diagnostic_summary()
          stopifnot(identical(as.integer(dim(draws)[1:2]), c(plan$sampling,4L)))
          mf06_atomic(draws, file.path(attempt_dir,"draws.rds"))
          mf06_atomic(list(chain=chain,elapsed=elapsed), file.path(attempt_dir,"complete.rds"))
        }
        band <- mf06_band_draws(draws, p)
        qc <- mf06_quality(draws, chain, band$bands)
        diagnostic <- cbind(jobs[j, ], model = model, fit_seed = seed, plan,
          elapsed_seconds = elapsed, qc$diagnostics)
        attempts[[a]] <- diagnostic
        print(diagnostic)
        mf06_atomic(list(diagnostic = diagnostic, parameters = qc$parameters, chain = chain),
          file.path(attempt_dir,"diagnostics.rds"))
        if (diagnostic$reliable || a == nrow(mf06_plan)) break
        message("Retrying numerical diagnostics; data/model unchanged.")
      }
      ve <- posterior::summarise_draws(draws[, , grep("^VE\\[",dimnames(draws)[[3]]),drop=FALSE],
        median = stats::median, lower = ~quantile(.x,.05,names=FALSE), upper = ~quantile(.x,.95,names=FALSE))
      ve$day <- as.integer(sub("VE\\[([0-9]+)\\]", "\\1",ve$variable))-1L
      ve$truth <- p$truth[ve$day+1L]; ve$events <- p$events[ve$day+1L]; ve$person_days <- p$weights[ve$day+1L]
      bands <- cbind(jobs[j, ], model = model, band$bands)
      bands$reliable <- diagnostic$reliable
      result <- list(diagnostics = diagnostic, attempts = do.call(rbind, attempts), bands = bands,
        daily_ve = ve, parameter_summary = qc$parameters, chain_diagnostics = chain,
        input_hash = tools::md5sum(file.path(root,"inputs",paste0(id,".rds"))),
        model_hash = manifest$model_hash, band_draws = band$draws)
      mf06_atomic(result, final)
      message("DONE ", id, " ", model, " reliable=", diagnostic$reliable, " ", Sys.time())
      rm(draws, result); invisible(gc(FALSE))
    }
  }
}

stage <- Sys.getenv("MF06_BAYES_STAGE", "all")
stopifnot(stage %in% c("functions", "prepare", "compile", "fit", "all"))
root <- Sys.getenv("SURVIVER_CHECKS_OUT", file.path(tempdir(), "surviver-mf06-bayes"))
dir.create(root, recursive = TRUE, showWarnings = FALSE); root <- normalizePath(root)
sim_root <- normalizePath(Sys.getenv("MF06_SIMULATIONS", "dev/results/2026-12-07_10_targeted_vaccination"), mustWork=TRUE)
if (stage %in% c("prepare", "all")) mf06_prepare(root, sim_root)
if (stage == "compile") mf06_compile(root)
if (stage %in% c("fit", "all")) mf06_fit(root,
  as.integer(Sys.getenv("MF06_BAYES_SHARD", "1")), as.integer(Sys.getenv("MF06_BAYES_SHARDS", "1")),
  strsplit(Sys.getenv("MF06_BAYES_MODELS", "no_FoI,HERMES,POLYMOD"), ",")[[1]])
