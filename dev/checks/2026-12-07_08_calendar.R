# Lab notebook entry 14 / MF-02: weekly transmission variation.
# Run from the package root. Outputs default to a temporary directory.
# Set SURVIVER_CHECKS_OUT to retain raw chains and all summaries.
# Set SURVIVER_REUSE_FITS=1 to resume a verified run: completed chains are
# reused and missing scenarios are fitted. Input, settings and version
# checks prevent accidental reuse of stale fits.
# SURVIVER_ADAPT_DELTA defaults to 0.99 after divergences in the 0.95 pilot.
# MF-01's compact summaries and exact Stan inputs are the fixed comparator.

out_dir <- Sys.getenv("SURVIVER_CHECKS_OUT",
                      file.path(tempdir(), "surviver-calendar-2026-12-07"))
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
out_dir <- normalizePath(out_dir)
Sys.setenv(R_USER_CACHE_DIR = file.path(out_dir, "cache"))
local_lib <- file.path(out_dir, "library")
dir.create(local_lib, showWarnings = FALSE)
.libPaths(c(local_lib, .libPaths()))
status <- system2(file.path(R.home("bin"), "R"), c(
  "CMD", "INSTALL", "--no-docs", "--no-html",
  shQuote(paste0("--library=", local_lib)), "."
))
if (status != 0L) stop("Could not install the current checkout locally.")
library(surviver, lib.loc = local_lib)

reference_dir <- "dev/checks/results/2026-12-07_08_calendar"
baseline_file <- "dev/checks/results/2026-12-07_07_current_fits/fit_summaries.rds"
baseline <- readRDS(baseline_file)
input_files <- c("DESCRIPTION",
                 list.files("R", pattern = "[.]R$", full.names = TRUE),
                 "inst/stan/ve_calendar.stan", "inst/stan/ve_noncentered.stan",
                 list.files("data", pattern = "[.]rda$", full.names = TRUE),
                 "inst/extdata/ve_fits.rds", baseline_file,
                 file.path(reference_dir, paste0("baseline_", c("waning", "no_waning"),
                                                 "_stan_data.rds")))
stopifnot(all(file.exists(input_files)))
input_hashes <- tools::md5sum(input_files)
adapt_delta <- as.numeric(Sys.getenv("SURVIVER_ADAPT_DELTA", "0.99"))
stopifnot(length(adapt_delta) == 1L, is.finite(adapt_delta), adapt_delta > 0, adapt_delta < 1)
settings <- list(model = "calendar", calendar_bin_width = 7L,
                 sigma_beta_prior = "half-normal(0, 0.5) per calendar bin",
                 calendar_constraint = "sum of log-transmission deviations is zero",
                 contact_matrix = "polymod_nl", theta = 0,
                 duration_infection = 7, reporting_delay = 2, lag = 1,
                 censor_window = 7, chains = 4, iter_warmup = 1000,
                 iter_sampling = 1000, adapt_delta = adapt_delta,
                 max_treedepth = 10, seed = 42)
versions <- list(R = R.version.string, platform = R.version$platform,
                 surviver = as.character(utils::packageVersion("surviver")),
                 cmdstan = as.character(cmdstanr::cmdstan_version()),
                 packages = vapply(c("cmdstanr", "posterior", "dplyr", "ggplot2", "survival"),
                                   function(p) as.character(utils::packageVersion(p)), ""),
                 hermes_commit = ve_sim_waning$hermes_commit)
reuse <- identical(Sys.getenv("SURVIVER_REUSE_FITS"), "1")
if (reuse) {
  previous <- readRDS(file.path(out_dir, "run_manifest.rds"))
  stopifnot(identical(previous$input_hashes[names(input_hashes)], input_hashes),
            identical(previous$settings, settings), identical(previous$versions, versions))
}
saveRDS(list(date = "2026-12-07", input_hashes = input_hashes,
             analysis_script_hash = tools::md5sum("dev/checks/2026-12-07_08_calendar.R"),
             settings = settings, versions = versions), file.path(out_dir, "run_manifest.rds"))
writeLines(c(capture.output(str(list(settings = settings, versions = versions))), "",
             "Input checksums:", capture.output(print(input_hashes)), "",
             capture.output(sessionInfo())), file.path(out_dir, "run_settings.txt"))

band_summary <- function(ve, cells) {
  v <- ve[ve$days_since_vax > 7, ]
  v$band <- cut(v$days_since_vax, c(8, 14, 30, 45, 60, 90, 120, Inf),
                 right = FALSE, labels = c("8-13", "14-29", "30-44", "45-59",
                                           "60-89", "90-119", "120+"))
  ans <- dplyr::bind_rows(lapply(split(v, v$band), function(z) {
    keep <- cells$vax_status == 1L & (cells$tvax_bin - 1L) %in% z$days_since_vax
    data.frame(band = as.character(z$band[1]), days = nrow(z),
               mean_truth = mean(z$truth), mean_daily_posterior_median = mean(z$median),
               mean_bias = mean(z$median - z$truth),
               pointwise_interval_inclusion = mean(z$lower <= z$truth & z$truth <= z$upper),
               mean_interval_width = mean(z$upper - z$lower),
               vaccinated_cases = sum(cells$Y[keep]),
               vaccinated_person_days = sum(cells$n_persdays[keep]))
  }))
  keep <- cells$vax_status == 1L & (cells$tvax_bin - 1L) > 7L
  stopifnot(sum(ans$vaccinated_cases) == sum(cells$Y[keep]),
            sum(ans$vaccinated_person_days) == sum(cells$n_persdays[keep]))
  ans
}

fit_metrics <- function(ve, expected) {
  v <- ve[ve$days_since_vax > 7, ]
  late <- v$days_since_vax >= 90
  y <- expected$observed
  mu <- expected$mean
  dev_terms <- mu - y
  positive <- y > 0
  dev_terms[positive] <- dev_terms[positive] + y[positive] * log(y[positive] / mu[positive])
  data.frame(days_assessed = nrow(v), mean_absolute_error_day8plus = mean(abs(v$median - v$truth)),
             rmse_day8plus = sqrt(mean((v$median - v$truth)^2)),
             mean_bias_day90plus = mean(v$median[late] - v$truth[late]),
             mean_absolute_error_day90plus = mean(abs(v$median[late] - v$truth[late])),
             mean_interval_width_day8plus = mean(v$upper - v$lower),
             pointwise_interval_inclusion_day8plus = mean(v$lower <= v$truth & v$truth <= v$upper),
             daily_group_poisson_deviance = 2 * sum(dev_terms))
}

cat("Outputs:", out_dir, "\nCmdStan:", versions$cmdstan, "\n")
results <- list()
for (nm in c("waning", "no_waning")) {
  cat("\n== Weekly calendar model:", nm, "==\n")
  sim <- get(paste0("ve_sim_", nm))
  pop <- ve_population(sim)
  inc <- daily_incidence(pop)
  prev <- daily_prevalence(inc, duration_infection = 7, reporting_delay = 2)
  foi <- force_of_infection(prev, age_group_sizes(pop), contact_matrix = polymod_nl,
                            theta = 0, lag = 1)
  early <- reported_soon_after_vaccination(pop, window = 7)
  sd <- make_stan_data(expand_person_days(counting_process(pop, censor_at_vaccination = early)),
                       foi, calendar_bin_width = 7L)
  old_sd <- readRDS(file.path(reference_dir, paste0("baseline_", nm, "_stan_data.rds")))
  stopifnot(identical(sd$cells[, names(old_sd$cells)], old_sd$cells),
            identical(sd$data[names(old_sd$data)], old_sd$data),
            length(early) == baseline[[nm]]$settings$n_censored,
            sd$data$T_calendar == 26L)
  cat("Exact MF-01 data equality confirmed;", sd$data$T_calendar, "calendar weeks.\n")
  scenario_dir <- file.path(out_dir, nm)
  draws_dir <- file.path(scenario_dir, "draws")
  dir.create(draws_dir, recursive = TRUE, showWarnings = FALSE)
  existing_csv <- list.files(draws_dir, "[.]csv$", full.names = TRUE)
  if (reuse && length(existing_csv)) {
    stopifnot(length(existing_csv) == 4L,
              identical(sd, readRDS(file.path(scenario_dir, "stan_data.rds"))))
    fit <- cmdstanr::as_cmdstan_fit(existing_csv)
    timing_file <- file.path(scenario_dir, "elapsed_seconds.rds")
    elapsed <- if (file.exists(timing_file)) readRDS(timing_file) else NA_real_
  } else {
    if (length(existing_csv)) stop("Choose an empty output directory or reuse a completed run explicitly.")
    saveRDS(sd, file.path(scenario_dir, "stan_data.rds"), compress = "xz")
    started <- Sys.time()
    fit <- fit_ve(sd, model = "calendar", chains = 4, iter_warmup = 1000,
                  iter_sampling = 1000, adapt_delta = settings$adapt_delta, max_treedepth = 10,
                  seed = 42, output_dir = draws_dir, refresh = 250)
    elapsed <- as.numeric(difftime(Sys.time(), started, units = "secs"))
    saveRDS(elapsed, file.path(scenario_dir, "elapsed_seconds.rds"))
  }

  parameters <- fit$summary(c("log_beta", "sigma_gamma", "gamma1_raw", "gamma_innov_raw",
                              "beta_innov_raw", "sigma_beta", "VE", "log_beta_calendar"))
  chains <- fit$diagnostic_summary()
  ve <- extract_ve(fit)
  ve$truth <- true_ve(ve$days_since_vax, sim$params)
  expected <- expected_cases(fit, sd, by = c("day", "vax_status"))
  expected$residual <- expected$observed - expected$mean
  stopifnot(identical(expected$observed, baseline[[nm]]$expected$observed),
            identical(expected$day, baseline[[nm]]$expected$day),
            identical(expected$vax_status, baseline[[nm]]$expected$vax_status))

  # Check identifiability and the likelihood's calendar/time-since-vax indexing
  # against actual posterior output, allowing for CSV rounding.
  cal_draws <- unclass(posterior::as_draws_matrix(fit$draws(c("log_beta", "calendar_effect", "log_beta_calendar"))))
  effects <- cal_draws[, paste0("calendar_effect[", seq_len(sd$data$T_calendar), "]"), drop = FALSE]
  log_betas <- cal_draws[, paste0("log_beta_calendar[", seq_len(sd$data$T_calendar), "]"), drop = FALSE]
  max_center_error <- max(abs(rowSums(effects)))
  max_beta_error <- max(abs(log_betas - cal_draws[, "log_beta"] - effects))
  stopifnot(max_center_error < 1e-5, max_beta_error < 1e-5)
  probe <- unique(as.integer(round(seq(1, sd$data$N, length.out = 6))))
  probe_variables <- c(paste0("log_mu[", probe, "]"),
                       paste0("gamma[", unique(sd$data$tvax_bin[probe]), "]"))
  probe_draws <- unclass(posterior::as_draws_matrix(fit$draws(probe_variables)))
  max_likelihood_error <- max(vapply(probe, function(i) {
    reconstructed <- log_betas[, sd$data$calendar_bin[i]] + sd$data$log_Ibar[i] +
      sd$data$log_persdays[i] + probe_draws[, paste0("gamma[", sd$data$tvax_bin[i], "]")] * sd$data$vax[i]
    max(abs(reconstructed - probe_draws[, paste0("log_mu[", i, "]")]))
  }, numeric(1)))
  stopifnot(max_likelihood_error < 1e-5)

  diag_row <- data.frame(
    population = nrow(pop), censored_at_vaccination = length(early), cells = nrow(sd$cells),
    person_days = sum(sd$cells$n_persdays), events = sum(sd$data$Y),
    vaccinated_events = sum(sd$cells$Y[sd$cells$vax_status == 1L]),
    calendar_weeks = sd$data$T_calendar, elapsed_seconds = elapsed,
    max_rhat = max(parameters$rhat, na.rm = TRUE),
    min_ess_bulk = min(parameters$ess_bulk, na.rm = TRUE),
    min_ess_tail = min(parameters$ess_tail, na.rm = TRUE),
    divergences = sum(chains$num_divergent), max_treedepth_hits = sum(chains$num_max_treedepth),
    min_ebfmi = min(chains$ebfmi), log_beta_median = parameters$median[parameters$variable == "log_beta"],
    sigma_gamma_median = parameters$median[parameters$variable == "sigma_gamma"],
    sigma_beta_median = parameters$median[parameters$variable == "sigma_beta"],
    max_calendar_centering_error = max_center_error,
    max_calendar_reconstruction_error = max_beta_error,
    max_log_mu_reconstruction_error = max_likelihood_error)
  print(diag_row)

  cal_summary <- fit$summary("log_beta_calendar", median = stats::median,
                             q5 = function(x) stats::quantile(x, 0.05, names = FALSE),
                             q95 = function(x) stats::quantile(x, 0.95, names = FALSE))
  week <- as.integer(sub("log_beta_calendar\\[(\\d+)\\]", "\\1", cal_summary$variable))
  calendar <- data.frame(week = week, start_day = (week - 1L) * 7L + 1L,
                         end_day = pmin(week * 7L, sim$study_end),
                         median = cal_summary$median, lower = cal_summary$q5, upper = cal_summary$q95)
  totals <- aggregate(cbind(observed, mean) ~ vax_status, expected, sum)
  names(totals)[names(totals) == "mean"] <- "expected_mean"
  current <- list(ve = ve, expected = expected, diagnostics = diag_row,
                   parameter_summary = parameters, chain_diagnostics = chains, calendar = calendar,
                   bands = band_summary(ve, sd$cells), case_totals = totals,
                   settings = c(settings, list(n_censored = length(early))), output_files = fit$output_files())
  saveRDS(current, file.path(scenario_dir, "fit_summary.rds"), compress = "xz")
  results[[nm]] <- list(constant = baseline[[nm]], calendar = current)

  trace_vars <- c("log_beta", "sigma_gamma", "sigma_beta", "VE[15]", "VE[61]", "VE[121]",
                   "log_beta_calendar[1]", "log_beta_calendar[13]", "log_beta_calendar[26]")
  trace_draws <- as.data.frame(posterior::as_draws_df(fit$draws(trace_vars)))
  traces <- dplyr::bind_rows(lapply(trace_vars, function(p) {
    data.frame(iteration = trace_draws$.iteration, chain = factor(trace_draws$.chain),
               parameter = p, value = trace_draws[[p]])
  }))
  plot <- ggplot2::ggplot(traces, ggplot2::aes(iteration, value, colour = chain)) +
    ggplot2::geom_line(linewidth = 0.22, alpha = 0.65) +
    ggplot2::facet_wrap(~ parameter, scales = "free_y", ncol = 3) +
    ggplot2::labs(title = paste("Weekly transmission:", gsub("_", " ", nm)),
                   x = "Post-warmup iteration", y = NULL, colour = "Chain") +
    ggplot2::theme_minimal(base_size = 10)
  ggplot2::ggsave(file.path(out_dir, paste0("traces_", nm, ".png")), plot,
                   width = 12, height = 8, dpi = 150)
  rm(fit, sd, old_sd, cal_draws, effects, log_betas, probe_draws, trace_draws)
  invisible(gc())
}

combine <- function(component) {
  dplyr::bind_rows(lapply(names(results), function(nm) {
    dplyr::bind_rows(lapply(c("constant", "calendar"), function(model) {
      a <- if (component == "metrics") {
        fit_metrics(results[[nm]][[model]]$ve, results[[nm]][[model]]$expected)
      } else results[[nm]][[model]][[component]]
      a$scenario <- nm
      a$model <- model
      a
    }))
  }))
}
saveRDS(results, file.path(out_dir, "comparison.rds"), compress = "xz")
for (component in c("metrics", "diagnostics", "bands", "case_totals", "ve", "expected")) {
  utils::write.csv(combine(component), file.path(out_dir, paste0(component, ".csv")), row.names = FALSE)
}
calendar <- dplyr::bind_rows(lapply(names(results), function(nm) {
  a <- results[[nm]]$calendar$calendar
  a$scenario <- nm
  a$constant_log_beta_median <- results[[nm]]$constant$diagnostics$log_beta_median
  a
}))
utils::write.csv(calendar, file.path(out_dir, "calendar.csv"), row.names = FALSE)

colours <- c(constant = "#A66A30", calendar = "#0072B2")
labels <- c(constant = "Constant transmission (MF-01)", calendar = "Weekly transmission (MF-02)")
label_scenario <- function(x) factor(x, levels = c("waning", "no_waning"), labels = c("Waning", "No waning"))
ve_all <- combine("ve")
ve_all <- ve_all[ve_all$days_since_vax > 7, ]
ve_all$scenario <- label_scenario(ve_all$scenario)
truth <- ve_all[ve_all$model == "constant", ]
plot <- ggplot2::ggplot(ve_all, ggplot2::aes(days_since_vax, colour = model, fill = model)) +
  ggplot2::geom_ribbon(ggplot2::aes(ymin = lower, ymax = upper), alpha = 0.13, colour = NA) +
  ggplot2::geom_line(ggplot2::aes(y = median), linewidth = 0.8) +
  ggplot2::geom_line(data = truth, ggplot2::aes(y = truth), colour = "black", linetype = "dashed", linewidth = 0.75) +
  ggplot2::geom_hline(yintercept = 0, colour = "grey65") +
  ggplot2::facet_wrap(~ scenario) +
  ggplot2::scale_colour_manual(values = colours, labels = labels) +
  ggplot2::scale_fill_manual(values = colours, labels = labels) +
  ggplot2::scale_y_continuous(labels = scales::percent) +
  ggplot2::labs(title = "Effect of weekly transmission variation on VE estimates",
                 subtitle = "Lines: posterior medians. Bands: 90% credible intervals. Black dashed: true VE at infection.",
                 x = "Days since vaccination (at report)", y = "Vaccine effectiveness", colour = NULL, fill = NULL,
                 caption = "Identical data and seven-day censoring. Days 1–7 excluded. Infection-to-reporting delays remain unmodelled.") +
  ggplot2::theme_minimal(base_size = 11) + ggplot2::theme(legend.position = "bottom")
ggplot2::ggsave(file.path(out_dir, "ve_comparison.png"), plot, width = 12, height = 6, dpi = 150)

e <- combine("expected")
e$scenario <- label_scenario(e$scenario)
e$status <- factor(e$vax_status, levels = 0:1, labels = c("Unvaccinated", "Vaccinated"))
plot <- ggplot2::ggplot(e, ggplot2::aes(day, colour = model, fill = model)) +
  ggplot2::geom_ribbon(ggplot2::aes(ymin = lower, ymax = upper), alpha = 0.12, colour = NA) +
  ggplot2::geom_line(ggplot2::aes(y = mean), linewidth = 0.65) +
  ggplot2::geom_point(data = e[e$model == "constant", ], ggplot2::aes(y = observed),
                      colour = "black", size = 0.6, alpha = 0.6) +
  ggplot2::facet_grid(status ~ scenario, scales = "free_y") +
  ggplot2::scale_colour_manual(values = colours, labels = labels) +
  ggplot2::scale_fill_manual(values = colours, labels = labels) +
  ggplot2::labs(title = "Observed and fitted cases: constant versus weekly transmission",
                 subtitle = "Points: observed. Curves: posterior mean expected counts. Bands: 90% intervals for expected counts.",
                 x = "Study day", y = "Cases per day", colour = NULL, fill = NULL,
                 caption = "In-sample comparison. Expected-count intervals are not predictive intervals for observations.") +
  ggplot2::theme_minimal(base_size = 11) + ggplot2::theme(legend.position = "bottom")
ggplot2::ggsave(file.path(out_dir, "case_comparison.png"), plot, width = 12, height = 8, dpi = 150)

daily_calendar <- dplyr::bind_rows(lapply(seq_len(nrow(calendar)), function(i) {
  a <- calendar[rep(i, calendar$end_day[i] - calendar$start_day[i] + 1L), ]
  a$day <- seq.int(calendar$start_day[i], calendar$end_day[i])
  a
}))
daily_calendar$scenario <- label_scenario(daily_calendar$scenario)
plot <- ggplot2::ggplot(daily_calendar, ggplot2::aes(day)) +
  ggplot2::geom_ribbon(ggplot2::aes(ymin = exp(lower), ymax = exp(upper)), fill = colours["calendar"], alpha = 0.2) +
  ggplot2::geom_step(ggplot2::aes(y = exp(median)), colour = colours["calendar"], linewidth = 0.8) +
  ggplot2::geom_line(ggplot2::aes(y = exp(constant_log_beta_median)), colour = colours["constant"], linetype = "dashed") +
  ggplot2::facet_wrap(~ scenario) +
  ggplot2::labs(title = "Calendar-time scaling of the force-of-infection offset",
                 subtitle = "Blue: weekly posterior median and 90% interval. Brown dashed: constant-transmission median.",
                 x = "Study day", y = "Transmission scaling", caption = "This is the fitted scaling of the FoI offset, not HERMES's per-contact transmission probability.") +
  ggplot2::theme_minimal(base_size = 11)
ggplot2::ggsave(file.path(out_dir, "calendar_transmission.png"), plot, width = 12, height = 5, dpi = 150)

stopifnot(identical(input_hashes, tools::md5sum(input_files)))
cat("\n== Paired comparison metrics ==\n")
print(combine("metrics"), row.names = FALSE)
cat("\n== Diagnostics ==\n")
print(combine("diagnostics"), row.names = FALSE)
cat("\n== VE by time-since-vaccination band ==\n")
print(combine("bands"), row.names = FALSE)
cat("\nCompleted; inputs and baseline results are unchanged. Outputs:", out_dir, "\n")
