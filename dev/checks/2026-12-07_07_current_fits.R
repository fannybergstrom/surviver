# Lab notebook entry 13: reproduce the current seven-day-censored fits.
# Run from the package root with Rscript. Outputs default to a temporary
# folder; set SURVIVER_CHECKS_OUT to keep them in a chosen location.
# Raw chain CSVs and Stan inputs are retained, so a fit can be reopened with
# cmdstanr::as_cmdstan_fit(list.files(<scenario>/draws, "[.]csv$", full.names = TRUE)).
# To refresh summaries without sampling again, set SURVIVER_REUSE_FITS=1
# and SURVIVER_CHECKS_OUT to a completed run with unchanged inputs/settings.
# This script leaves inst/extdata/ve_fits.rds unchanged.

out_dir <- Sys.getenv("SURVIVER_CHECKS_OUT",
                      file.path(tempdir(), "surviver-current-fits-2026-12-07"))
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
out_dir <- normalizePath(out_dir)

# Keep compiled model files inside the run folder rather than the user cache.
Sys.setenv(R_USER_CACHE_DIR = file.path(out_dir, "cache"))
if (requireNamespace("devtools", quietly = TRUE)) {
  devtools::load_all(quiet = TRUE)
} else {
  # Minimal alternative when the fitting packages exist but devtools does not:
  # install this checkout into an isolated library for this run.
  local_lib <- file.path(out_dir, "library")
  dir.create(local_lib, showWarnings = FALSE)
  status <- system2(file.path(R.home("bin"), "R"), c(
    "CMD", "INSTALL", "--no-docs", "--no-html",
    shQuote(paste0("--library=", local_lib)), "."
  ))
  if (status != 0L) stop("Could not install the current checkout locally.")
  library(surviver, lib.loc = local_lib)
}

reference <- readRDS("inst/extdata/ve_fits.rds")
input_files <- c(list.files("R", pattern = "[.]R$", full.names = TRUE),
                 "inst/stan/ve_noncentered.stan",
                 "data/ve_sim_waning.rda", "data/ve_sim_no_waning.rda",
                 "data/polymod_nl.rda", "inst/extdata/ve_fits.rds")
stopifnot(all(file.exists(input_files)))
input_hashes <- tools::md5sum(input_files)
settings <- list(
  model = "noncentered", contact_matrix = "polymod_nl", theta = 0,
  duration_infection = 7, reporting_delay = 2, lag = 1, censor_window = 7,
  chains = 4, iter_warmup = 1000, iter_sampling = 1000,
  adapt_delta = 0.95, max_treedepth = 10, seed = 42
)
versions <- list(
  R = R.version.string, platform = R.version$platform,
  surviver = as.character(utils::packageVersion("surviver")),
  cmdstan = as.character(cmdstanr::cmdstan_version()),
  cmdstanr = as.character(utils::packageVersion("cmdstanr")),
  packages = vapply(c("posterior", "dplyr", "tidyr", "ggplot2", "survival"),
                    function(p) as.character(utils::packageVersion(p)), ""),
  hermes_commit = ve_sim_waning$hermes_commit
)
reuse_fits <- identical(Sys.getenv("SURVIVER_REUSE_FITS"), "1")
if (reuse_fits) {
  previous <- readRDS(file.path(out_dir, "run_manifest.rds"))
  stopifnot(identical(previous$input_hashes, input_hashes),
            identical(previous$settings, settings),
            identical(previous$versions, versions))
}
saveRDS(list(date = "2026-12-07", settings = settings, versions = versions,
             reference_versions = reference$versions, input_hashes = input_hashes),
        file.path(out_dir, "run_manifest.rds"))
writeLines(c(capture.output(str(list(settings = settings, versions = versions,
                                    reference_versions = reference$versions))),
             "", "Input MD5 checksums:", capture.output(print(input_hashes)),
             "", capture.output(sessionInfo())),
           file.path(out_dir, "run_settings.txt"))

cat("Outputs:", out_dir, "\nCmdStan:", versions$cmdstan, "\n")
results <- list()
for (nm in c("waning", "no_waning")) {
  cat("\n==", nm, "==\n")
  sim <- get(paste0("ve_sim_", nm))
  pop <- ve_population(sim)
  inc <- daily_incidence(pop)
  prev <- daily_prevalence(inc, duration_infection = 7, reporting_delay = 2)
  foi <- force_of_infection(prev, age_group_sizes(pop),
                            contact_matrix = polymod_nl, theta = 0, lag = 1)
  early <- reported_soon_after_vaccination(pop, window = 7)
  pd <- expand_person_days(counting_process(pop, censor_at_vaccination = early))
  sd <- make_stan_data(pd, foi)
  stopifnot(sum(sd$data$Y) == sum(pd$event),
            sum(sd$cells$n_persdays) == nrow(pd),
            length(early) == reference[[nm]]$settings$n_censored,
            all(is.finite(sd$data$log_Ibar)),
            sum(sd$cells$Y[sd$cells$Ibar <= 1e-9]) == 0)
  rm(pd)
  invisible(gc())

  scenario_dir <- file.path(out_dir, nm)
  draws_dir <- file.path(scenario_dir, "draws")
  dir.create(draws_dir, recursive = TRUE, showWarnings = FALSE)
  existing_csv <- list.files(draws_dir, "[.]csv$", full.names = TRUE)
  if (reuse_fits) {
    stopifnot(length(existing_csv) == settings$chains,
              identical(sd, readRDS(file.path(scenario_dir, "stan_data.rds"))))
    fit <- cmdstanr::as_cmdstan_fit(existing_csv)
    elapsed <- readRDS(file.path(scenario_dir, "fit_summary.rds"))$diagnostics$elapsed_seconds
  } else {
    if (length(existing_csv)) stop("Choose an empty output folder or use SURVIVER_REUSE_FITS=1.")
    saveRDS(sd, file.path(scenario_dir, "stan_data.rds"), compress = "xz")
    started <- Sys.time()
    fit <- fit_ve(sd, model = "noncentered", chains = 4,
                  iter_warmup = 1000, iter_sampling = 1000,
                  adapt_delta = 0.95, max_treedepth = 10, seed = 42,
                  output_dir = draws_dir, refresh = 250, show_messages = TRUE)
    elapsed <- as.numeric(difftime(Sys.time(), started, units = "secs"))
  }

  parameters <- fit$summary(c("log_beta", "sigma_gamma", "gamma1_raw",
                              "gamma_innov_raw", "VE"))
  chain_diagnostics <- fit$diagnostic_summary()
  ve <- extract_ve(fit)
  ve$truth <- true_ve(ve$days_since_vax, sim$params)
  ve$scenario <- nm
  expected <- expected_cases(fit, sd, by = c("day", "vax_status"))
  expected$scenario <- nm
  expected$residual <- expected$observed - expected$mean

  # Compare only the supported reporting period, day 8 onward. Inclusion
  # across days in one dataset is descriptive, not repeated-simulation coverage.
  assessed <- ve[ve$days_since_vax > 7, ]
  old <- reference[[nm]]$ve
  matched <- match(assessed$days_since_vax, old$days_since_vax)
  stopifnot(!anyNA(matched))
  difference <- assessed$median - old$median[matched]
  beta <- parameters[parameters$variable == "log_beta", ]
  sigma <- parameters[parameters$variable == "sigma_gamma", ]
  diagnostic_row <- data.frame(
    scenario = nm, population = nrow(pop), censored_at_vaccination = length(early),
    cells = nrow(sd$cells), person_days = sum(sd$cells$n_persdays),
    events = sum(sd$data$Y),
    vaccinated_events = sum(sd$cells$Y[sd$cells$vax_status == 1L]),
    elapsed_seconds = elapsed,
    max_rhat = max(parameters$rhat, na.rm = TRUE),
    min_ess_bulk = min(parameters$ess_bulk, na.rm = TRUE),
    min_ess_tail = min(parameters$ess_tail, na.rm = TRUE),
    divergences = sum(chain_diagnostics$num_divergent),
    max_treedepth_hits = sum(chain_diagnostics$num_max_treedepth),
    min_ebfmi = min(chain_diagnostics$ebfmi),
    log_beta_median = beta$median, sigma_gamma_median = sigma$median,
    mean_absolute_error_day8plus = mean(abs(assessed$median - assessed$truth)),
    pointwise_interval_inclusion_day8plus =
      mean(assessed$lower <= assessed$truth & assessed$truth <= assessed$upper),
    mean_bias_day90plus = mean(assessed$median[assessed$days_since_vax >= 90] -
                               assessed$truth[assessed$days_since_vax >= 90]),
    max_abs_median_difference_from_reference_day8plus = max(abs(difference)),
    rms_median_difference_from_reference_day8plus = sqrt(mean(difference^2))
  )
  print(diagnostic_row)

  assessed$band <- cut(assessed$days_since_vax,
                       c(8, 14, 30, 45, 60, 90, 120, Inf), right = FALSE,
                       labels = c("8-13", "14-29", "30-44", "45-59",
                                  "60-89", "90-119", "120+"))
  band_summary <- do.call(rbind, lapply(split(assessed, assessed$band), function(v) {
    cells <- sd$cells[sd$cells$vax_status == 1L &
                       (sd$cells$tvax_bin - 1L) %in% v$days_since_vax, ]
    data.frame(scenario = nm, band = as.character(v$band[1]), days = nrow(v),
               mean_truth = mean(v$truth), mean_daily_posterior_median = mean(v$median),
               mean_bias = mean(v$median - v$truth),
               pointwise_interval_inclusion = mean(v$lower <= v$truth & v$truth <= v$upper),
               mean_interval_width = mean(v$upper - v$lower),
               vaccinated_cases = sum(cells$Y), vaccinated_person_days = sum(cells$n_persdays))
  }))
  supported_cells <- sd$cells$vax_status == 1L & sd$cells$tvax_bin - 1L > 7L
  stopifnot(sum(band_summary$vaccinated_cases) == sum(sd$cells$Y[supported_cells]),
            sum(band_summary$vaccinated_person_days) == sum(sd$cells$n_persdays[supported_cells]))
  case_totals <- aggregate(cbind(observed, mean) ~ scenario + vax_status,
                           expected, sum)
  names(case_totals)[names(case_totals) == "mean"] <- "expected_mean"

  # Representative trace plots supplement the numerical diagnostics.
  trace_days <- c(14, 60, 120)
  trace_variables <- c("log_beta", "sigma_gamma", paste0("VE[", trace_days + 1L, "]"))
  trace_draws <- as.data.frame(posterior::as_draws_df(fit$draws(trace_variables)))
  traces <- do.call(rbind, lapply(trace_variables, function(variable) {
    data.frame(iteration = trace_draws$.iteration, chain = factor(trace_draws$.chain),
               parameter = variable, value = trace_draws[[variable]])
  }))
  trace_plot <- ggplot2::ggplot(traces, ggplot2::aes(iteration, value, colour = chain)) +
    ggplot2::geom_line(linewidth = 0.25, alpha = 0.7) +
    ggplot2::facet_wrap(~ parameter, scales = "free_y", ncol = 2) +
    ggplot2::labs(title = paste("Current model:", gsub("_", " ", nm)),
                  x = "Post-warmup iteration", y = NULL, colour = "Chain") +
    ggplot2::theme_minimal(base_size = 11)
  ggplot2::ggsave(file.path(out_dir, paste0("traces_", nm, ".png")),
                  trace_plot, width = 10, height = 7, dpi = 150)

  results[[nm]] <- list(ve = ve, expected = expected, diagnostics = diagnostic_row,
                        parameter_summary = parameters, chain_diagnostics = chain_diagnostics,
                        bands = band_summary, case_totals = case_totals,
                        settings = c(settings, list(n_censored = length(early))),
                        output_files = fit$output_files())
  saveRDS(results[[nm]], file.path(scenario_dir, "fit_summary.rds"), compress = "xz")
  rm(fit, sd, pop, inc, prev, foi, parameters, trace_draws)
  invisible(gc())
}

saveRDS(results, file.path(out_dir, "fit_summaries.rds"), compress = "xz")
for (what in c("diagnostics", "bands", "case_totals", "ve", "expected")) {
  table <- do.call(rbind, lapply(results, `[[`, what))
  utils::write.csv(table, file.path(out_dir, paste0(what, ".csv")), row.names = FALSE)
}
ve_all <- do.call(rbind, lapply(results, `[[`, "ve"))
ve_all <- ve_all[ve_all$days_since_vax > 7, ]
ve_all$scenario <- factor(ve_all$scenario, levels = c("waning", "no_waning"),
                           labels = c("Waning", "No waning"))
ve_plot <- ggplot2::ggplot(ve_all, ggplot2::aes(days_since_vax)) +
  ggplot2::geom_ribbon(ggplot2::aes(ymin = lower, ymax = upper),
                       fill = "steelblue", alpha = 0.25) +
  ggplot2::geom_line(ggplot2::aes(y = median), colour = "steelblue", linewidth = 0.8) +
  ggplot2::geom_line(ggplot2::aes(y = truth), colour = "firebrick",
                     linetype = "dashed", linewidth = 0.8) +
  ggplot2::geom_hline(yintercept = 0, colour = "grey65") +
  ggplot2::facet_wrap(~ scenario) +
  ggplot2::scale_y_continuous(labels = scales::percent) +
  ggplot2::labs(x = "Days since vaccination (at report)", y = "Vaccine effectiveness",
                 title = "Current model reproduced with seven-day censoring",
                 subtitle = "Blue: posterior median and 90% credible interval. Red dashed: truth at infection.",
                 caption = "Days 1–7 excluded. The model does not yet account for infection-to-reporting delays.") +
  ggplot2::theme_minimal(base_size = 11)
ggplot2::ggsave(file.path(out_dir, "ve_vs_truth.png"), ve_plot, width = 11, height = 5, dpi = 150)

expected_all <- do.call(rbind, lapply(results, `[[`, "expected"))
expected_all$scenario <- factor(expected_all$scenario, levels = c("waning", "no_waning"),
                                 labels = c("Waning", "No waning"))
expected_all$status <- factor(expected_all$vax_status, levels = c(0, 1),
                               labels = c("Unvaccinated", "Vaccinated"))
case_plot <- ggplot2::ggplot(expected_all, ggplot2::aes(day)) +
  ggplot2::geom_ribbon(ggplot2::aes(ymin = lower, ymax = upper),
                       fill = "steelblue", alpha = 0.25) +
  ggplot2::geom_line(ggplot2::aes(y = mean), colour = "steelblue", linewidth = 0.7) +
  ggplot2::geom_point(ggplot2::aes(y = observed), size = 0.7, alpha = 0.65) +
  ggplot2::facet_grid(status ~ scenario, scales = "free_y") +
  ggplot2::labs(x = "Study day", y = "Cases per day", title = "Observed and fitted daily cases",
                 subtitle = "Points: observed. Blue: posterior mean and 90% interval for the expected count.",
                 caption = "The band describes uncertainty in the expected count; it is not a predictive interval for observations.") +
  ggplot2::theme_minimal(base_size = 11)
ggplot2::ggsave(file.path(out_dir, "observed_vs_expected.png"), case_plot,
                width = 11, height = 7, dpi = 150)

stopifnot(identical(input_hashes, tools::md5sum(input_files)))
cat("\n== Final diagnostics ==\n")
print(do.call(rbind, lapply(results, `[[`, "diagnostics")), row.names = FALSE)
cat("\n== VE summaries (unweighted means over days) ==\n")
print(do.call(rbind, lapply(results, `[[`, "bands")), row.names = FALSE)
cat("\n== Observed and expected case totals ==\n")
print(do.call(rbind, lapply(results, `[[`, "case_totals")), row.names = FALSE)
cat("\nCompleted. Inputs and Kylie's saved reference are unchanged. Outputs:", out_dir, "\n")
