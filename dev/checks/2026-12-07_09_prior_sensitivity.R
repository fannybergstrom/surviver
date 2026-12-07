# Lab notebook entry 15 / MF-03: prior and daily/weekly sensitivity.
# Run from the package root. SURVIVER_CHECKS_OUT retains all run files.
# SURVIVER_STAGE: all (default), fit, report, or functions (definitions only).
# SURVIVER_SCENARIO can select waning or no_waning for independent workers.
# SURVIVER_REUSE_FITS=1 resumes completed chains with matching scientific
# inputs, design and sampler plan. Reporting-code changes have a separate hash.

sensitivity_design <- function() {
  ids <- c("weekly_reference", "initial_zero", "ve_tighter", "ve_wider",
            "calendar_tighter", "calendar_wider", "daily_matched", "daily_unscaled")
  data.frame(
    id = ids,
    label = c("Weekly reference", "Initial log-HR mean 0", "VE scale 0.25", "VE scale 1",
               "Calendar scale 0.25", "Calendar scale 1", "Daily, matched increments", "Daily, unscaled prior"),
    family = c("reference", "initial", "ve", "ve", "calendar", "calendar", "resolution", "resolution"),
    calendar_bin_width = c(rep(7L, 6), 1L, 1L),
    gamma_initial_mean = c(-1, 0, rep(-1, 6)),
    gamma_initial_sd = 1,
    sigma_gamma_prior_scale = c(0.5, 0.5, 0.25, 1, rep(0.5, 4)),
    sigma_beta_prior_scale = c(rep(0.5, 4), 0.25, 1, 0.5 / sqrt(7), 0.5),
    stringsAsFactors = FALSE
  )
}

sensitivity_prior_names <- c("gamma_initial_mean", "gamma_initial_sd",
                             "sigma_gamma_prior_scale", "sigma_beta_prior_scale")

atomic_save <- function(object, path) {
  temporary <- paste0(path, ".tmp")
  saveRDS(object, temporary, compress = "xz")
  if (!file.rename(temporary, path)) stop("Could not save ", path)
}

# Equivalent grouped expectations to expected_cases(), using grouped sums
# instead of a dense cells-by-groups indicator multiplication.
sensitivity_expected_cases <- function(fit, stan_data) {
  cells <- stan_data$cells
  mu <- exp(unclass(posterior::as_draws_matrix(fit$draws("log_mu"))))
  stopifnot(ncol(mu) == nrow(cells), all(is.finite(mu)))
  group <- interaction(cells[c("day", "vax_status")], drop = TRUE, lex.order = TRUE)
  grouped <- t(rowsum(t(mu), group, reorder = TRUE))
  first <- !duplicated(group)
  keys <- cells[first, c("day", "vax_status"), drop = FALSE]
  keys <- keys[order(group[first]), , drop = FALSE]
  out <- as.data.frame(keys)
  out$observed <- as.vector(tapply(cells$Y, group, sum))
  out$mean <- colMeans(grouped)
  out$lower <- apply(grouped, 2, stats::quantile, probs = 0.05, names = FALSE)
  out$upper <- apply(grouped, 2, stats::quantile, probs = 0.95, names = FALSE)
  stopifnot(sum(out$observed) == sum(cells$Y),
            abs(sum(out$mean) - mean(rowSums(mu))) < 1e-8)
  out
}

sensitivity_metrics <- function(ve, expected) {
  v <- ve[ve$days_since_vax > 7, ]
  late <- v$days_since_vax >= 90
  y <- expected$observed
  mu <- expected$mean
  terms <- mu - y
  positive <- y > 0
  terms[positive] <- terms[positive] + y[positive] * log(y[positive] / mu[positive])
  data.frame(
    mean_absolute_error_day8plus = mean(abs(v$median - v$truth)),
    mean_bias_day90plus = mean(v$median[late] - v$truth[late]),
    mean_absolute_error_day90plus = mean(abs(v$median[late] - v$truth[late])),
    mean_interval_width_day8plus = mean(v$upper - v$lower),
    pointwise_interval_inclusion_day8plus = mean(v$lower <= v$truth & v$truth <= v$upper),
    median_mcse_of_daily_medians = stats::median(v$mcse_median),
    max_mcse_of_daily_medians = max(v$mcse_median),
    daily_group_poisson_deviance = 2 * sum(terms)
  )
}

sensitivity_bands <- function(ve, cells) {
  v <- ve[ve$days_since_vax > 7, ]
  v$band <- cut(v$days_since_vax, c(8, 14, 30, 45, 60, 90, 120, Inf),
                 right = FALSE, labels = c("8-13", "14-29", "30-44", "45-59",
                                           "60-89", "90-119", "120+"))
  ans <- dplyr::bind_rows(lapply(split(v, v$band), function(z) {
    keep <- cells$vax_status == 1L & (cells$tvax_bin - 1L) %in% z$days_since_vax
    data.frame(band = as.character(z$band[1]), mean_truth = mean(z$truth),
               mean_daily_posterior_median = mean(z$median),
               mean_bias = mean(z$median - z$truth),
               mean_interval_width = mean(z$upper - z$lower),
               vaccinated_cases = sum(cells$Y[keep]),
               vaccinated_person_days = sum(cells$n_persdays[keep]))
  }))
  stopifnot(sum(ans$vaccinated_cases) == sum(cells$Y[cells$vax_status == 1L]))
  ans
}

check_sensitivity_diagnostics <- function(fit) {
  parameters <- fit$summary(c("log_beta", "sigma_gamma", "gamma1_raw", "gamma_innov_raw",
                              "beta_innov_raw", "sigma_beta", "VE", "log_beta_calendar"))
  chain <- fit$diagnostic_summary()
  diagnostic <- data.frame(
    max_rhat = max(parameters$rhat, na.rm = TRUE),
    worst_rhat_parameter = parameters$variable[which.max(parameters$rhat)],
    min_ess_bulk = min(parameters$ess_bulk, na.rm = TRUE),
    min_ess_tail = min(parameters$ess_tail, na.rm = TRUE),
    divergences = sum(chain$num_divergent),
    max_treedepth_hits = sum(chain$num_max_treedepth), min_ebfmi = min(chain$ebfmi),
    sigma_gamma_median = parameters$median[parameters$variable == "sigma_gamma"],
    sigma_beta_median = parameters$median[parameters$variable == "sigma_beta"]
  )
  diagnostic$reliable <- with(diagnostic,
    is.finite(max_rhat) && max_rhat < 1.01 && min_ess_bulk >= 400 &&
      min_ess_tail >= 400 && divergences == 0 && max_treedepth_hits == 0 && min_ebfmi >= 0.3)
  list(diagnostics = diagnostic, parameter_summary = parameters, chain_diagnostics = chain)
}

check_sensitivity_identities <- function(fit, sd) {
  beta <- unclass(posterior::as_draws_matrix(fit$draws(c("log_beta", "calendar_effect", "log_beta_calendar"))))
  effect <- beta[, paste0("calendar_effect[", seq_len(sd$data$T_calendar), "]"), drop = FALSE]
  log_beta <- beta[, paste0("log_beta_calendar[", seq_len(sd$data$T_calendar), "]"), drop = FALSE]
  centering <- max(abs(rowSums(effect)))
  reconstruct_beta <- max(abs(log_beta - beta[, "log_beta"] - effect))
  probe <- unique(as.integer(round(seq(1, sd$data$N, length.out = 6))))
  vars <- c(paste0("log_mu[", probe, "]"), paste0("gamma[", unique(sd$data$tvax_bin[probe]), "]"))
  draws <- unclass(posterior::as_draws_matrix(fit$draws(vars)))
  reconstruct_mu <- max(vapply(probe, function(i) {
    predicted <- log_beta[, sd$data$calendar_bin[i]] + sd$data$log_Ibar[i] +
      sd$data$log_persdays[i] + draws[, paste0("gamma[", sd$data$tvax_bin[i], "]")] * sd$data$vax[i]
    max(abs(predicted - draws[, paste0("log_mu[", i, "]")]))
  }, numeric(1)))
  stopifnot(centering < 1e-5, reconstruct_beta < 1e-5, reconstruct_mu < 1e-5)
  data.frame(max_centering_error = centering, max_beta_reconstruction_error = reconstruct_beta,
              max_log_mu_reconstruction_error = reconstruct_mu)
}

fit_sensitivity_grid <- function(root, scenarios, reuse = FALSE) {
  design <- sensitivity_design()
  # Retry only if numerical checks fail; posterior model/data remain fixed.
  plan <- data.frame(attempt = 1:3, adapt_delta = c(0.995, 0.999, 0.999),
                      max_treedepth = c(12L, 13L, 14L),
                      iter_warmup = c(1000L, 2000L, 2000L),
                      iter_sampling = c(1000L, 1000L, 2000L))
  inputs <- c("DESCRIPTION", list.files("R", "[.]R$", full.names = TRUE),
               "inst/stan/ve_calendar.stan", list.files("data", "[.]rda$", full.names = TRUE),
               "dev/checks/results/2026-12-07_08_calendar/comparison.rds",
               file.path("dev/checks/results/2026-12-07_08_calendar",
                           paste0("baseline_", c("waning", "no_waning"), "_stan_data.rds")))
  hashes <- tools::md5sum(inputs)
  stopifnot(!anyNA(hashes))
  for (scenario in scenarios) {
    scenario_dir <- file.path(root, scenario)
    dir.create(scenario_dir, recursive = TRUE, showWarnings = FALSE)
    local_lib <- file.path(scenario_dir, "library")
    dir.create(local_lib, showWarnings = FALSE)
    .libPaths(c(local_lib, .libPaths()))
    status <- system2(file.path(R.home("bin"), "R"), c(
      "CMD", "INSTALL", "--no-docs", "--no-html", shQuote(paste0("--library=", local_lib)), "."))
    if (status != 0L) stop("Could not install the current checkout locally.")
    # For sequential scenarios, use the already loaded identical checkout.
    if (!"surviver" %in% loadedNamespaces()) library(surviver, lib.loc = local_lib)
    Sys.setenv(R_USER_CACHE_DIR = file.path(scenario_dir, "cache"))
    versions <- list(R = R.version.string, platform = R.version$platform,
                      cmdstan = as.character(cmdstanr::cmdstan_version()),
                      packages = vapply(c("cmdstanr", "posterior", "dplyr", "survival", "ggplot2"),
                                        function(p) as.character(utils::packageVersion(p)), ""))
    manifest <- list(scenario = scenario, input_hashes = hashes, design = design,
                      sampling_plan = plan, chains = 4L, seed = 42L, versions = versions)
    manifest_file <- file.path(scenario_dir, "manifest.rds")
    if (file.exists(manifest_file)) {
      if (!reuse) stop("Existing run: choose an empty output folder or SURVIVER_REUSE_FITS=1.")
      old_manifest <- readRDS(manifest_file)
      stopifnot(identical(old_manifest[names(manifest)], manifest))
    }
    manifest$analysis_script_hash <- tools::md5sum("dev/checks/2026-12-07_09_prior_sensitivity.R")
    atomic_save(manifest, manifest_file)
    writeLines(c(capture.output(str(manifest)), "", capture.output(sessionInfo())),
                 file.path(scenario_dir, "run_settings.txt"))

    sim <- get(paste0("ve_sim_", scenario))
    pop <- ve_population(sim)
    prev <- daily_prevalence(daily_incidence(pop), duration_infection = 7, reporting_delay = 2)
    foi <- force_of_infection(prev, age_group_sizes(pop), contact_matrix = polymod_nl, theta = 0, lag = 1)
    early <- reported_soon_after_vaccination(pop, window = 7)
    pd <- expand_person_days(counting_process(pop, censor_at_vaccination = early))
    old_sd <- readRDS(file.path("dev/checks/results/2026-12-07_08_calendar",
                                paste0("baseline_", scenario, "_stan_data.rds")))
    prepared <- list(weekly = make_stan_data(pd, foi, calendar_bin_width = 7L),
                     daily = make_stan_data(pd, foi, calendar_bin_width = 1L))
    for (sd in prepared) {
      stopifnot(identical(sd$data[names(old_sd$data)], old_sd$data),
                identical(sd$cells[, names(old_sd$cells)], old_sd$cells))
    }
    rm(pd)
    invisible(gc())
    scenario_results <- list()
    for (j in seq_len(nrow(design))) {
      config <- design[j, ]
      cat("\n==", scenario, j, "/", nrow(design), config$id, "==\n")
      sd <- prepared[[if (config$calendar_bin_width == 7L) "weekly" else "daily"]]
      priors <- as.list(config[sensitivity_prior_names])
      sd$data[names(priors)] <- priors
      variant_dir <- file.path(scenario_dir, config$id)
      dir.create(variant_dir, showWarnings = FALSE)
      data_file <- file.path(variant_dir, "stan_data.rds")
      if (file.exists(data_file)) stopifnot(identical(sd, readRDS(data_file)))
      else atomic_save(sd, data_file)
      attempts <- list()
      for (attempt in plan$attempt) {
        control <- plan[attempt, ]
        attempt_dir <- file.path(variant_dir, paste0("attempt_", attempt))
        dir.create(attempt_dir, showWarnings = FALSE)
        existing <- list.files(attempt_dir, "[.]csv$", full.names = TRUE)
        if (length(existing)) {
          stopifnot(reuse, length(existing) == 4L)
          fit <- cmdstanr::as_cmdstan_fit(existing)
          timing <- readRDS(file.path(attempt_dir, "timing.rds"))
        } else {
          started <- Sys.time()
          fit <- fit_ve(sd, model = "calendar", priors = priors, chains = 4,
                          iter_warmup = control$iter_warmup, iter_sampling = control$iter_sampling,
                          adapt_delta = control$adapt_delta, max_treedepth = control$max_treedepth,
                          seed = 42, output_dir = attempt_dir, refresh = 500)
          timing <- as.numeric(difftime(Sys.time(), started, units = "secs"))
          atomic_save(timing, file.path(attempt_dir, "timing.rds"))
        }
        stopifnot(identical(as.integer(dim(fit$draws("log_beta"))[1:2]),
                            c(control$iter_sampling, 4L)))
        qc <- check_sensitivity_diagnostics(fit)
        diagnostic <- cbind(control, elapsed_seconds = timing, qc$diagnostics)
        attempts[[attempt]] <- diagnostic
        atomic_save(qc, file.path(attempt_dir, "diagnostics.rds"))
        print(diagnostic)
        if (diagnostic$reliable || attempt == max(plan$attempt)) break
        cat("Numerical check failed; retaining this attempt and tightening controls.\n")
        rm(fit)
        invisible(gc())
      }
      identity <- check_sensitivity_identities(fit, sd)
      ve <- extract_ve(fit)
      ve$truth <- true_ve(ve$days_since_vax, sim$params)
      mcse <- fit$summary("VE", mcse_median = function(x) {
        as.numeric(posterior::mcse_quantile(x, probs = 0.5))
      })
      ve$mcse_median <- mcse$mcse_median[match(paste0("VE[", ve$days_since_vax + 1L, "]"), mcse$variable)]
      stopifnot(all(is.finite(ve$mcse_median)))
      expected <- sensitivity_expected_cases(fit, sd)
      bands <- sensitivity_bands(ve, sd$cells)
      cal <- fit$summary("log_beta_calendar", median = stats::median,
                         q5 = function(x) stats::quantile(x, 0.05, names = FALSE),
                         q95 = function(x) stats::quantile(x, 0.95, names = FALSE))
      calendar <- data.frame(bin = seq_len(sd$data$T_calendar),
                              start_day = (seq_len(sd$data$T_calendar) - 1L) * config$calendar_bin_width + 1L,
                              end_day = pmin(seq_len(sd$data$T_calendar) * config$calendar_bin_width, sim$study_end),
                              median = cal$median, lower = cal$q5, upper = cal$q95)
      worst <- diagnostic$worst_rhat_parameter
      draws <- as.data.frame(posterior::as_draws_df(fit$draws(worst)))
      trace <- data.frame(iteration = draws$.iteration, chain = factor(draws$.chain),
                            parameter = worst, value = draws[[worst]])
      result <- list(config = config, priors = priors, diagnostics = cbind(diagnostic, identity),
                       attempts = dplyr::bind_rows(attempts), parameter_summary = qc$parameter_summary,
                       chain_diagnostics = qc$chain_diagnostics, ve = ve, bands = bands,
                       expected = expected, calendar = calendar,
                       metrics = sensitivity_metrics(ve, expected), worst_trace = trace,
                       output_files = fit$output_files(), censored = length(early),
                       cases = sum(sd$data$Y), vaccinated_cases = sum(sd$cells$Y[sd$cells$vax_status == 1L]))
      atomic_save(result, file.path(variant_dir, "fit_summary.rds"))
      scenario_results[[config$id]] <- result
      atomic_save(scenario_results, file.path(scenario_dir, "sensitivity.rds"))
      print(result$metrics)
      cat("Completed", scenario, config$id, "; reliable =", diagnostic$reliable, "\n")
      rm(fit, result, qc, draws, trace)
      invisible(gc())
    }
    stopifnot(identical(hashes, tools::md5sum(inputs)))
    cat("\nCompleted all sensitivity fits for", scenario, "\n")
  }
}

report_sensitivity_grid <- function(root) {
  design <- sensitivity_design()
  results <- setNames(lapply(c("waning", "no_waning"), function(s) {
    readRDS(file.path(root, s, "sensitivity.rds"))
  }), c("waning", "no_waning"))
  stopifnot(all(vapply(results, function(z) identical(names(z), design$id), logical(1))))
  combine <- function(component) {
    dplyr::bind_rows(lapply(names(results), function(scenario) {
      dplyr::bind_rows(lapply(names(results[[scenario]]), function(id) {
        a <- results[[scenario]][[id]][[component]]
        a$scenario <- scenario
        a$id <- id
        a
      }))
    }))
  }
  dir.create(file.path(root, "report"), showWarnings = FALSE)
  report_dir <- file.path(root, "report")
  utils::write.csv(design, file.path(report_dir, "design.csv"), row.names = FALSE)
  for (component in c("diagnostics", "attempts", "metrics", "ve", "bands", "expected", "calendar")) {
    utils::write.csv(combine(component), file.path(report_dir, paste0(component, ".csv")), row.names = FALSE)
  }
  changes <- dplyr::bind_rows(lapply(names(results), function(scenario) {
    ref <- results[[scenario]]$weekly_reference$ve
    dplyr::bind_rows(lapply(names(results[[scenario]]), function(id) {
      v <- results[[scenario]][[id]]$ve
      stopifnot(identical(v$days_since_vax, ref$days_since_vax))
      assessed <- v$days_since_vax > 7
      late <- v$days_since_vax >= 90
      change <- v$median - ref$median
      data.frame(scenario = scenario, id = id,
                   max_abs_daily_median_change_day8plus = max(abs(change[assessed])),
                   rms_daily_median_change_day8plus = sqrt(mean(change[assessed]^2)),
                   mean_daily_median_change_day8plus = mean(change[assessed]),
                   mean_daily_median_change_day90plus = mean(change[late]),
                   median_combined_mcse = stats::median(sqrt(v$mcse_median[assessed]^2 + ref$mcse_median[assessed]^2)))
    }))
  }))
  utils::write.csv(changes, file.path(report_dir, "changes_from_weekly.csv"), row.names = FALSE)
  old <- readRDS("dev/checks/results/2026-12-07_08_calendar/comparison.rds")
  mf02 <- dplyr::bind_rows(lapply(names(results), function(scenario) {
    old_ve <- old[[scenario]]$calendar$ve
    v <- results[[scenario]]$weekly_reference$ve
    keep <- v$days_since_vax > 7
    data.frame(scenario = scenario,
                 max_abs_daily_change_from_mf02 = max(abs(v$median[keep] - old_ve$median[keep])),
                 rms_daily_change_from_mf02 = sqrt(mean((v$median[keep] - old_ve$median[keep])^2)),
                 mean_late_change_from_mf02 = mean((v$median - old_ve$median)[v$days_since_vax >= 90]))
  }))
  utils::write.csv(mf02, file.path(report_dir, "weekly_refit_vs_mf02.csv"), row.names = FALSE)
  atomic_save(results, file.path(report_dir, "sensitivity_results.rds"))
  ve <- combine("ve")
  ve <- ve[ve$days_since_vax > 7, ]
  ve$scenario <- factor(ve$scenario, levels = c("waning", "no_waning"), labels = c("Waning", "No waning"))
  resolution <- ve[ve$id %in% c("weekly_reference", "daily_matched", "daily_unscaled"), ]
  resolution$id <- factor(resolution$id, levels = c("weekly_reference", "daily_matched", "daily_unscaled"))
  truth <- resolution[resolution$id == "weekly_reference", ]
  colours <- c(weekly_reference = "#0072B2", daily_matched = "#D55E00", daily_unscaled = "#009E73")
  plot <- ggplot2::ggplot(resolution, ggplot2::aes(days_since_vax, colour = id, fill = id)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = lower, ymax = upper), alpha = 0.1, colour = NA) +
    ggplot2::geom_line(ggplot2::aes(y = median), linewidth = 0.8) +
    ggplot2::geom_line(data = truth, ggplot2::aes(y = truth), colour = "black", linetype = "dashed") +
    ggplot2::geom_hline(yintercept = 0, colour = "grey65") +
    ggplot2::facet_wrap(~ scenario) +
    ggplot2::scale_colour_manual(values = colours, labels = design$label[match(names(colours), design$id)]) +
    ggplot2::scale_fill_manual(values = colours, labels = design$label[match(names(colours), design$id)]) +
    ggplot2::scale_y_continuous(labels = scales::percent) +
    ggplot2::labs(title = "Daily versus weekly calendar effects",
                   subtitle = "Posterior medians and 90% credible intervals. Black dashed: true VE at infection.",
                   x = "Days since vaccination (at report)", y = "Vaccine effectiveness", colour = NULL, fill = NULL,
                   caption = "Matched daily prior scale = weekly scale / sqrt(7). Days 1–7 excluded; reporting delays remain unmodelled.") +
    ggplot2::theme_minimal(base_size = 11) + ggplot2::theme(legend.position = "bottom")
  ggplot2::ggsave(file.path(report_dir, "calendar_resolution.png"), plot, width = 12, height = 6, dpi = 150)

  families <- list("Initial log-HR prior" = c("weekly_reference", "initial_zero"),
                    "VE smoothing prior" = c("weekly_reference", "ve_tighter", "ve_wider"),
                    "Calendar smoothing prior" = c("weekly_reference", "calendar_tighter", "calendar_wider"))
  prior_ve <- dplyr::bind_rows(lapply(names(families), function(family) {
    a <- ve[ve$id %in% families[[family]], ]
    a$family <- family
    a$setting <- ifelse(a$id == "weekly_reference", "Reference", ifelse(a$id %in% c("ve_tighter", "calendar_tighter"), "Half scale",
                       ifelse(a$id %in% c("ve_wider", "calendar_wider"), "Double scale", "Initial mean 0")))
    a
  }))
  prior_ve$family <- factor(prior_ve$family, levels = names(families))
  ref <- prior_ve[prior_ve$id == "weekly_reference", ]
  plot <- ggplot2::ggplot(prior_ve, ggplot2::aes(days_since_vax)) +
    ggplot2::geom_ribbon(data = ref, ggplot2::aes(ymin = lower, ymax = upper), fill = "grey75", alpha = 0.35) +
    ggplot2::geom_line(ggplot2::aes(y = median, colour = setting), linewidth = 0.65) +
    ggplot2::geom_line(data = ref, ggplot2::aes(y = truth), colour = "black", linetype = "dashed") +
    ggplot2::facet_grid(family ~ scenario) +
    ggplot2::scale_colour_manual(values = c(Reference = "#0072B2", "Half scale" = "#D55E00", "Double scale" = "#009E73", "Initial mean 0" = "#CC79A7")) +
    ggplot2::scale_y_continuous(labels = scales::percent) +
    ggplot2::labs(title = "One-at-a-time prior sensitivity (weekly effects)",
                   subtitle = "Lines: VE medians. Grey: reference 90% credible interval. Black dashed: true VE.",
                   x = "Days since vaccination (at report)", y = "Vaccine effectiveness", colour = NULL,
                   caption = "Each alternative changes one prior setting. Days 1–7 excluded.") +
    ggplot2::theme_minimal(base_size = 11) + ggplot2::theme(legend.position = "bottom")
  ggplot2::ggsave(file.path(report_dir, "prior_sensitivity.png"), plot, width = 12, height = 11, dpi = 150)

  bands <- combine("bands")
  ref_bands <- bands[bands$id == "weekly_reference", c("scenario", "band", "mean_daily_posterior_median")]
  names(ref_bands)[3] <- "reference_median_mean"
  band_changes <- merge(bands, ref_bands, by = c("scenario", "band"), sort = FALSE)
  band_changes$change_percentage_points <- 100 * (band_changes$mean_daily_posterior_median - band_changes$reference_median_mean)
  utils::write.csv(band_changes, file.path(report_dir, "band_changes_from_weekly.csv"), row.names = FALSE)
  selected <- band_changes[band_changes$id != "weekly_reference" & band_changes$band %in% c("8-13", "14-29", "60-89", "90-119", "120+"), ]
  selected$band <- factor(selected$band, levels = c("8-13", "14-29", "60-89", "90-119", "120+"))
  selected$label <- factor(design$label[match(selected$id, design$id)], levels = rev(design$label[-1]))
  selected$scenario <- factor(selected$scenario, levels = c("waning", "no_waning"), labels = c("Waning", "No waning"))
  plot <- ggplot2::ggplot(selected, ggplot2::aes(change_percentage_points, label)) +
    ggplot2::geom_vline(xintercept = 0, colour = "grey65") +
    ggplot2::geom_point(colour = "#0072B2", size = 1.8) +
    ggplot2::facet_grid(scenario ~ band) +
    ggplot2::labs(title = "Change in VE estimates relative to the weekly reference",
                   subtitle = "Differences between averages of daily posterior medians, by time-since-vaccination range.",
                   x = "Change in percentage points", y = NULL,
                   caption = "Points are descriptive sensitivity differences, not posterior contrasts. Small changes can include Monte Carlo error.") +
    ggplot2::theme_minimal(base_size = 10)
  ggplot2::ggsave(file.path(report_dir, "band_sensitivity.png"), plot, width = 14, height = 7, dpi = 150)

  traces <- combine("worst_trace")
  for (scenario in names(results)) {
    a <- traces[traces$scenario == scenario, ]
    a$panel <- factor(paste(design$label[match(a$id, design$id)], a$parameter, sep = "\n"),
                       levels = unique(paste(design$label[match(a$id, design$id)], a$parameter, sep = "\n")))
    plot <- ggplot2::ggplot(a, ggplot2::aes(iteration, value, colour = chain)) +
      ggplot2::geom_line(linewidth = 0.2, alpha = 0.65) +
      ggplot2::facet_wrap(~ panel, scales = "free_y", ncol = 2) +
      ggplot2::labs(title = paste("Sensitivity diagnostic traces:", gsub("_", " ", scenario)),
                     subtitle = "Parameter with the highest R-hat in each selected fit.",
                     x = "Post-warmup iteration", y = NULL, colour = "Chain") +
      ggplot2::theme_minimal(base_size = 10) + ggplot2::theme(legend.position = "bottom")
    ggplot2::ggsave(file.path(report_dir, paste0("traces_", scenario, ".png")), plot,
                     width = 12, height = 12, dpi = 150)
  }
  cat("\n== Sensitivity diagnostics ==\n")
  print(combine("diagnostics"), row.names = FALSE)
  cat("\n== Sensitivity metrics ==\n")
  print(combine("metrics"), row.names = FALSE)
  cat("\n== Changes from weekly reference ==\n")
  print(changes, row.names = FALSE)
  cat("\nReport complete:", report_dir, "\n")
}

sensitivity_root <- Sys.getenv("SURVIVER_CHECKS_OUT",
                               file.path(tempdir(), "surviver-prior-sensitivity-2026-12-07"))
sensitivity_stage <- Sys.getenv("SURVIVER_STAGE", "all")
stopifnot(sensitivity_stage %in% c("all", "fit", "report", "functions"))
if (sensitivity_stage != "functions") {
  dir.create(sensitivity_root, recursive = TRUE, showWarnings = FALSE)
  sensitivity_root <- normalizePath(sensitivity_root)
}
if (sensitivity_stage %in% c("fit", "all")) {
  sensitivity_scenarios <- strsplit(Sys.getenv("SURVIVER_SCENARIO", "waning,no_waning"), ",", fixed = TRUE)[[1]]
  stopifnot(all(sensitivity_scenarios %in% c("waning", "no_waning")))
  fit_sensitivity_grid(sensitivity_root, sensitivity_scenarios,
                        reuse = identical(Sys.getenv("SURVIVER_REUSE_FITS"), "1"))
}
if (sensitivity_stage %in% c("report", "all")) report_sensitivity_grid(sensitivity_root)
