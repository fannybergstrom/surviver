# Rebuild MF-06 figures and a compact report from the simulation CSVs.
out <- Sys.getenv("SURVIVER_CHECKS_OUT", file.path(tempdir(), "surviver-mf06"))
read <- function(nm) read.csv(file.path(out, paste0(nm, ".csv")))
s <- read("summary"); e <- read("estimates"); d <- read("diagnostics")
c <- read("contrasts"); r <- read("rounds")
n_seeds <- length(unique(e$seed))
bands <- c("8-13", "14-29", "30-44", "45-59", "60-89", "90-119", "120+")
colours <- c(no_FoI = "#444444", HERMES = "#0072B2", POLYMOD = "#D55E00")
model_labels <- c(no_FoI = "No FoI", HERMES = "HERMES FoI", POLYMOD = "POLYMOD FoI")
facet_labels <- ggplot2::labeller(
  scenario = c(waning = "Waning VE", no_waning = "No waning"),
  policy = c(random = "Random vaccination", oldest_first = "Oldest first"))
save_plot <- function(name, p, width = 10, height = 7) {
  ggplot2::ggsave(file.path(out, paste0(name, ".png")), p, width = width, height = height, dpi = 160)
}
s$band <- factor(s$band, bands); c$band <- factor(c$band, bands)
theme <- ggplot2::theme_minimal(base_size = 11) +
  ggplot2::theme(legend.position = "bottom", panel.grid.minor = ggplot2::element_blank())
p <- ggplot2::ggplot(s, ggplot2::aes(band, 100*bias, colour = model, group = model)) +
  ggplot2::geom_hline(yintercept = 0, colour = "grey65") +
  ggplot2::geom_errorbar(ggplot2::aes(ymin = 100*(bias-1.96*bias_mcse),
    ymax = 100*(bias+1.96*bias_mcse)), width = .12,
    position = ggplot2::position_dodge(width = .5)) +
  ggplot2::geom_point(position = ggplot2::position_dodge(width = .5), size = 1.8) +
  ggplot2::facet_grid(scenario ~ policy, labeller = facet_labels) +
  ggplot2::scale_colour_manual(values = colours, labels = model_labels) +
  ggplot2::labs(x = "Days since vaccination", y = "Mean VE error (percentage points)", colour = NULL,
    title = paste0("MF-06: estimation error across ", n_seeds, " simulation seeds"),
    subtitle = "All models adjust for calendar day and five age groups",
    caption = "Bars: approximate 95% Monte Carlo intervals for mean error. Zero-event bands excluded; counts in CSVs.\nReference: person-day-weighted true VE; reporting delay and band averaging also contribute to error.") + theme
save_plot("bias", p)

p <- ggplot2::ggplot(c, ggplot2::aes(band, median_width_ratio, colour = model, group = model)) +
  ggplot2::geom_hline(yintercept = 1, colour = "grey60", linetype = "dashed") +
  ggplot2::geom_point(size = 2) + ggplot2::geom_line() +
  ggplot2::facet_grid(scenario ~ policy, labeller = facet_labels) +
  ggplot2::scale_colour_manual(values = colours, labels = model_labels) +
  ggplot2::labs(x = "Days since vaccination", y = "Median paired 90% interval-width ratio", colour = NULL,
    title = "MF-06: FoI precision compared with no FoI",
    subtitle = "Ratio below 1 means narrower intervals; compare coverage before interpreting this as improvement",
    caption = "Ratios use common estimable seeds for each band. These are Poisson Wald intervals, conditional on the FoI offset.") + theme
save_plot("precision", p)

p <- ggplot2::ggplot(s, ggplot2::aes(band, coverage90, colour = model, group = model)) +
  ggplot2::geom_hline(yintercept = .9, colour = "grey60", linetype = "dashed") +
  ggplot2::geom_point(position = ggplot2::position_dodge(width = .5), size = 2) +
  ggplot2::facet_grid(scenario ~ policy, labeller = facet_labels) +
  ggplot2::scale_colour_manual(values = colours, labels = model_labels) +
  ggplot2::scale_y_continuous(limits = c(0, 1), labels = scales::label_percent()) +
  ggplot2::labs(x = "Days since vaccination", y = "Coverage of 90% interval", colour = NULL,
    title = "MF-06: interval coverage across estimable seeds",
    subtitle = paste0(n_seeds, " seeds give imprecise coverage estimates; Wilson intervals and denominators are in summary.csv"),
    caption = "Coverage is against the band-average true VE. Undefined estimates from zero-event bands are reported separately.") + theme
save_plot("coverage", p)

round_summary <- r |>
  dplyr::group_by(scenario, policy, round) |>
  dplyr::summarise(mean_age = mean(mean_age), .groups = "drop")
p <- ggplot2::ggplot(round_summary, ggplot2::aes(round, mean_age, colour = policy)) +
  ggplot2::geom_line(linewidth = .8) + ggplot2::geom_point(size = 1.6) +
  ggplot2::facet_wrap(~scenario, labeller = facet_labels) +
  ggplot2::scale_colour_manual(values = c(random = "#009E73", oldest_first = "#CC79A7"),
    labels = c(random = "Random vaccination", oldest_first = "Oldest first")) +
  ggplot2::labs(x = "Vaccination round (every 10 days)", y = "Mean age of new vaccine recipients", colour = NULL,
    title = "MF-06: vaccination-policy check", subtitle = paste0("Means across ", n_seeds, " simulation seeds")) + theme
save_plot("campaign", p, height = 4)

diag_summary <- d |>
  dplyr::group_by(scenario, policy) |>
  dplyr::summarise(n = dplyr::n(), mean_cases = mean(cases),
    mean_vaccinated_cases = mean(vaccinated_cases), mean_vaccination_age = mean(mean_vaccination_age),
    min_overlap = min(overlap_fraction), mean_overlap = mean(overlap_fraction),
    mean_exposure_ratio = mean(exposure_ratio), .groups = "drop")
write.csv(diag_summary, file.path(out, "diagnostic-summary.csv"), row.names = FALSE)

# One row per seed/model summarises late error with a fixed, pre-defined target:
# the person's observed vaccinated person-time weights across the two late bands.
# Both late bands must be estimable. This avoids selecting bands by case counts.
late <- e[e$band %in% c("90-119", "120+"), ] |>
  dplyr::group_by(scenario, policy, seed, model) |>
  dplyr::summarise(valid = all(status == "ok") && dplyr::n() == 2,
    late_error = if (valid) weighted.mean(error, person_days) else NA_real_, .groups = "drop")
late_summary <- late |>
  dplyr::group_by(scenario, policy, model) |>
  dplyr::summarise(n_attempted = dplyr::n(), n_valid = sum(valid),
    bias = mean(late_error, na.rm = TRUE),
    bias_mcse = sd(late_error, na.rm = TRUE)/sqrt(n_valid),
    rmse = sqrt(mean(late_error^2, na.rm = TRUE)), .groups = "drop")
write.csv(late, file.path(out, "late-by-seed.csv"), row.names = FALSE)
write.csv(late_summary, file.path(out, "late-summary.csv"), row.names = FALSE)
late_base <- late[late$model == "no_FoI", c("scenario", "policy", "seed", "late_error", "valid")]
late_pairs <- merge(late[late$model != "no_FoI", ], late_base,
  by = c("scenario", "policy", "seed"), suffixes = c("", "_no_FoI"))
late_pairs <- late_pairs[late_pairs$valid & late_pairs$valid_no_FoI, ]
late_contrasts <- late_pairs |>
  dplyr::group_by(scenario, policy, model) |>
  dplyr::summarise(n_paired = dplyr::n(),
    mean_error_change = mean(late_error-late_error_no_FoI),
    error_change_mcse = sd(late_error-late_error_no_FoI)/sqrt(dplyr::n()),
    mean_absolute_error_change = mean(abs(late_error)-abs(late_error_no_FoI)),
    absolute_error_change_mcse = sd(abs(late_error)-abs(late_error_no_FoI))/sqrt(dplyr::n()),
    .groups = "drop")
write.csv(late_contrasts, file.path(out, "late-contrasts.csv"), row.names = FALSE)
overlap <- read("practical-overlap") |>
  dplyr::group_by(scenario, policy) |>
  dplyr::summarise(n = dplyr::n(), mean_practical_overlap = mean(practical_overlap_fraction),
    mean_time_in_over95pct_vax_strata = mean(vaccinated_time_in_over95pct_vax_strata),
    .groups = "drop")
write.csv(overlap, file.path(out, "overlap-summary.csv"), row.names = FALSE)
capture.output({
  cat("Diagnostics\n"); print(as.data.frame(diag_summary), row.names = FALSE)
  cat("\nFit/band status counts\n"); print(with(e, table(scenario, policy, status)))
  cat("\nBand summaries\n"); print(as.data.frame(s), row.names = FALSE)
  cat("\nPaired contrasts vs no FoI\n"); print(as.data.frame(c), row.names = FALSE)
  cat("\nLate summaries (both late bands required)\n"); print(as.data.frame(late_summary), row.names = FALSE)
  cat("\nLate paired contrasts\n"); print(as.data.frame(late_contrasts), row.names = FALSE)
  cat("\nPractical overlap\n"); print(as.data.frame(overlap), row.names = FALSE)
}, file = file.path(out, "report.txt"))

provenance <- readRDS(file.path(out, "provenance.rds"))
analysis_file <- "dev/checks/2026-12-07_10_targeted_vaccination.R"
stopifnot(all(vapply(provenance, function(x)
  identical(x$analysis_md5, unname(tools::md5sum(analysis_file))), logical(1))))
first <- readRDS(file.path(out, paste0(names(provenance)[1], ".rds")))
manifest <- list(
  run_date = "2026-12-07", stage = "MF-06 initial Poisson screen",
  seeds = sort(unique(e$seed)), seed_spacing = 1000,
  policies = unique(e$policy), scenarios = unique(e$scenario),
  completed_datasets = length(provenance), models_per_dataset = 3,
  attempted_model_fits = length(provenance)*3,
  band_status_counts = as.list(table(e$status)),
  hermes_base_commit = first$provenance$base_commit,
  hermes_local_commit = first$sim$hermes_commit,
  patch_md5 = first$provenance$patch_md5,
  hermes_source_md5 = as.list(stats::setNames(unname(first$provenance$source_md5),
    basename(names(first$provenance$source_md5)))),
  package_source_md5 = as.list(first$provenance$package_source_md5),
  analysis_md5 = first$provenance$analysis_md5,
  helper_md5 = as.list(tools::md5sum(c(
    "dev/checks/2026-12-07_10_targeted_vaccination_report.R",
    "dev/checks/2026-12-07_10_targeted_vaccination_overlap.R",
    "dev/checks/2026-12-07_10_targeted_vaccination_test.R"))),
  bands = bands, censoring_days = 7, interval_level = .9,
  reference = "vaccinated-person-day-weighted true VE within band",
  status = "Initial replicated screen; Bayesian confirmation and further scenarios pending")
jsonlite::write_json(manifest, file.path(out, "run-manifest.json"), pretty = TRUE, auto_unbox = TRUE)
