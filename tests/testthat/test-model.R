prev_toy <- function() {
  # two age groups, 3 days; group "a" has 2 unvaccinated infectious on day 1,
  # group "b" has 1 vaccinated infectious on day 2
  grid <- expand.grid(day = 0:3, age_group = c("a", "b"), vax_status = 0:1,
                      stringsAsFactors = FALSE)
  grid$age_group <- factor(grid$age_group, levels = c("a", "b"))
  grid$n_infectious <- 0L
  grid$n_infectious[grid$day == 1 & grid$age_group == "a" & grid$vax_status == 0] <- 2L
  grid$n_infectious[grid$day == 2 & grid$age_group == "b" & grid$vax_status == 1] <- 1L
  grid
}
cm_toy <- matrix(c(1, 2, 3, 4), 2, dimnames = list(c("a", "b"), c("a", "b")))
n_toy  <- c(a = 10, b = 20)

test_that("force_of_infection matches the formula with a one-day lag", {
  foi <- force_of_infection(prev_toy(), n_toy, cm_toy, theta = 0)
  get <- function(d, g) foi$Ibar[foi$day == d & foi$age_group == g]
  # day 2 uses day-1 prevalence: I_a = 2
  expect_equal(get(2, "a"), cm_toy["a", "a"] * 2 / 10)
  expect_equal(get(2, "b"), cm_toy["a", "b"] * 2 / 20)
  # day 3 uses day-2 prevalence: I_b = 1 (vaccinated, theta = 0)
  expect_equal(get(3, "a"), cm_toy["b", "a"] * 1 / 10)
  # day 1 uses day 0: nothing infectious, floored
  expect_equal(get(1, "a"), 1e-10)
})

test_that("theta down-weights vaccinated infectious", {
  foi <- force_of_infection(prev_toy(), n_toy, cm_toy, theta = 1)
  expect_equal(foi$Ibar[foi$day == 3], c(1e-10, 1e-10))
  half <- force_of_infection(prev_toy(), n_toy, cm_toy, theta = 0.5)
  expect_equal(half$Ibar[half$day == 3 & half$age_group == "a"],
               cm_toy["b", "a"] * 0.5 / 10)
})

test_that("non-age-structured FoI is total prevalence over population", {
  foi <- force_of_infection(prev_toy(), n_toy, age_structured = FALSE)
  expect_equal(foi$Ibar[foi$day == 2], rep(2 / 30, 2))
})

test_that("force_of_infection checks age-group names", {
  expect_error(force_of_infection(prev_toy(), c(x = 1, y = 2), cm_toy),
               "named by the age groups")
})

test_that("make_stan_data aggregates person-days without losing any", {
  pop <- ve_population(ve_sim_waning)
  coh <- sample_cohort(pop, 300, seed = 2)
  pd  <- expand_person_days(counting_process(coh))
  foi <- force_of_infection(daily_prevalence(daily_incidence(pop)),
                            age_group_sizes(pop))
  sd  <- make_stan_data(pd, foi)
  expect_equal(sum(sd$data$Y), sum(pd$event))
  expect_equal(sum(exp(sd$data$log_persdays)), nrow(pd))
  expect_equal(sd$data$N, length(sd$data$Y))
  expect_true(all(sd$data$tvax_bin[sd$data$vax == 0] == 1L))
  expect_true(all(sd$data$tvax_bin[sd$data$vax == 1] >= 2L))
  expect_lte(max(sd$data$tvax_bin), sd$data$T_vax)

  capped <- make_stan_data(pd, foi, max_days_since_vax = 30)
  expect_equal(capped$data$T_vax, 31L)
  expect_equal(max(capped$data$tvax_bin), 31L)
})

test_that("true_ve ramps, peaks and wanes to the floor", {
  p <- ve_sim_waning$params
  expect_equal(true_ve(0, p), 0)
  expect_equal(true_ve(p$ve_ramp_days, p), p$vaccine_effectiveness)
  expect_equal(true_ve(p$ve_ramp_days + p$ve_half_life, p),
               p$ve_floor + (p$vaccine_effectiveness - p$ve_floor) / 2)
  expect_equal(true_ve(1e4, p), p$ve_floor)
  flat <- ve_sim_no_waning$params
  expect_equal(true_ve(c(30, 100), flat), c(0.8, 0.8))
})

test_that("simulate_counts replaces Y reproducibly", {
  d <- list(N = 3, T_vax = 2, log_Ibar = log(c(1, 1, 1)),
            log_persdays = log(c(100, 100, 100)), vax = c(0, 1, 1),
            tvax_bin = c(1, 2, 2), Y = c(0, 0, 0))
  a <- simulate_counts(d, log_beta = 0, gamma = c(0, -1), seed = 1)
  expect_identical(a, simulate_counts(d, 0, c(0, -1), seed = 1))
  expect_type(a$Y, "integer")
  expect_error(simulate_counts(d, 0, gamma = 0), "length T_vax")
})

test_that("bundled Stan models exist", {
  expect_true(file.exists(ve_stan_file("noncentered")))
  expect_true(file.exists(ve_stan_file("centered")))
  expect_true(file.exists(ve_stan_file("calendar")))
})

test_that("calendar bins respect week boundaries and gaps in study days", {
  days <- c(1L, 7L, 8L, 14L, 15L, 22L, 42L)
  pd <- data.frame(age_group = factor(rep("a", length(days))),
                   vax_status = 0L, day = days, days_since_vax = NA_integer_,
                   event = c(0L, 1L, rep(0L, 5)))
  foi <- data.frame(day = days, age_group = pd$age_group, Ibar = 0.1)
  weekly <- make_stan_data(pd, foi)
  expect_identical(weekly$data$calendar_bin, c(1L, 1L, 2L, 2L, 3L, 4L, 6L))
  expect_identical(weekly$data$T_calendar, 6L)
  expect_identical(weekly$cells$calendar_bin, weekly$data$calendar_bin)

  daily <- make_stan_data(pd, foi, calendar_bin_width = 1L)
  expect_identical(daily$data$calendar_bin, days)
  expect_identical(daily$data$T_calendar, 42L)
  common <- setdiff(names(weekly$data), c("T_calendar", "calendar_bin"))
  expect_identical(weekly$data[common], daily$data[common])
  expect_equal(sum(weekly$data$Y), sum(pd$event))
  expect_equal(sum(weekly$cells$n_persdays), nrow(pd))

  single_week <- make_stan_data(pd[1:2, ], foi[1:2, ])
  expect_identical(single_week$data$T_calendar, 1L)
})

test_that("invalid calendar bin widths fail before preparing data", {
  for (width in list(0, -1, 1.5, NA_real_, Inf, numeric(), c(7, 14), TRUE)) {
    expect_error(make_stan_data(NULL, NULL, calendar_bin_width = width),
                  "single positive integer")
  }
})

test_that("calendar model gives a useful error for old Stan inputs", {
  skip_if_not_installed("cmdstanr")
  expect_error(fit_ve(list(N = 1L), model = "calendar"), "calendar-bin indices")
})

test_that("calendar priors preserve defaults and support saved-data overrides", {
  defaults <- calendar_prior_values()
  expect_identical(defaults, list(gamma_initial_mean = -1, gamma_initial_sd = 1,
                                  sigma_gamma_prior_scale = 0.5,
                                  sigma_beta_prior_scale = 0.5))
  saved <- list(N = 5L, gamma_initial_mean = 0, sigma_beta_prior_scale = 0.2)
  values <- calendar_prior_values(list(sigma_gamma_prior_scale = 1,
                                       sigma_beta_prior_scale = 0.25), saved)
  expect_identical(values, list(gamma_initial_mean = 0, gamma_initial_sd = 1,
                                sigma_gamma_prior_scale = 1,
                                sigma_beta_prior_scale = 0.25))
  expect_identical(calendar_prior_values(NULL, values), values)
  expect_equal(calendar_prior_values(list(sigma_beta_prior_scale = 0.5 / sqrt(7)))$
                 sigma_beta_prior_scale * sqrt(7), 0.5)
})

test_that("invalid calendar priors cannot silently change the fitted model", {
  for (spec in list(0.5, list(0.5), data.frame(), data.frame(gamma_initial_sd = 1),
                    setNames(list(1), ""), setNames(list(1), NA_character_),
                    setNames(list(1, 2), c("gamma_initial_sd", "gamma_initial_sd")))) {
    expect_error(calendar_prior_values(spec), "named list")
  }
  expect_error(calendar_prior_values(list(sigma_btea_prior_scale = 1)), "Unknown calendar prior")
  for (name in names(calendar_prior_values())) {
    for (bad in list(NA_real_, Inf, c(1, 2), TRUE, "1", NULL)) {
      expect_error(calendar_prior_values(setNames(list(bad), name)), "finite numeric scalar")
    }
    if (name != "gamma_initial_mean") {
      for (bad in c(0, -1)) {
        expect_error(calendar_prior_values(setNames(list(bad), name)), "greater than zero")
      }
    }
  }
  skip_if_not_installed("cmdstanr")
  expect_error(fit_ve(list(N = 1L), priors = list(gamma_initial_mean = 0)),
                 "supported only for model")
})

test_that("plot_ve builds with and without colour and truth", {
  skip_if_not_installed("ggplot2")
  ve <- data.frame(days_since_vax = rep(1:5, 2), median = 0.5, lower = 0.3,
                   upper = 0.7, model = rep(c("a", "b"), each = 5))
  expect_s3_class(plot_ve(ve[1:5, ]), "ggplot")
  p <- plot_ve(ve, truth = ve_sim_waning$params, colour = "model", max_days = 4)
  expect_s3_class(p, "ggplot")
  expect_no_error(ggplot2::ggplot_build(p))
})

test_that("expected_cases sums observed and expected counts by group", {
  skip_if_not_installed("posterior")
  cells <- data.frame(day = c(1, 1, 2, 2), vax_status = c(0, 1, 0, 1),
                      Y = c(1, 0, 3, 2))
  sd <- list(cells = cells)
  # two draws of log_mu for four cells
  mu <- rbind(c(1, 2, 3, 4), c(2, 2, 2, 2))
  draws <- posterior::as_draws_matrix(
    matrix(log(mu), nrow = 2, dimnames = list(NULL, paste0("log_mu[", 1:4, "]"))))
  fake_fit <- list(draws = function(variables) draws)

  by_day <- expected_cases(fake_fit, sd, by = "day")
  expect_equal(by_day$day, c(1, 2))
  expect_equal(by_day$observed, c(1, 5))
  expect_equal(by_day$mean, c(mean(c(3, 4)), mean(c(7, 4))))

  both <- expected_cases(fake_fit, sd, by = c("day", "vax_status"))
  expect_equal(nrow(both), 4)
  expect_equal(both$observed, cells$Y)
  expect_equal(both$mean, colMeans(mu))
  expect_error(expected_cases(fake_fit, list(cells = cells[1:3, ])), "do not match")
})
