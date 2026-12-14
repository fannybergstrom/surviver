# MF-06 initial replicated Poisson screen. Run from the package root.
# See checks/results/2026-12-07_10_targeted_vaccination/README.md for setup.
# Modes: preflight, simulate, analyse, all. Simulation workers can select one
# MF06_SCENARIO (waning/no_waning). Checkpoints allow interrupted runs to resume.
pkgload::load_all(quiet = TRUE)
out <- Sys.getenv("SURVIVER_CHECKS_OUT", file.path(tempdir(), "surviver-mf06"))
dir.create(out, recursive = TRUE, showWarnings = FALSE)
out <- normalizePath(out)
mode <- Sys.getenv("MF06_MODE", "all")
stopifnot(mode %in% c("preflight", "simulate", "analyse", "all"))
# HERMES uses seed + round internally: space replicate seeds by 1,000 so
# their 16 campaign-round RNG streams do not overlap.
seeds <- as.integer(strsplit(Sys.getenv("MF06_SEEDS", paste(2026 + 1000*(0:19), collapse = ",")), ",")[[1]])
stopifnot(length(seeds) > 0L, !anyNA(seeds), !anyDuplicated(seeds))
scenarios <- c(waning = 0.1, no_waning = 0.8)
selected <- Sys.getenv("MF06_SCENARIO", "")
if (nzchar(selected)) {
  stopifnot(selected %in% names(scenarios))
  scenarios <- scenarios[selected]
}
policies <- c("random", "oldest_first")
bands <- c("8-13", "14-29", "30-44", "45-59", "60-89", "90-119", "120+")
breaks <- c(0, 8, 14, 30, 45, 60, 90, 120, Inf)
band_labels <- c("1-7", bands)
base_commit <- "8b1186484f357f00cddd9350867ee5aa237fcbe0"
patch_file <- "dev/checks/results/2026-12-07_10_targeted_vaccination/hermes-targeted-single-dose.patch"

convert <- function(sc) list(
  demographic = sc$demographic_data[setdiff(names(sc$demographic_data), "time")],
  vaccination = sc$vaccination_data[setdiff(names(sc$vaccination_data), "time")],
  incidence = sc$incidence_data_reduced[setdiff(names(sc$incidence_data_reduced), "time")],
  params = sc$params[setdiff(names(sc$params), "output_dir")], study_end = sc$study_end)

load_hermes <- function() {
  hp <- normalizePath(Sys.getenv("HERMES_PATH", "~/Documents/ibm_hermes"), mustWork = TRUE)
  # Verify the actual source tree, not just a recorded git commit. This also
  # permits a clean, locally committed copy of base + the archived patch.
  expected <- tempfile("mf06-base-")
  dir.create(expected)
  on.exit(unlink(expected, recursive = TRUE))
  files <- c("lib/ibm_core.R", "lib/ibm_waning_scenario.R")
  changed <- system2("git", c("-C", shQuote(hp), "diff", "--name-only", base_commit), stdout = TRUE)
  stopifnot(!length(setdiff(changed, files)))
  dir.create(file.path(expected, "lib"))
  for (f in files) {
    status <- system2("git", c("-C", shQuote(hp), "show", paste0(base_commit, ":", f)),
                      stdout = file.path(expected, f))
    stopifnot(status == 0L)
  }
  status <- system2("git", c("-C", shQuote(expected), "apply", "--unsafe-paths",
                             shQuote(normalizePath(patch_file))))
  stopifnot(status == 0L,
            identical(unname(tools::md5sum(file.path(expected, files))),
                      unname(tools::md5sum(file.path(hp, files)))))
  h <- new.env(parent = globalenv())
  withr::with_dir(hp, {
    sys.source("lib/ibm_core.R", envir = h)
    sys.source("lib/ibm_waning_scenario.R", envir = h)
  })
  attr(h, "path") <- hp
  h
}

audit_campaign <- function(od, policy, sc) {
  prev <- readRDS(file.path(od, "pop_data.rds"))
  initial_hash <- unname(tools::md5sum(file.path(od, "pop_data.rds")))
  rows <- vector("list", 16)
  for (i in seq_len(16)) {
    cur <- readRDS(file.path(od, paste0("pop_data_intervention", i, ".rds")))
    eligible <- which(!prev$health %in% c("V", "D") & is.na(prev$time_of_vaccination))
    newly <- which(!is.na(cur$time_of_vaccination) & is.na(prev$time_of_vaccination))
    already <- which(!is.na(prev$time_of_vaccination))
    remaining <- setdiff(eligible, newly)
    stopifnot(length(newly) == round(length(eligible) * 0.03),
      all(newly %in% eligible),
      identical(cur$time_of_vaccination[already], prev$time_of_vaccination[already]),
      all(cur$time_of_vaccination[newly] == 20 + (i - 1) * 10))
    priority_ok <- !length(newly) || !length(remaining) ||
      min(prev$age[newly]) >= max(prev$age[remaining])
    if (policy == "oldest_first") stopifnot(priority_ok)
    rows[[i]] <- data.frame(round = i, eligible = length(eligible), doses = length(newly),
      mean_age = mean(prev$age[newly]), min_age = min(prev$age[newly]),
      max_remaining_age = max(prev$age[remaining]), priority_ok = priority_ok,
      previously_infected = sum(prev$health[newly] %in% c("I", "R")))
    prev <- cur
  }
  stopifnot(sum(vapply(rows, function(x) x$doses, integer(1))) == nrow(sc$vaccination_data),
            !anyDuplicated(sc$vaccination_data$ind_id))
  list(rounds = do.call(rbind, rows), initial_hash = initial_hash)
}

prepare <- function(sim) {
  pop <- ve_population(sim)
  prev <- daily_prevalence(daily_incidence(pop))
  n <- age_group_sizes(pop)
  fois <- list(HERMES = force_of_infection(prev, n,
    contact_matrix_hermes(sim$demographic, sim$params)),
    POLYMOD = force_of_infection(prev, n, polymod_nl))
  cp <- counting_process(pop, censor_at_vaccination = reported_soon_after_vaccination(pop, 7))
  pd <- expand_person_days(cp)
  cells <- make_stan_data(pd, fois$HERMES)$cells
  stopifnot(sum(cells$Y) == sum(pd$event), sum(cells$n_persdays) == nrow(pd))
  cells$dsv <- cells$tvax_bin - 1L
  cells$band <- ifelse(cells$vax_status == 0, "unvax",
                      as.character(cut(cells$dsv, breaks, band_labels, right = FALSE)))
  key <- function(x) paste(x$day, x$age_group)
  cells$POLYMOD <- fois$POLYMOD$Ibar[match(key(cells), key(fois$POLYMOD))]
  cells$HERMES <- cells$Ibar
  stopifnot(!anyNA(cells$POLYMOD), all(cells$POLYMOD > 0), all(cells$HERMES > 0),
            sum(cells$Y[cells$band == "1-7"]) == 0)
  # Diagnostics use all post-day-7 vaccinated person-time, even on event-free days.
  ev <- cells[cells$band %in% bands, ]
  u <- cells[cells$vax_status == 0, ]
  in_overlap <- key(ev) %in% key(u)
  # Compare exposure on the same calendar day, before age adjustment.
  u_pd <- tapply(u$n_persdays, u$day, sum)
  u_exp <- tapply(u$n_persdays * u$HERMES, u$day, sum) / u_pd
  has_u <- is.finite(u_exp[as.character(ev$day)])
  log_ratio <- log(ev$HERMES[has_u] / u_exp[as.character(ev$day[has_u])])
  truth <- do.call(rbind, lapply(bands, function(b) {
    x <- ev[ev$band == b, ]
    data.frame(band = b, events = sum(x$Y), person_days = sum(x$n_persdays),
      truth = if (nrow(x)) weighted.mean(true_ve(x$dsv, sim$params), x$n_persdays) else NA_real_)
  }))
  diagnostics <- data.frame(cases = sum(cells$Y), vaccinated_cases = sum(ev$Y),
    censored = length(reported_soon_after_vaccination(pop, 7)),
    vaccinated = nrow(sim$vaccination),
    mean_vaccination_age = mean(pop$age[pop$vaccinated]),
    overlap_fraction = weighted.mean(in_overlap, ev$n_persdays),
    exposure_ratio = exp(weighted.mean(log_ratio, ev$n_persdays[has_u])),
    floored_hermes_cells = sum(cells$HERMES <= 1e-10),
    floored_polymod_cells = sum(cells$POLYMOD <= 1e-10))
  list(cells = cells, truth = truth, diagnostics = diagnostics)
}

fit_models <- function(p) {
  cells <- p$cells
  # A zero-event vaccine band has its likelihood maximum at HR=0. Remove its
  # cells at that boundary limit and explicitly report it as not estimable.
  available <- p$truth$band[p$truth$events > 0 & p$truth$person_days > 0]
  cd <- cells[cells$band %in% c("unvax", available) &
                cells$day %in% unique(cells$day[cells$Y > 0]), ]
  cd$band <- factor(cd$band, levels = c("unvax", available))
  cd$fday <- factor(cd$day)
  ans <- list()
  for (m in c("no_FoI", "HERMES", "POLYMOD")) {
    cd$off <- log(cd$n_persdays) + if (m == "no_FoI") 0 else log(cd[[m]])
    warnings <- character()
    fit <- tryCatch(withCallingHandlers(
      glm(Y ~ fday + age_group + band, offset = off, family = poisson(), data = cd,
          control = glm.control(maxit = 100)),
      warning = function(w) { warnings <<- c(warnings, conditionMessage(w)); invokeRestart("muffleWarning") }),
      error = function(e) e)
    z <- transform(p$truth, model = m, estimate = NA_real_, se_loghr = NA_real_,
      lower = NA_real_, upper = NA_real_, converged = FALSE,
      status = ifelse(events == 0, "zero_events", "fit_failed"), warning = paste(unique(warnings), collapse = " | "))
    if (inherits(fit, "glm")) {
      co <- summary(fit)$coefficients
      for (b in available) {
        j <- match(b, z$band); k <- match(paste0("band", b), rownames(co))
        if (is.na(k)) { z$status[j] <- "aliased"; next }
        beta <- co[k, 1]; se <- co[k, 2]
        ok <- isTRUE(fit$converged) && is.finite(beta) && is.finite(se) && se < 100
        z$converged[j] <- isTRUE(fit$converged)
        z$status[j] <- if (ok) "ok" else "unstable"
        if (ok) {
          z$estimate[j] <- 1 - exp(beta); z$se_loghr[j] <- se
          z$lower[j] <- 1 - exp(beta + qnorm(.95) * se)
          z$upper[j] <- 1 - exp(beta - qnorm(.95) * se)
        }
      }
    } else z$warning <- conditionMessage(fit)
    ans[[m]] <- z
  }
  do.call(rbind, ans)
}

if (mode %in% c("all", "preflight", "simulate")) {
  h <- load_hermes()
  if (mode %in% c("all", "preflight")) {
    # Selector edge cases; integer indexing avoids sample(single_numeric, n).
    set.seed(17)
    stopifnot(identical(h$select_vaccination_ids(data.frame(age = 1:5), 5L, 1L, "random"), 5L),
              length(h$select_vaccination_ids(data.frame(age = 1:5), 1:5, 0L, "oldest_first")) == 0L)
    for (f in c(.1, .8)) {
      od <- tempfile("legacy-")
      sc <- h$simulate_waning_scenario(ve_floor = f, output_dir = od)
      sim <- convert(sc)
      ref <- if (f == .1) ve_sim_waning else ve_sim_no_waning
      stopifnot(identical(sim$demographic, ref$demographic),
                identical(sim$vaccination, ref$vaccination),
                identical(sim$incidence, ref$incidence), identical(sim$params, ref$params))
      unlink(od, recursive = TRUE)
    }
    # Separable age/day offsets must leave vaccine contrasts and SEs unchanged.
    x <- expand.grid(day = 1:12, age = factor(1:3), band = factor(c("u", "v")))
    set.seed(4); x$Y <- rpois(nrow(x), exp(2 + .03*x$day + .1*as.numeric(x$age) - .7*(x$band == "v")))
    x$off <- sin(x$day) + as.numeric(x$age)/3
    g1 <- glm(Y ~ factor(day) + age + band, poisson(), data = x)
    g2 <- glm(Y ~ factor(day) + age + band, poisson(), data = x, offset = off)
    stopifnot(isTRUE(all.equal(coef(g1)["bandv"], coef(g2)["bandv"], tolerance = 1e-7)),
      isTRUE(all.equal(vcov(g1)["bandv", "bandv"], vcov(g2)["bandv", "bandv"], tolerance = 1e-7)))
    writeLines(c("PASS selector edge cases", "PASS legacy exact reproduction: both VE scenarios",
                 "PASS separable age/day offset invariance"), file.path(out, "preflight.txt"))
  }
  if (mode %in% c("all", "simulate")) {
    for (sn in names(scenarios)) for (s in seeds) for (policy in policies) {
      id <- paste(sn, s, policy, sep = "_")
      target <- file.path(out, paste0(id, ".rds"))
      if (file.exists(target)) next
      message("START ", id, " ", Sys.time())
      od <- file.path(out, "raw", id)
      sc <- h$simulate_waning_scenario(ve_floor = scenarios[[sn]], rng_seed = s,
        vaccine_priority = policy, single_dose = TRUE, output_dir = od)
      audit <- audit_campaign(od, policy, sc)
      sim <- convert(sc)
      sim$hermes_commit <- system2("git", c("-C", shQuote(attr(h, "path")), "rev-parse", "HEAD"), stdout = TRUE)
      p <- prepare(sim)
      est <- fit_models(p)
      result <- list(scenario = sn, seed = s, policy = policy, sim = sim,
        audit = audit, estimates = est, diagnostics = p$diagnostics,
        provenance = list(base_commit = base_commit, patch_md5 = unname(tools::md5sum(patch_file)),
          source_md5 = tools::md5sum(file.path(attr(h, "path"), c("lib/ibm_core.R", "lib/ibm_waning_scenario.R"))),
          analysis_md5 = unname(tools::md5sum("dev/checks/2026-12-07_10_targeted_vaccination.R")),
          package_source_md5 = tools::md5sum(c(list.files("R", full.names = TRUE), list.files("data", full.names = TRUE)))))
      saveRDS(result, paste0(target, ".tmp"))
      stopifnot(file.rename(paste0(target, ".tmp"), target))
      # Full daily health histories are large; compact simulation tables and
      # the checked per-round audit are retained in each checkpoint.
      unlink(od, recursive = TRUE)
      message("DONE ", id, " ", Sys.time(), " ", paste(table(est$status), collapse = "/"))
    }
  }
}

if (mode %in% c("all", "analyse")) {
  results <- list()
  for (sn in names(scenarios)) for (s in seeds) for (policy in policies) {
    id <- paste(sn, s, policy, sep = "_")
    results[[id]] <- readRDS(file.path(out, paste0(id, ".rds")))
  }
  add_id <- function(r, tab) cbind(data.frame(scenario = r$scenario, seed = r$seed, policy = r$policy), tab)
  estimates <- do.call(rbind, lapply(results, function(r) add_id(r, r$estimates)))
  diagnostics <- do.call(rbind, lapply(results, function(r) add_id(r, r$diagnostics)))
  rounds <- do.call(rbind, lapply(results, function(r) add_id(r, r$audit$rounds)))
  # Same seed means same population and epidemic at the campaign start.
  for (sn in names(scenarios)) for (s in seeds) {
    pair <- results[paste(sn, s, policies, sep = "_")]
    stopifnot(identical(pair[[1]]$audit$initial_hash, pair[[2]]$audit$initial_hash),
              identical(pair[[1]]$sim$demographic, pair[[2]]$sim$demographic))
  }
  estimates$error <- estimates$estimate - estimates$truth
  estimates$covered <- estimates$lower <= estimates$truth & estimates$upper >= estimates$truth
  estimates$width <- estimates$upper - estimates$lower
  groups <- c("scenario", "policy", "band", "model")
  summary <- estimates |>
    dplyr::group_by(dplyr::across(dplyr::all_of(groups))) |>
    dplyr::summarise(n_attempted = dplyr::n(), n_valid = sum(status == "ok"),
      zero_event_seeds = sum(status == "zero_events"),
      bias = mean(error, na.rm = TRUE), bias_mcse = sd(error, na.rm = TRUE)/sqrt(n_valid),
      rmse = sqrt(mean(error^2, na.rm = TRUE)),
      coverage90 = mean(covered, na.rm = TRUE),
      median_width = median(width, na.rm = TRUE), mean_se_loghr = mean(se_loghr, na.rm = TRUE),
      mean_events = mean(events), min_events = min(events), .groups = "drop")
  # Wilson intervals show the sampling uncertainty of the estimated coverage.
  z <- qnorm(.975); n <- summary$n_valid; ph <- summary$coverage90
  centre <- (ph + z^2/(2*n))/(1 + z^2/n)
  half <- z*sqrt(ph*(1-ph)/n + z^2/(4*n^2))/(1+z^2/n)
  summary$coverage90_wilson_lower <- centre-half
  summary$coverage90_wilson_upper <- centre+half
  baseline <- estimates[estimates$model == "no_FoI", c("scenario", "seed", "policy", "band", "error", "width", "se_loghr", "status")]
  names(baseline)[5:8] <- paste0(names(baseline)[5:8], "_no_FoI")
  paired <- merge(estimates[estimates$model != "no_FoI", ], baseline,
                  by = c("scenario", "seed", "policy", "band"))
  paired <- paired[paired$status == "ok" & paired$status_no_FoI == "ok", ]
  contrasts <- paired |>
    dplyr::group_by(dplyr::across(dplyr::all_of(groups))) |>
    dplyr::summarise(n_paired = dplyr::n(),
      mean_error_change = mean(error-error_no_FoI),
      error_change_mcse = sd(error-error_no_FoI)/sqrt(dplyr::n()),
      mean_absolute_error_change = mean(abs(error)-abs(error_no_FoI)),
      absolute_error_change_mcse = sd(abs(error)-abs(error_no_FoI))/sqrt(dplyr::n()),
      median_width_ratio = median(width/width_no_FoI),
      mean_se_ratio = mean(se_loghr/se_loghr_no_FoI), .groups = "drop")
  for (nm in c("estimates", "diagnostics", "rounds", "summary", "contrasts"))
    write.csv(get(nm), file.path(out, paste0(nm, ".csv")), row.names = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(out, "session-info.txt"))
  saveRDS(lapply(results, `[[`, "provenance"), file.path(out, "provenance.rds"))
  message("Analysed ", length(results), " datasets; ", nrow(estimates), " band estimates.")
}
