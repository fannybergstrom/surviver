# Additional practical-overlap check from saved simulated person records.
# Counts calendar-day risk sets without expanding millions of person-days.
pkgload::load_all(quiet = TRUE)
out <- Sys.getenv("SURVIVER_CHECKS_OUT", file.path(tempdir(), "surviver-mf06"))
paths <- list.files(out, pattern = "^(waning|no_waning)_[0-9]+_(random|oldest_first)[.]rds$", full.names = TRUE)
ans <- lapply(paths, function(f) {
  r <- readRDS(f)
  pop <- ve_population(r$sim)
  cp <- counting_process(pop, censor_at_vaccination = reported_soon_after_vaccination(pop, 7))
  count <- function(group, status, after7 = FALSE) {
    z <- cp[cp$age_group == group & cp$vax_status == status, ]
    starts <- z$tstart
    if (after7) starts <- pmax(starts, z$time_of_vaccination + 7)
    keep <- starts < z$tstop
    head(cumsum(tabulate(starts[keep] + 1, 181) - tabulate(z$tstop[keep] + 1, 181)), 180)
  }
  strata <- do.call(rbind, lapply(default_age_labels, function(a) {
    data.frame(age_group = a, day = 1:180, unvax = count(a, 0),
               vax = count(a, 1), vax_after7 = count(a, 1, TRUE))
  }))
  stopifnot(all(strata$unvax >= 0), all(strata$vax >= strata$vax_after7))
  fraction <- strata$vax / (strata$unvax + strata$vax)
  adequate <- strata$unvax >= 20 & strata$vax >= 20 & fraction >= .05 & fraction <= .95
  data.frame(scenario = r$scenario, seed = r$seed, policy = r$policy,
    practical_overlap_fraction = sum(strata$vax_after7[adequate]) / sum(strata$vax_after7),
    vaccinated_time_in_over95pct_vax_strata = sum(strata$vax_after7[fraction > .95 & !is.na(fraction)]) / sum(strata$vax_after7))
})
write.csv(do.call(rbind, ans), file.path(out, "practical-overlap.csv"), row.names = FALSE)
