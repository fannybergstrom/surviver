# Focused check of the actual MF-06 fitting helper on exact Poisson means,
# including a zero-event vaccine band. No HERMES simulations needed.
expr <- parse("dev/checks/2026-12-07_10_targeted_vaccination.R")
start <- which(vapply(expr, function(x) grepl("^if \\(mode %in%", deparse(x)[1]), logical(1)))[1]
env <- new.env(parent = globalenv())
for (i in seq_len(start - 1L)) eval(expr[[i]], env)
x <- expand.grid(day = 1:12, age_group = factor(1:2),
                 band = c("unvax", "8-13", "14-29", "30-44"))
x$n_persdays <- 10000
hr <- c(unvax = 1, "8-13" = .5, "14-29" = .75, "30-44" = 0)
x$Y <- 40*x$day*as.numeric(x$age_group)*hr[x$band]
x$HERMES <- exp(sin(x$day) + .1*as.numeric(x$age_group))
x$POLYMOD <- exp(cos(x$day) - .2*as.numeric(x$age_group))
t <- data.frame(band = env$bands,
  events = c(sum(x$Y[x$band == "8-13"]), sum(x$Y[x$band == "14-29"]), rep(0, 5)),
  person_days = c(rep(240000, 3), rep(0, 4)), truth = c(.5, .25, 1, rep(NA, 4)))
res <- env$fit_models(list(cells = x, truth = t))
stopifnot(all(res$status[res$band %in% c("8-13", "14-29")] == "ok"),
  all(abs(res$estimate[res$band == "8-13"] - .5) < 1e-8),
  all(abs(res$estimate[res$band == "14-29"] - .25) < 1e-8),
  all(res$status[res$band == "30-44"] == "zero_events"),
  all(is.na(res$estimate[res$band == "30-44"])))
for (b in c("8-13", "14-29")) stopifnot(diff(range(res$se_loghr[res$band == b])) < 1e-8)
cat("PASS exact-mean recovery, zero-event boundary handling, and identical SEs under separable offsets\n")
