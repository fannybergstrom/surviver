# surviver

<!-- badges: start -->
[![Lifecycle: experimental](https://img.shields.io/badge/lifecycle-experimental-orange.svg)](https://lifecycle.r-lib.org/articles/stages.html#experimental)
<!-- badges: end -->

**surviver** estimates vaccine effectiveness as a function of time since
vaccination, VE(t), from individual-level data on vaccination and reported
infections.

Each person's hazard of infection is driven by the force of infection they
are exposed to, built from reported cases and an age-structured contact
matrix. Vaccination multiplies that hazard by exp(γ(t)), where γ(t) varies
with time since vaccination:

$$
\log h = \log\beta + \log \bar I(t_c, a) + \gamma(t)\,V,
\qquad \mathrm{VE}(t) = 1 - e^{\gamma(t)}
$$

The model is a Poisson approximation to a Cox model, fitted in
[Stan](https://mc-stan.org/) with a random-walk prior on γ(t), so VE can
rise, plateau and wane without assuming a functional form.

> **Status: experimental.** See the
> [lab notebook](https://kylieainslie.github.io/surviver/articles/lab-notebook.html)
> for what has been checked and the open issues.

## Installation

```r
# install.packages("remotes")
remotes::install_github("kylieainslie/surviver")
```

Fitting models needs [cmdstanr](https://mc-stan.org/cmdstanr/) and
CmdStan, which are not on CRAN:

```r
install.packages("cmdstanr", repos = c("https://stan-dev.r-universe.dev", getOption("repos")))
cmdstanr::install_cmdstan()
```

## Example

Estimate VE(t) from a simulated dataset where the true VE is known:

```r
library(surviver)

# person-level data: demographics, vaccination and reported cases
pop <- ve_population(ve_sim_waning)

# force of infection by day and age group, from reported cases
inc  <- daily_incidence(pop)
prev <- daily_prevalence(inc, duration_infection = 7, reporting_delay = 2)
foi  <- force_of_infection(prev, age_group_sizes(pop), contact_matrix = polymod_nl)

# person-days split at vaccination, aggregated for Stan. People reported
# within 7 days of vaccination are censored at vaccination (probably
# infected before it)
early <- reported_soon_after_vaccination(pop, window = 7)
pd <- expand_person_days(counting_process(pop, censor_at_vaccination = early))
sd <- make_stan_data(pd, foi)

# fit and plot against the true curve (VE is not estimable for the first
# 7 days after vaccination once early cases are censored)
fit <- fit_ve(sd, seed = 42)
ve  <- extract_ve(fit)
plot_ve(ve[ve$days_since_vax > 7, ], truth = ve_sim_waning$params)
```

![Estimated VE (blue, with 90% credible interval) against the true VE (red dashed) for the two simulated scenarios.](man/figures/README-ve-fit.png)

The [Get started](https://kylieainslie.github.io/surviver/articles/surviver.html)
vignette shows the epidemic dynamics and the model fit to cases.

To use your own data, pass `ve_population()` a folder containing
`demographic_data.rds`, `vaccination_data.rds` and
`incidence_data_reduced.rds`, or a list with `demographic`, `vaccination`
and `incidence` data frames (see `?ve_population`).

## Main functions

| Step | Functions |
|---|---|
| Prepare data | `ve_population()`, `sample_cohort()`, `daily_incidence()`, `counting_process()`, `reported_soon_after_vaccination()`, `expand_person_days()` |
| Exposure | `daily_prevalence()`, `age_group_sizes()`, `force_of_infection()`, `contact_matrix_hermes()` |
| Fit the model | `make_stan_data()`, `fit_ve()`, `extract_ve()`, `plot_ve()`, `expected_cases()` |
| Validation | `true_ve()`, `simulate_counts()` |

Three Stan models are bundled (`ve_stan_file()`): `"noncentered"` (default)
and `"centered"` parameterisations of the VE random walk, and `"calendar"`,
which also lets transmission vary over calendar time while retaining the
FoI offset. Calendar deviations follow a non-centred random walk constrained
to sum to zero, separating them from the overall transmission level.

```r
# make_stan_data() includes weekly calendar indices by default
fit_calendar <- fit_ve(sd, model = "calendar", adapt_delta = 0.99, seed = 42)
ve_calendar <- extract_ve(fit_calendar)

# sensitivity to the VE walk's initial log-hazard-ratio prior
fit_initial_zero <- fit_ve(sd, model = "calendar", adapt_delta = 0.995,
                           priors = list(gamma_initial_mean = 0), seed = 42)
```

Weeks start at study day 1. To use daily calendar effects, rebuild the
inputs with `make_stan_data(pd, foi, calendar_bin_width = 1)`. The smoothing
prior acts per calendar bin. To match the prior scale of seven-day
increments in a daily model, pass
`priors = list(sigma_beta_prior_scale = 0.5 / sqrt(7))` to `fit_ve()`.
This matches increment scales; daily and weekly processes still differ
within each week. See `?fit_ve` for all supported prior settings.
The original constant-transmission model remains the default;
see the lab notebook for comparisons and validation limits.

## Data

| Dataset | Description |
|---|---|
| `ve_sim_waning` | Simulated outbreak, 10,000 people, 180 days. VE rises to 0.8 over 14 days, then wanes (half-life 45 days) towards 0.1 |
| `ve_sim_no_waning` | As above, but VE stays at 0.8 after the ramp |
| `polymod_nl` | [POLYMOD](https://doi.org/10.1371/journal.pmed.0050074) contact matrix for the Netherlands, five age groups |

The simulated datasets were generated with
[HERMES](https://github.com/lwillem/ibm_hermes), an individual-based transmission model by Lander Willem
(see its [user manual](https://github.com/lwillem/ibm_hermes/blob/lorentz_center_workshop/doc/user_manual_HERMES.pdf)), extended so that vaccine protection
wanes ([`waning-vaccine-effectiveness`](https://github.com/kylieainslie/ibm_hermes/tree/waning-vaccine-effectiveness)
branch). `data-raw/ve_test_scenarios.R` regenerates them from a local clone
of HERMES (set `HERMES_PATH`).

## Development

- [Model-fitting checklist](dev/model-fitting-checklist.md): shared tasks,
  owners, progress and results for Fanny and Cathal.
- [Handover notes](https://kylieainslie.github.io/surviver/articles/handover.html):
  where everything lives, setup, how to regenerate or adapt the simulations,
  and what to do next.
- [Lab notebook](https://kylieainslie.github.io/surviver/articles/lab-notebook.html):
  dated record of how the method and data were developed, and every check.
- `dev/checks/`: scripts that reproduce each lab-notebook entry.
- `data-raw/`: scripts that build the package datasets.

## Acknowledgements

The method was developed by Group D at the Lorentz Center workshop
[*Connecting Survival Analysis and Infectious Disease Modeling*](https://www.lorentzcenter.nl/connecting-survival-analysis-and-infectious-disease-modeling.html)
(Leiden, June 2026): Fanny Bergström, David Price, Nathalie Dean, Hein
Putter and Kylie Ainslie. The simulated data use
[HERMES](https://github.com/lwillem/ibm_hermes) by Lander Willem.

## Licence

MIT © Kylie Ainslie
