# MF-06: weekly Bayesian confirmation

Run date: 2026-12-07. This follows the
[initial Poisson screen](../2026-12-07_10_targeted_vaccination/README.md).
**Complete:** 80 datasets, 240 fits; every final fit passed the numerical
criteria. The tested weekly Bayesian models support a late-bias benefit
from FoI under oldest-first vaccination with waning. There is little
precision gain and no general improvement across the other settings.

## Results

All 20 seeds are included in each primary setting, including zero-event
periods. Mean error for the combined 90+ day VE summary is in percentage
points; negative values mean underestimation:

| VE scenario | Vaccination | No FoI | HERMES FoI | POLYMOD FoI |
|---|---|---:|---:|---:|
| Waning | Oldest first | −25.6 | −18.2 | −11.1 |
| Waning | Random | −3.4 | −7.2 | −7.4 |
| No waning | Oldest first | −7.5 | −8.5 | −9.6 |
| No waning | Random | −1.3 | −3.1 | −3.1 |

Under targeted waning, paired error moved towards zero by **7.4 points
(Monte Carlo SE 1.9)** with HERMES and **14.5 (SE 3.2)** with POLYMOD.
Mean absolute error fell by 7.1 / 13.4 points (MCSE 1.9 / 3.4).
The extra absolute-error benefit under oldest-first versus random
vaccination was 7.8 / 13.9 points (MCSE 2.1 / 3.5), paired by seed.

On the same 18 targeted-waning seeds with cases in both late bands, late
errors were −25.3 / −17.8 / −10.6 points (no FoI / HERMES / POLYMOD).
The corresponding screen errors were −40.6 / −21.9 / −14.3. Thus the
Bayesian comparison supports the screen's direction, with smaller paired
FoI gains, and the result persists in the case-supported subset.

Coverage of the combined late 90% credible interval under targeted
waning was **13/20 without FoI, 17/20 with HERMES and 18/20 with POLYMOD**.
Wilson 95% intervals are wide: 43–82%, 64–95% and 70–97%, respectively.
Median paired VE interval widths were 5.0% / 12.3% smaller, while
geometric mean posterior SD ratios on log-HR were 1.002 / 0.988.
Across all bands/settings, log-HR SD ratios were 0.980–1.025: little
consistent precision gain. Width changes on the VE scale also reflect
changes in the point estimates.

Random-vaccination and no-waning comparisons show no clear mean
absolute-error benefit. Their mean late errors were slightly more
negative with FoI. No-waning targeted coverage was 17/20 without FoI,
16/20 with HERMES and 14/20 with POLYMOD; random no-waning coverage was
17/20 for all arms. The offset is not supported as a universally better
default by these results.

Early bias remains: mean errors at days 8–13 range from about −9 to −23
points across settings/models. Weekly fitted-case RMSE favoured no FoI
in every setting. For targeted waning the mean RMSE was 2.56 cases for
no FoI versus 3.98 / 3.93 for HERMES / POLYMOD. These are in-sample
expected-case summaries; VE recovery is assessed against the known truth.

**Numerical checks:** 220 fits passed first attempts, 12 on the second
and eight on the third (268 attempts retained in total). Final maximum
R-hat was 1.00996, minimum bulk ESS 442, minimum tail ESS 583, minimum
E-BFMI 0.654, with zero retained divergences or treedepth hits. Selected
traces were inspected. All data, likelihood and weighted-summary checks
passed; no simulations were replaced.

**Decision:** the specified 20-seed MF-06 comparison is complete. FoI
reduced late bias under targeted waning in these models; residual bias
and limited overlap remain. Retain the current package defaults.
Follow up with age-prior sensitivity, a rollout with better overlap,
more seeds and censoring/reporting-delay checks before wider adoption.

Figures: [bias](bias.png), [coverage](coverage.png),
[precision](precision.png), [selected traces](traces.png).
Tables: [per-seed estimates](estimates.csv), [band summaries](summary.csv),
[paired contrasts](contrasts.csv), [policy comparisons](policy_contrasts.csv),
[case-supported subset](supported.csv), [comparison with the screen](method_comparison.csv),
[weekly case fit](case_summary.csv), [diagnostics](diagnostics.csv),
and [all attempts](attempts.csv).

## Fixed comparison

Use all **80 existing MF-06 simulations**, without regenerating or
replacing any: 20 seeds (`2026 + 1000*(0:19)`) × two vaccination policies
(oldest first/random) × two VE scenarios (waning/no waning). Policies
within a seed share the population and pre-campaign epidemic. The original
single-dose policy, vaccination of previously infectious/recovered people
and seven-day report-based analysis censoring are retained.

Three fits per dataset, **240 planned fits**: no FoI, HERMES FoI, and
POLYMOD FoI. All have the same additive age adjustment, daily VE random
walk and weekly calendar random walk. The only likelihood input that
changes within a dataset is the exposure offset. This tests incremental
FoI value after age calibration. It does not test removing age calibration
from the FoI arms.

The reference MF-03 VE and calendar priors are retained:

- Initial log-HR Normal(−1, 1).
- Half-normal SD scales 0.5 for the daily VE and weekly calendar walks.
- Calendar deviations constrained to sum to zero.
- Overall log baseline Normal(0, 2) in each arm's offset units.
- New age effects: exchangeable, constrained to sum to zero, with marginal
  Normal(0, 2²) priors. An orthonormal basis avoids privileging a reference
  age group. The groups are 0–4, 5–17, 18–49, 50–64 and 65+.

FoI reconstruction uses the same full-population reports and contact
matrices as the screen, before censoring, with infection duration 7 days,
reporting shift 2, lag 1, theta 0 and the package positivity floor. No-FoI
exposure equals person-time. Every model retains all analysis cells,
including event-free days and vaccinated days 1–7; those first seven days
are excluded from reporting, as in the MF-03 workflow.

Unlike the daily fixed effects in the screen, a weekly smooth baseline
does not absorb all common daily FoI variation. Therefore this comparison
includes both within-week calendar information and age/time information
from the offset. It cannot attribute the whole contrast solely to targeted
age exposure. Common priors on the calendar deviation and intercept also
act in each model's offset units, rather than defining identical priors
on its total hazard trajectory.

Likewise, the age prior calibrates residual age risk in FoI arms and total
age risk in the no-FoI arm. A constant age component of FoI therefore
shifts the implied prior on total age risk, even with the same calibration
prior. This can matter with poor overlap. The results concern these
specified models and priors; they do not isolate a prior-free contribution
from age/time variation. Sensitivity to the new age-calibration prior
remains useful before recommending a general default.

## Likelihood and validation

The Stan model is in
`dev/checks/models/ve_calendar_age.stan`. It is a development check and
does not change the package default or the existing `calendar` model.
For speed, factor the cellwise Poisson likelihood by week and day since
vaccination. For group g and age a, exposure[g,a] sums person-time × FoI
(or person-time alone). The log likelihood, up to parameter-independent
constants, is:

```
sum_g Y_g * (calendar_g + vaccine_g)
  + sum_a Y_a * age_effect_a
  - sum_g exp(calendar_g + vaccine_g)
          * sum_a exposure[g,a] * exp(age_effect_a)
```

The preflight checks compare this with the full likelihood at 240
parameter/model/dataset combinations, including small outbreaks. They
also check the age-prior constraint/variance and draw-level band summaries.
Input audits verify all screen case counts, person-days and band-average
truth. Parameter-independent likelihood constants differ between offsets,
so saved `lp__` values must not be used to compare models.

Each initial fit uses four chains, 1,000 warm-up and 1,000 retained
iterations per chain, `adapt_delta=0.995`, maximum treedepth 12 and a
recorded fit seed. Retry only numerical failures, preserving data, model
and priors: first 2,000 warm-up/1,000 sampling, delta 0.999/depth 13, then
2,000/2,000, delta 0.999/depth 14. Retain every attempt.

A fit passes if maximum R-hat is below 1.01, minimum bulk/tail ESS is at
least 400, there are no divergences or maximum-treedepth hits, and minimum
E-BFMI is at least 0.3. Checks include all scalar parameters, daily VE and
band summaries. Results that fail the last attempt remain visible and
are excluded from reliable-fit comparisons, with denominators explicit.

## Summaries and limits

For every posterior draw, average VE using observed vaccinated person-time
within each band, then calculate the median and 90% interval of those
draw-level averages. Do not average daily interval endpoints. Compare
with the same person-time-weighted true VE used in the screen: days 8–13,
14–29, 30–44, 45–59, 60–89, 90–119, 120+ and the combined 90+ period.

The primary Bayesian comparison includes every numerically reliable
seed, including zero-event bands. Those posteriors can be weakly informed
by the likelihood. Report their event counts, uncertainty, prior influence
and the earlier age/time overlap limitation. A secondary late analysis
requires positive events in both late bands, matching the screen's
estimability rule and allowing a comparison on identical seeds.

Save per-seed mean error, repeated-seed bias and Monte Carlo SE, RMSE,
coverage of 90% credible intervals with Wilson 95% intervals, interval
width, and posterior SD of log band-average HR. Paired FoI/no-FoI
contrasts include mean/absolute error changes and precision ratios with
Monte Carlo uncertainty. A further seed-paired contrast compares these
FoI benefits between oldest-first and random vaccination, rather than
assuming targeting is responsible for any improvement seen in both arms.
Separate repeated-seed uncertainty from MCMC
error. Weekly fitted-case summaries are in-sample expected-mean checks;
their intervals are not predictive intervals.

Reporting dates, imperfect censoring, band averaging, reconstructed FoI
uncertainty and limited exposure overlap still constrain inference. A
20-seed result does not establish a general model default.

An informative sparse example is random-vaccination seed 12026: its
waning/no-waning runs have identical Stan inputs, person-time and retained
case counts (64 cases, one vaccinated, none vaccinated from day 90),
despite different late VE truths. Its late Bayesian estimates therefore
cannot supply an empirical distinction between those truths. Both runs
remain in the primary comparison and are flagged by their case counts.

## Reproduction and retained files

Run from the package root with the original MF-06 checkpoints available.
No simulator is needed for this stage. Install the package dependencies,
`pkgload`, `cmdstanr`, `posterior`, `ggplot2`, `scales` and `jsonlite`,
and configure a working CmdStan installation. This run uses R 4.5.2,
cmdstanr 0.9.0 and CmdStan 2.37.0.

```sh
export MF06_SIMULATIONS="$PWD/dev/results/2026-12-07_10_targeted_vaccination"
export SURVIVER_CHECKS_OUT="$PWD/dev/results/2026-12-07_11_bayesian_targeted"
MF06_BAYES_STAGE=prepare Rscript --vanilla -e 'source("dev/checks/2026-12-07_11_bayesian_targeted.R")'
Rscript --vanilla dev/checks/2026-12-07_11_bayesian_targeted_test.R
MF06_BAYES_STAGE=compile Rscript --vanilla -e 'source("dev/checks/2026-12-07_11_bayesian_targeted.R")'
MF06_BAYES_STAGE=fit Rscript --vanilla -e 'source("dev/checks/2026-12-07_11_bayesian_targeted.R")'
Rscript --vanilla dev/checks/2026-12-07_11_bayesian_targeted_report.R
```

Use a fresh output directory if changing scientific inputs. Manifests
guard the simulation files, data-preparation sources, priors, sampling
plan, Stan source and fitting script. Existing completed fits resume.
`MF06_BAYES_SHARD=1..N` with `MF06_BAYES_SHARDS=N` selects disjoint
datasets; `MF06_BAYES_MODELS` selects comma-separated model names. The
actual sweep uses a dynamic two-worker queue and an additional worker on
disjoint later datasets, with four chains per fit. Completed later fits
are reused when the main queue reaches them.

After a benchmark, later fits use the same Stan source compiled with
`stanc --O1`; the compiler change affects execution and floating-point
trajectories, not the posterior target. Earlier completed fits and their
attempts are retained. `compiler-note.json` records the binary hashes,
switch time and fits completed beforehand; chain CSV headers also record
the flags. The diagonal metric and numerical retry rules are unchanged.
Elapsed runtimes are provenance rather than a controlled speed comparison
between statistical models.
For a fresh run, the optional optimisation can be enabled after the
compile stage and before sampling:

```r
Sys.setenv(MF06_BAYES_STAGE = "functions")
source("dev/checks/2026-12-07_11_bayesian_targeted.R")
cmdstanr::cmdstan_model(
  file.path(root, "model", "ve_calendar_age.stan"),
  force_recompile = TRUE, stanc_options = list(O1 = TRUE),
  cpp_options = list(stan_cpp_optims = TRUE, PRECOMPILED_HEADERS = FALSE))
```

Large posterior draws, raw chain CSVs, per-attempt diagnostics and
restartable fit records remain under the ignored local output directory.
Shared results contain per-seed band estimates, repeated-seed summaries,
paired contrasts, input audits, numerical diagnostics, representative
traces, compressed daily summaries, figures, settings and hashes. Results
from this stage do not overwrite the initial screen or packaged references.
