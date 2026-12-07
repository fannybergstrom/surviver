# Prior and calendar-resolution sensitivity: 2026-12-07

MF-03 is complete. All 16 fits passed their post-warm-up diagnostic checks
on the first attempt. The tested prior changes and daily/weekly resolution
choices have modest effects on time-band VE estimates in these two
datasets. The weekly reference is the provisional primary calendar model
for MF-04, with initial-mean-zero and matched-daily sensitivity arms.

See [lab-notebook entry 15](../../../../vignettes/articles/lab-notebook.Rmd#e15)
and the [project checklist](../../../model-fitting-checklist.md).
The design below was fixed before running the grid.

## Results

| Calendar specification | Waning: mean error from day 90 (pp) | No waning: mean error from day 90 (pp) |
|---|---:|---:|
| Weekly reference | −10.92 | +7.98 |
| Daily, matched increments | −10.00 | +7.74 |
| Daily, unscaled prior | −10.17 | +7.90 |

Across the five weekly prior alternatives, the largest absolute changes
in averages of daily VE medians within the pre-specified time bands
were 1.34 percentage points (waning) and 1.04 (no waning). Matched daily
effects changed these averages by at most 1.29 / 0.52 points; unscaled
daily effects by at most 1.10 / 0.85. These are differences in band
averages, not bounds on every individual day's difference.

The largest R-hat was 1.00777, minimum bulk ESS 744, minimum tail ESS
540 and minimum chain E-BFMI 0.741. No retained sampling transitions
diverged or hit maximum treedepth. All worst-R-hat trace plots showed
overlapping chains without obvious drift. No numerical retries were
needed. Daily runs had longer and more variable warm-up; their recorded
wall times are descriptive because the two scenario jobs overlapped.

Typical Monte Carlo standard errors of daily medians were about
0.30–0.34 percentage points (waning) and 0.17–0.19 (no waning), with
larger errors late in follow-up. Small differences should therefore be
interpreted at this numerical precision. The weekly reference was
refitted with the same prior model through the configurable implementation
and stricter controls; it differs slightly from MF-02's saved draw summary.
`weekly_refit_vs_mf02.csv` records that comparison. The original results
and original Stan source are preserved.

Late uncertainty remains substantial. Across weekly prior settings, the
mean 90% interval width from day 120 is 136–146 percentage points in
the waning scenario and 58–62 in the no-waning scenario. There are only
13 / 0 vaccinated cases in that range, respectively. These sensitivity
checks do not resolve the late error or make days 1–7 estimable.

## Specification for replicated validation

Use the weekly reference as the provisional primary calendar specification
for MF-04: Normal(−1, 1) initial log-HR, half-normal scales 0.5 for both
step SDs, four chains, 1,000 warm-up plus 1,000 sampling iterations,
`adapt_delta = 0.995` and maximum treedepth 12. Its stability across the
tested settings and lower calendar dimension (26 versus 180 bins) support
this choice for validation. Initial mean 0 and matched-daily effects remain
useful sensitivity arms. No specification is declared optimal from one
outbreak per scenario, and the package-wide default is unchanged.

[`mf04_candidate.json`](mf04_candidate.json) records this working
specification. An explicit fit seed should be recorded for each replicate;
this study used 42. MF-04 remains to be run.

## Saved outputs

| File | Contents |
|---|---|
| `design.csv` | The eight pre-specified prior/resolution configurations |
| `metrics.csv` | VE error, interval width/inclusion, median MCSE and in-sample case deviance |
| `diagnostics.csv`, `attempts.csv` | All 16 selected-fit diagnostics and the complete numerical-attempt record |
| `changes_from_weekly.csv` | Pointwise/RMS shifts from the fresh weekly reference, plus a descriptive combined MCSE |
| `bands.csv`, `band_changes_from_weekly.csv` | Band estimates, cases/person-time and changes relative to weekly reference |
| `ve.csv`, `expected.csv`, `calendar.csv` | Daily VE summaries/MCSE, grouped case expectations and calendar effects |
| `weekly_refit_vs_mf02.csv` | Numerical differences from the older MF-02 weekly summaries |
| `sensitivity_results.rds` | Compact posterior, parameter, chain, trace and setting summaries for all 16 fits |
| `inputs/` | Exact prepared inputs including priors for every scenario/configuration |
| `*_manifest.rds`, `*_run_settings.txt` | Input/code hashes, design, sampler plan, versions and R sessions |
| `calendar_model_used.stan` | Exact model source used in this analysis |
| `preflight.log`, `package_checks.log` | Calculation checks, full package tests and documentation generation |

Figures: [daily versus weekly](../../../../vignettes/articles/figures/2026-12-07_09_calendar_resolution.png),
[prior sensitivity](../../../../vignettes/articles/figures/2026-12-07_09_prior_sensitivity.png),
[band changes](../../../../vignettes/articles/figures/2026-12-07_09_band_sensitivity.png),
[waning traces](../../../../vignettes/articles/figures/2026-12-07_09_traces_waning.png),
and [no-waning traces](../../../../vignettes/articles/figures/2026-12-07_09_traces_no_waning.png).

## Design

Each of eight configurations is fitted to the waning and no-waning
datasets. Every comparison retains the MF-01/MF-02 person-time, reported
events, seven-day censoring and FoI offsets. A weekly reference is refitted
through the configurable-prior implementation, rather than assuming that
saved draws from the earlier compiled model can be reused.

| Configuration | Calendar bins | Initial log-HR prior | VE step-SD prior | Calendar step-SD prior |
|---|---|---|---|---|
| Weekly reference | 7 days | Normal(−1, 1) | Half-normal(0, 0.5) | Half-normal(0, 0.5) |
| Initial mean 0 | 7 days | Normal(0, 1) | Reference | Reference |
| VE tighter | 7 days | Reference | Half-normal(0, 0.25) | Reference |
| VE wider | 7 days | Reference | Half-normal(0, 1) | Reference |
| Calendar tighter | 7 days | Reference | Reference | Half-normal(0, 0.25) |
| Calendar wider | 7 days | Reference | Reference | Half-normal(0, 1) |
| Daily, matched increments | 1 day | Reference | Reference | Half-normal(0, 0.5 / √7) |
| Daily, unscaled | 1 day | Reference | Reference | Half-normal(0, 0.5) |

Normal entries use mean and standard deviation; half-normal entries use
the parent-normal scale. The initial prior anchors the log-hazard-ratio random walk;
mean 0 centres it at no effect on the log-hazard scale. It does not fix VE
at zero. Random-walk step standard deviations remain estimated parameters.
The overall `log_beta ~ normal(0, 2)` prior and the prior families are
held fixed. This is a focused sensitivity check, not a full factorial
study or a comparison of every prior family.

Seven independent daily increments have conditional standard deviation
√7 times the daily step SD. Dividing its half-normal prior scale by √7
therefore matches the prior scale of seven-day increments to the weekly
reference. The within-week processes still differ. The unscaled daily
comparison deliberately changes both resolution and the implied
seven-day roughness prior.

## Fitting and numerical checks

Initial fits use four chains, 1,000 warm-up plus 1,000 sampling iterations
per chain, seed 42, `adapt_delta = 0.995` and maximum treedepth 12.
Pre-specified post-warm-up numerical criteria are maximum R-hat < 1.01, minimum bulk
and tail ESS ≥ 400, zero divergences and maximum-treedepth hits, and
minimum chain E-BFMI ≥ 0.3. A failed fit is retained and retried with
`adapt_delta = 0.999`, 2,000 warm-up iterations and maximum treedepth 13;
a further failure allows 2,000 sampling iterations and treedepth 14.
Actual controls and all attempts are recorded. Model priors/data do not
change during numerical retries.

The analysis records Monte Carlo standard errors of daily VE medians and
examines the trace of the parameter with the highest R-hat in each fit.
Comparisons exclude VE days 1–7. Late estimates are assessed alongside
their sparse case counts and interval widths. Pointwise interval inclusion
across days is not repeated-simulation coverage, and case deviance is an
in-sample measure unadjusted for complexity.

## Reproduction

From the package root, choose an empty run folder and run:

```sh
SURVIVER_CHECKS_OUT="$PWD/dev/results/2026-12-07_09_prior_sensitivity/new_run" \
  VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
  Rscript --vanilla -e 'source("dev/checks/2026-12-07_09_prior_sensitivity.R")'
```

The default stage fits both scenarios and creates the combined report.
Set `SURVIVER_STAGE=fit` and `SURVIVER_SCENARIO=waning` or `no_waning`
to run scenarios independently with separate libraries, compilation
caches, manifests and fit folders. Set `SURVIVER_STAGE=report` to combine
completed runs, or `SURVIVER_REUSE_FITS=1` to resume matching fitted
chains. Scientific-input hashes, design, versions and sampling plans are
checked before reuse. The reporting-script hash is recorded separately.

The fitting script installs the current checkout into isolated run
libraries. All raw chains and local libraries remain under the
Git-ignored `dev/results/` folder. Compact results and checked figures
are copied into shared project locations after completion.

`calendar_model_used.stan` preserves the exact model source for this
analysis. Earlier MF-02 model source and results are retained separately.
