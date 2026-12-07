# Weekly calendar transmission comparison: 2026-12-07

MF-02 is complete. The optional `"calendar"` model was fitted on exactly
the same seven-day-censored cells and original Stan inputs as MF-01.
Mean VE error from day 90 changes from −21.4 to −10.1 percentage points
in the waning example and from +6.2 to +7.8 in the no-waning example.
Both final weekly fits have zero divergences and maximum R-hat below
1.006. Prior sensitivity and replicated validation remain to be done.

See [lab-notebook entry 14](../../../../vignettes/articles/lab-notebook.Rmd#e14)
for the model, comparison and limitations, and the
[checklist](../../../model-fitting-checklist.md) for progress.

## Saved records

| File | Contents |
|---|---|
| `metrics.csv` | Paired VE error, interval width, pointwise inclusion and in-sample case deviance for all four fits |
| `diagnostics.csv` | Original/current diagnostic fields, case counts, sampler summaries and numerical identity checks |
| `bands.csv` | VE summaries and vaccinated cases/person-days by time-since-vaccination range |
| `case_totals.csv` | Observed and posterior mean expected totals by model, scenario and vaccination status |
| `ve.csv` | Daily posterior VE summaries and truth for both models/scenarios, including the unsupported first week |
| `expected.csv` | Daily observed and expected cases, with 90% intervals for expected counts |
| `calendar.csv` | Weekly posterior log-transmission summaries and constant-model comparator |
| `comparison.rds` | Both-model posterior/parameter/chain summaries and settings, organised by scenario |
| `baseline_*_stan_data.rds` | Exact MF-01 data objects, copied from the retained baseline run |
| `calendar_*_stan_data.rds` | Exact new-model data objects; all original fields match the baseline |
| `run_manifest.rds` | Input hashes, analysis-script hash, settings and versions |
| `run_settings.txt` | Readable run settings, input hashes and R session information |
| `pilot_waning_diagnostics.csv` | Diagnostics of the initial waning fit at `adapt_delta = 0.95` (7 divergences) |
| `package_checks.log` | Successful full package test run and documentation generation |
| `calendar_model_used.stan` | Exact original Stan source, archived during MF-03 before extending prior configurability |

Use `metrics.csv` for paired performance measures; `diagnostics.csv`
also retains historical fields that are absent from some models. Timing
is not compared, and elapsed time is missing for the resumed waning fit.
The final weekly fits use `adapt_delta = 0.99`; the constant comparators
retain their successful MF-01 runs at 0.95. Priors and data are identical
apart from the new calendar component and its indices.

Exclude VE days 1–7 from interpretation. Interval inclusion across days
is not repeated-simulation coverage. Case deviance is in sample and
unadjusted for complexity; expected-count intervals are not predictive
intervals for observations. These results concern one outbreak per
scenario.

Five figures are saved under
[`vignettes/articles/figures/`](../../../../vignettes/articles/figures/):
[VE comparison](../../../../vignettes/articles/figures/2026-12-07_08_ve_comparison.png),
[case comparison](../../../../vignettes/articles/figures/2026-12-07_08_case_comparison.png),
[calendar scaling](../../../../vignettes/articles/figures/2026-12-07_08_calendar_transmission.png),
[waning traces](../../../../vignettes/articles/figures/2026-12-07_08_traces_waning.png),
and [no-waning traces](../../../../vignettes/articles/figures/2026-12-07_08_traces_no_waning.png).

## Reproducing the comparison

From the package root, with the package's fitting dependencies and CmdStan
available, choose an empty output folder:

```sh
SURVIVER_CHECKS_OUT="$PWD/dev/results/2026-12-07_08_calendar/new_run" \
  VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
  Rscript --vanilla -e 'source("dev/checks/2026-12-07_08_calendar.R")'
```

The script installs the current checkout into an isolated run library,
verifies equality with the archived MF-01 inputs, reuses the fixed MF-01
posterior summaries, and samples the weekly model for both scenarios.
It defaults to seven-day bins and `adapt_delta = 0.99`. Set
`SURVIVER_ADAPT_DELTA=0.95` with a separate output folder to reproduce the
initial sampling-control setting. The optional calendar model does not
change the package-wide sampler default; the public example supplies
`adapt_delta = 0.99` explicitly.

Raw final chains are retained locally under
`dev/results/2026-12-07_08_calendar/tuned/`, which is ignored by Git along
with local libraries and compilation files. The initial waning pilot at
0.95 is in the parent run folder. The final local log is
`tuned/resumed_run.log`; completed waning chains were reused after fixing
the reporting script, and the no-waning scenario was then fitted.

To resume a saved run, set `SURVIVER_REUSE_FITS=1` and point
`SURVIVER_CHECKS_OUT` at it. Scientific-input hashes, settings, versions
and exact prepared inputs are checked before reusing completed chains;
missing scenarios are sampled. For a complete run this regenerates only
the summaries and figures. Reporting-script changes are recorded by
their own hash and can be made without invalidating unchanged fitted
model inputs. To inspect raw chains directly, use
`cmdstanr::as_cmdstan_fit()` on the four CSVs in a scenario's `draws/`
folder.

New outputs are written into the chosen run folder. Copy compact results
and dated figures into their shared project locations after checking
them. Kylie's packaged reference and the saved MF-01 results are not
overwritten.

During MF-03 the calendar model's prior constants were made configurable,
with the same defaults. `calendar_model_used.stan` preserves the exact
source for this MF-02 comparison and matches its recorded model checksum.
