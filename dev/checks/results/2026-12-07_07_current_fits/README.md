# Current model fits reproduced: 2026-12-07

MF-01 is complete. Both seven-day-censored fits reproduced the saved VE
summaries and expected-case means at stored precision. The known late
waning underestimate remains. See
[lab-notebook entry 13](../../../../vignettes/articles/lab-notebook.Rmd#e13)
for methods, results and interpretation, and the
[project checklist](../../../model-fitting-checklist.md) for progress.

## Saved results

| File | Contents |
|---|---|
| `diagnostics.csv` | Counts, sampler diagnostics, descriptive VE errors and comparison with the reference |
| `bands.csv` | VE summaries, vaccinated case counts and person-time by time-since-vaccination range |
| `case_totals.csv` | Observed and posterior mean expected cases by scenario and vaccination status |
| `ve.csv` | Daily VE medians, 90% credible limits and known truth, including the unsupported first week |
| `expected.csv` | Daily observed and expected cases, with 90% intervals for the expected count |
| `fit_summaries.rds` | Both fitted posterior summaries, parameter/chain diagnostics and settings |
| `run_manifest.rds` | Run settings, versions and checksums of model code, R functions, datasets and reference fits |
| `run_settings.txt` | Readable settings, package versions, input checksums and R session information |

Exclude days 1–7 when interpreting VE. Band estimates are means of daily
posterior medians; pointwise interval inclusion across days is not
repeated-simulation coverage. Expected-count intervals are not predictive
intervals for observations.

Figures are saved with the date prefix `2026-12-07_07_` under
[`vignettes/articles/figures/`](../../../../vignettes/articles/figures/):
[VE versus truth](../../../../vignettes/articles/figures/2026-12-07_07_ve_vs_truth.png),
[observed versus expected cases](../../../../vignettes/articles/figures/2026-12-07_07_observed_vs_expected.png),
[waning traces](../../../../vignettes/articles/figures/2026-12-07_07_traces_waning.png),
and [no-waning traces](../../../../vignettes/articles/figures/2026-12-07_07_traces_no_waning.png).

## Reproducing the run

From the package root, with the package's fitting dependencies and CmdStan
available:

```sh
SURVIVER_CHECKS_OUT="$PWD/dev/results/2026-12-07_07_current_fits" \
  VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
  Rscript --vanilla dev/checks/2026-12-07_07_current_fits.R
```

Use an empty output folder for a new sampling run. Without
`SURVIVER_CHECKS_OUT`, outputs go to a temporary folder, following the
project's check-script convention. The script loads the current checkout
with `devtools` when available; otherwise it installs the checkout into
an isolated library within the output folder. Model compilation files
also stay within that folder.

The local full run under `dev/results/2026-12-07_07_current_fits/` includes
the raw four-chain CSVs and `stan_data.rds` for each scenario. That folder
is ignored by Git because it includes large sampling files and a local
package installation. These compact summaries and the dated figures are
available to add to version control and share with Cathal. Raw chains can
be regenerated or shared separately if needed.

To reopen the retained waning fit in R:

```r
csv <- list.files("dev/results/2026-12-07_07_current_fits/waning/draws",
                  pattern = "[.]csv$", full.names = TRUE)
fit <- cmdstanr::as_cmdstan_fit(csv)
```

To regenerate summaries and plots from a completed run, set
`SURVIVER_REUSE_FITS=1` when running the same script. The script verifies
that inputs, settings and versions match the saved manifest. The final
summary refresh for this run completed successfully without repeating
sampling; its local log is `summary_refresh.log`.

The script writes all new outputs into the run folder and leaves
`inst/extdata/ve_fits.rds` unchanged. After a new run, copy the compact
summary files into this results folder and the four plots into the
lab-notebook figures folder if they should become a shared reference.
