# MF-04/MF-05: calendar variation and censoring

Completed 2026-12-13. **All 240 fits passed final numerical checks**, using
the 40 saved random-vaccination simulations. The full comparison ran
locally. A portable Slurm workflow is also prepared for reproduction;
no cluster jobs have been submitted here. MF-04 is complete for this
20-seed-per-scenario design. MF-05's requested observed-window comparison
is complete; its infection-truth/oracle arm remains pending.

## Results

Every setting has 20 simulations. Errors and widths below are percentage
points; coverage is for a **90% posterior interval**. Band estimates and
truth use vaccinated-person-time weights, calculated within each draw.

Primary model comparison, **seven-day censoring, day 90 onward**:

| Scenario | Model | Mean error (Monte Carlo SE) | RMSE | Coverage | Median interval width |
|---|---|---:|---:|---:|---:|
| Waning | Constant | −12.9 (4.3) | 22.8 | 11/20 | 39.6 |
| Waning | Weekly | −7.5 (4.1) | 19.5 | 16/20 | 38.4 |
| No waning | Constant | −5.8 (1.6) | 9.2 | 17/20 | 26.8 |
| No waning | Weekly | −3.4 (1.5) | 7.3 | 17/20 | 23.5 |

Weekly-minus-constant late mean-error changes are **+5.40 points
(Monte Carlo SE 0.71)** with waning and **+2.45 (0.42)** without waning.
Mean absolute error decreases by 3.89 (SE 0.90) / 1.78 (0.56) points.
Median paired interval-width ratios are 0.978 / 0.893. The late-bias
benefit persists among the 19 simulations per scenario with late cases:
waning errors −16.0 / −10.3, no-waning errors −5.6 / −3.0 points
(constant / weekly). All 20 remain in the primary summaries.

Late coverage estimates are imprecise: the Wilson 95% interval is
58–92% for 16/20, and 64–95% for 17/20. Coverage and bias remain
problematic earlier. At seven-day censoring, **day-15-onward** mean errors
are −11.5 / −9.2 points with waning and −9.7 / −8.3 without waning;
coverage is only 4/20 / 9/20 and 3/20 / 4/20, respectively. Day 15–29
coverage is 5/20 with waning and 3/20 without waning for both models.
Numerical convergence does not resolve this lack of calibration.

Censoring comparison on the **same day-15-onward target**:

| Scenario | Model | Error: 0 days | Error: 7 days | Error: 14 days | Coverage: 0 / 7 / 14 days |
|---|---|---:|---:|---:|---|
| Waning | Constant | −14.0 | −11.5 | −9.2 | 3 / 4 / 8 of 20 |
| Waning | Weekly | −11.7 | −9.2 | −6.9 | 4 / 9 / 10 of 20 |
| No waning | Constant | −11.9 | −9.7 | −7.4 | 3 / 3 / 8 of 20 |
| No waning | Weekly | −10.5 | −8.3 | −6.1 | 3 / 4 / 11 of 20 |

Relative to seven days, fourteen days changes mean day-15-onward error
by +2.27 (SE 0.25) / +2.33 (0.18) points with waning, and +2.27 (0.18) /
+2.20 (0.18) without waning (constant / weekly). In the weekly model,
day-90-onward mean errors at 0/7/14 days are −8.0 / −7.5 / −7.9 points
with waning and −5.3 / −3.4 / −3.3 without waning. Fourteen versus seven
days changes those late errors by only −0.38 (SE 0.19) / +0.08 (0.30)
points. There is no consistent additional late improvement.

Fourteen days discards more reported cases: median censored people are
25 versus 57.5 with waning and 24.5 versus 47.5 without waning (7 / 14
days). Median late vaccinated cases are 54 (range 0–124) with waning and
8.5 (0–21) without waning, identical across windows. One simulation in
each scenario has no late cases; six no-waning simulations have no cases
from day 120. These periods remain explicitly flagged and are not dropped.

**Decision:** retain weekly calendar adjustment as the stronger candidate
in this random-vaccination design, while recognising residual bias and
undercoverage. Keep seven-day censoring as the reference for continuity
and fourteen days as a sensitivity analysis pending infection-truth and
reporting-delay checks. This is not a finding that seven days is optimal:
fourteen days improves the observed day-15-onward recovery here, but the
saved tables cannot distinguish removal of pre-vaccination infections
from loss of genuine post-vaccination infections. The primary comparison
does not validate the current model as generally unbiased or calibrated.
Package defaults are unchanged.

Final diagnostics: maximum R-hat **1.009945**, minimum bulk/tail ESS
**422.7 / 417.5**, minimum E-BFMI **0.662**, zero retained divergences or
treedepth hits. Of 240 fits, 227 passed their first attempt, ten their
second and three their third; there are **zero final fitting failures**.
Worst-R-hat traces in each scenario/model group were inspected. The full
report's denominator/target checks, standalone transfer checks and
rejection of a deliberately mismatched fit hash all passed. The original
packaged reference fit remains unchanged (MD5
`6aedff72d4c4a79e5fba8734e71e4e29`).

Evidence: [per-fit band estimates](estimates.csv),
[group summaries including Monte Carlo uncertainty](summary.csv),
[paired model contrasts](model_contrasts.csv),
[paired censoring contrasts](censor_contrasts.csv),
[final diagnostics](diagnostics.csv), [all numerical attempts](attempts.csv),
[input/case audits](input-audit.csv), [full report validation](final-report.log),
[provenance rejection check](report-provenance-test.log),
[bias](bias.png), [coverage](coverage.png), [width](width.png),
and [trace checks](traces.png). Every multi-panel plot has panel letters.
Raw chains and compact posterior checkpoints remain in
`dev/results/2026-12-13_12_mf04_mf05/bundle/` (ignored by Git).

## Comparison fixed before fitting

Reuse the **40 saved random, single-dose vaccination simulations** from
MF-06: seeds `2026 + 1000*(0:19)`, waning/no-waning VE, 20 per scenario.
No simulated datasets are replaced or regenerated. These campaigns use
the MF-06 single-dose random control, rather than the older simulator's
legacy revaccination eligibility.

Fit each dataset six ways: constant-transmission or weekly calendar
model × 0-, 7- or 14-day report-based censoring: **240 fits**. The
MF-04 primary comparison is weekly minus constant at seven-day censoring;
the other windows assess MF-05. Both models retain the same POLYMOD FoI
offset, reconstructed from the full reported-case population before
censoring, with duration 7, reporting shift 2, lag 1 and theta 0.

The constant model has a constant transmission *scaling* multiplying a
time-varying FoI. Both use a daily non-centred VE random walk. The weekly
model adds the MF-03 sum-to-zero calendar random walk. This comparison
uses the original package specifications, with **no additional age
calibration coefficients**; MF-06's age-calibrated fits are not reused.
Priors are initial log-HR Normal(−1, 1), half-normal SD scales 0.5 for
the VE and calendar walks, and log baseline Normal(0, 2). The weekly
calendar bins start on day 1 and span seven study days.

## Censoring and supported periods

At window k, censor a person's follow-up at vaccination if they are
reported 1–k days afterwards **and by the 180-day study end**. Window 0
does not apply this censoring. The study-end condition prevents the
14-day arm using future reports. Days 1–k are excluded from interpretation
for that arm; finite smoothed posteriors there are not treated as data
recovery results.

The primary cross-window comparison starts at **day 15**. Audits verify
that unvaccinated cells and vaccinated cells after day 14 have identical
cases, person-time and FoI under all windows, in every simulation.
Anyone whose follow-up changes was reported within 14 days of vaccination
and would have exited before day 15 anyway. Differences in later fits
therefore propagate through the joint model and smoothing, rather than
through different late event counts. Band weights and truth from day 15
are identical across windows.

Common bands are 15–29, 30–44, 45–59, 60–89, 90–119 and 120+, plus
combined 15+ and 90+ summaries. Early 1–7 and 8–14 summaries are retained
with explicit support flags and excluded from cross-window scoring.

This is the requested **observable-window comparison**. The MF-05
infection-truth/oracle arm remains pending; the saved observation tables
do not contain the infection histories needed to identify which removed
cases were infected before vaccination.

## Fitting and checks

The compact Stan model in `dev/checks/models/ve_mf04_mf05.stan` has exactly
the parameter-dependent likelihood and priors of the package's constant
and weekly models. For each calendar bin and vaccination-day bin, sum
person-time × FoI into an exposure matrix. With the unvaccinated vaccine
effect set to zero, its log likelihood, up to constants, is:

```
dot(Y_calendar, log_beta_calendar) + dot(Y_vax, log_HR_effect)
  - dot(exp(log_beta_calendar), exposure * exp(log_HR_effect))
```

For the constant model the matrix has one calendar row and there are no
calendar innovations or calendar SD parameters. For the weekly model
there are 26 rows. The preflight compares these likelihoods against the
original cells in 240 tests, including all three censoring windows and
sparse outbreaks, and checks weighted posterior summaries and bundle
relocation. The seven-day audits match all 40 saved MF-06 references.

Initial fits use four chains, 1,000 warm-up plus 1,000 retained iterations,
delta 0.995 and maximum treedepth 12. Numerical retries retain the same
data/model/priors: 2,000/1,000, delta 0.999/depth 13, then 2,000/2,000,
delta 0.999/depth 14. Require R-hat <1.01, bulk/tail ESS ≥400, no
divergences/depth hits and minimum E-BFMI ≥0.3. All attempts are retained.
Final numerical failures remain visible and are excluded from reliable
paired comparisons, with denominators explicit.

Use draw-level vaccinated-person-time-weighted VE averages, then derive
their median and 90% interval. Compare against identically weighted
true VE. Report repeated-seed mean error and Monte Carlo SE, RMSE,
coverage with Wilson 95% intervals, interval width, failures and case
counts. Weekly-minus-constant and censoring-minus-seven-day differences
are paired within simulation. Coverage across days in one curve is not
used as repeated-simulation coverage.

Zero-case periods remain in the Bayesian analysis and are flagged as
weakly informed. Reporting delay, remaining censoring bias, the fixed
FoI approximation and the original analysis risk-set convention remain
limitations. No package defaults or packaged reference fits are changed.

## Local reproduction

From the package root, with the original MF-06 simulation checkpoints:

```sh
Rscript --vanilla dev/checks/2026-12-13_12_mf04_mf05.R prepare /path/to/new-bundle
Rscript --vanilla dev/checks/2026-12-13_12_mf04_mf05_test.R /path/to/new-bundle
Rscript --vanilla /path/to/new-bundle/run.R compile /path/to/new-bundle
Rscript --vanilla /path/to/new-bundle/run.R fit /path/to/new-bundle 1
Rscript --vanilla /path/to/new-bundle/run.R status /path/to/new-bundle
Rscript --vanilla /path/to/new-bundle/report.R /path/to/new-bundle
```

Set `MF45_SIMULATIONS` if the saved simulations are elsewhere. Preparation
requires the package and `pkgload`; fitting requires `cmdstanr`,
`posterior` and `jsonlite`, plus working CmdStan/C++ tools. Reporting also
requires `ggplot2` and `scales`. The local pilot uses R 4.5.2 and CmdStan
2.37.0. Every fit records its actual versions, allowing mixed pilot and
cluster results to be identified. Hardware timing is for planning, not
a controlled comparison of model speed.

## Slurm instructions

The [transfer bundle](mf04-mf05-slurm.tar.gz) contains the model, runner, reporter, design, all
prepared inputs and truths, validation fixtures and Slurm scripts. It
does not require HERMES, the package checkout or the original simulation
files to fit/report. Portable content hashes reject changed inputs.
The archive contains no completed fits: submission is an optional clean
reproduction of all 240 fits, rather than a required outstanding run.
Its standalone preflight passed after extraction to a separate directory.

1. Copy the supplied archive to a shared cluster directory and extract it.
2. Load your usual R/CmdStan environment. If modules are needed inside
   batch jobs, adapt `slurm/cluster-setup.example.sh` and export
   `MF45_CLUSTER_SETUP=/absolute/shared/path/to/your/setup.sh`.
3. From the extracted directory, submit:

```sh
bash slurm/submit.sh
# If your site requires these, add your actual account/partition:
# bash slurm/submit.sh --account=YOUR_ACCOUNT --partition=YOUR_PARTITION
```

The helper submits a compile job, a dependent array of 240 tasks and a
report job. Array tasks request four CPUs, 4 GB RAM and one hour; the
default concurrency cap is eight tasks (32 CPUs). Set
`MF45_MAX_CONCURRENT=4`, for example, to cap usage at 16 CPUs. Choose the
same compatible partition/node environment for compilation and fitting.
The Mac executable is excluded; the model is compiled on the cluster.

Completed matching results are reused. Interrupted jobs leave their raw
attempts intact and can be resubmitted into new run directories. Numerical
failures need review rather than repeatedly rerunning unchanged settings.
The report runs after the array finishes even if some tasks fail, and
lists missing/unreliable jobs. A partial report is labelled explicitly.
The script has been tested with a mock scheduler; actual cluster modules,
account and partition remain site-specific.

The report job creates **`mf04-mf05-return.tar.gz`**, containing compact
fit results, reports and manifests. Download it and extract it into the
original local bundle directory, then run `Rscript report.R <bundle>`
there if needed. Large raw chains remain on the cluster for follow-up.
The returned compiler record and per-fit versions retain platform details.

## Pilot

Predefined pilot: seeds 2026 and 12026 in each scenario, all six settings
(24 fits). This covers an ordinary outbreak and a sparse one. All 24
passed: 19 first attempts and five second attempts. This is a pipeline
and timing check, with only two seeds per scenario; it does not establish
model superiority or a preferred censoring window. The full 20-seed
results, including all pilot fits, are recorded above.

## Subsequent MF-05 completion

Later on 2026-12-13, infection histories were recovered for all 40 datasets
and both infection-based oracle comparisons completed. See the
[MF-05 completion report](../2026-12-13_13_infection_censoring/README.md)
for the measured case-removal trade-off, recommendation and remaining
model limitations. The results above retain the original observed-window
experiment as recorded before that follow-up.
