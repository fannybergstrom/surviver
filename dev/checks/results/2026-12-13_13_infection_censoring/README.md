# MF-05: infection-history censoring comparison

Completed 2026-12-13. **MF-05 is complete for the specified 40-simulation
comparison.** All replays exactly match the saved observations and
parameters. All **160 new fits passed**, giving **400 reliable fits**
across five rules and two models, including the 240 unchanged observed-window
fits. Their input/code and result hashes were checked before reporting.
Complete infection-event histories and report-source links are saved.

## Results and decision

**Keep seven-day censoring as the reference and fourteen days as a
sensitivity analysis.** Seven days captures about 91% of prior-origin
reports while losing substantially fewer genuine post-vaccination reports.
Its weekly-model recovery is close to the report-source oracle. Fourteen
days catches all prior-origin reports here, but additionally discards many
genuine cases; its improved bias score is not evidence of more accurate
identification of prior infections. Neither oracle resolves residual VE
bias or low coverage. Package defaults remain unchanged; investigate
reporting delay and other model mismatch under MF-08 rather than treating
censoring as a complete correction.

Use **day 15 onward for comparisons across rules**, with 90+ shown
separately. Never interpret a window rule's first k days. This common
reporting period is not a claim that bias disappears after day 14; earlier
parts of the supported period remain especially poorly calibrated.

Classification rates below are **means across 20 seeds**, not pooled-person
estimates. Parentheses give Monte Carlo SEs in percentage points.

| Scenario | Rule | Prior-origin reports caught | Genuine post-vaccination reports discarded |
|---|---|---:|---:|
| Waning | 7 days | 90.5% (1.5) | 2.3% (0.3) |
| Waning | 14 days | 100% (0) | 12.9% (1.0) |
| Waning | All prior infections | 100% (0) | 8.5% (0.9) |
| No waning | 7 days | 91.1% (1.4) | 5.1% (0.5) |
| No waning | 14 days | 100% (0) | 25.0% (1.7) |
| No waning | All prior infections | 100% (0) | 13.6% (1.3) |

The report-source oracle catches 100% and discards 0% by construction;
no censoring catches 0% and discards 0%. All these seed-level rates have
20 nonzero denominators. Across the 40 datasets, extending seven to
fourteen days catches **84 additional prior-origin reports** while
discarding **963 additional genuine post-vaccination reports**. Pooled
counts are descriptive; inference still uses 20 simulations per scenario.
Every report-source-oracle case is also selected by fourteen days, and
all additional fourteen-day cases are genuine post-vaccination reports.

Mean **day-15-onward VE error**, in percentage points, using the same
uncensored-reference target weights for all rules:

| Scenario / model | 0 days | 7 days | 14 days | Report-source oracle | All-prior oracle |
|---|---:|---:|---:|---:|---:|
| Waning / constant | −14.0 | −11.5 | −9.2 | −11.6 | −8.9 |
| Waning / weekly | −11.7 | −9.2 | −6.9 | −9.2 | −6.9 |
| No waning / constant | −11.9 | −9.7 | −7.4 | −9.9 | −8.3 |
| No waning / weekly | −10.5 | −8.3 | −6.1 | −8.5 | −7.0 |

In weekly models, report-source-oracle minus seven-day error changes are
**+0.03 points (MC SE 0.18)** with waning and **−0.22 (0.12)** without
waning. Median paired interval-width ratios are 1.004 / 1.012. Day-90-onward
changes are +0.72 (0.56) / −0.18 (0.17) points. Thus perfect identification
of prior-origin reports makes little difference to the main comparison
against seven days, and does not resolve its remaining error.

Fourteen days versus the report-source oracle raises weekly day-15-onward
VE by **2.30 points (MC SE 0.27)** with waning and **2.41 (0.23)** without
waning. Those rules remove the same prior-origin reports; their data
difference is the additional genuine cases and their pre-report follow-up
removed by fourteen days. Its closer mean estimate therefore accompanies
extra outcome-based exclusions, not improved prior-infection classification.

Weekly report-source-oracle day-15-onward coverage is only **8/20** with
waning and **4/20** without waning, versus 9/20 / 4/20 at seven days. The
all-prior oracle gives 12/20 / 7/20. Report-source-oracle mean late errors
are −6.8 (MC SE 3.9) / −3.6 (1.4) points, with late coverage 16/20 / 17/20;
the all-prior oracle gives −5.9 (3.9) / −4.2 (1.2), with the same late
coverage. Coverage remains uncertain at 20 seeds: the Wilson 95% interval
is 58–92% for 16/20. Oracle censoring is not general validation of the
reporting-date model.

The all-prior oracle changes later risk sets and also removes **730 genuine
post-vaccination reports** across these simulations because previously
infected people can be reinfected. Its weekly day-15-onward errors improve
by +2.34 points (MC SE 0.39) / +1.25 (0.19) relative to seven days, but late
changes differ in sign (+1.62 / −0.81 points). It should not be treated as
an automatically unbiased gold standard for the observed-report estimand.

## Numerical and history checks

All 160 new fits passed: maximum R-hat **1.009620**, minimum bulk/tail ESS
**409.7 / 593.0**, minimum E-BFMI **0.687**, zero retained divergences or
treedepth hits. Of these, 150 passed first attempts, eight second and two
third. Across all 400 fits, maximum R-hat is 1.009945 and minimum bulk/tail
ESS 409.7 / 417.5. Worst-R-hat new-fit traces were inspected. There are
zero final fitting failures, and all 20 seeds remain in every comparison.

The recovered histories contain **82,845 infection events** and **1,041
reinfected people**. Using final stored infection dates alone would
misclassify the source of **34 observed vaccinated reports**. All exact
replay, onset attribution, boundary, fixed-target and full-report checks
passed, including 160 independent oracle likelihood checks (maximum
absolute difference 8.92 × 10^-11^) and rejection of an altered fit hash.
The original packaged reference fit remains unchanged.

Evidence: [infection events](infection-events.csv.gz),
[vaccinated-person report-source truth](vaccinated-truth.csv.gz),
[replay audits](replay-audit.csv), [rule audits](rule-audit.csv),
[rule summaries](rule-summary.csv), [fourteen-day/oracle set checks](rule-relationships.csv),
[per-fit estimates](estimates.csv), [group summaries](summary.csv),
[paired contrasts against seven days](contrasts-versus-seven.csv),
[paired contrasts against the report-source oracle](contrasts-versus-report-oracle.csv),
[model contrasts](model_contrasts.csv), [diagnostics](diagnostics.csv),
[all attempts](attempts.csv), [full validation log](final-report.log),
[bias](bias.png), [coverage](coverage.png), [interval widths](width.png),
[rule performance](rule-performance.png) and [trace checks](traces.png).
Every multi-panel plot has panel letters.

## Fixed comparison

Twenty seeds `2026 + 1000*(0:19)` in each of the waning/no-waning
scenarios, exactly as MF-04/MF-05 and MF-06. Compare five rules with both
the constant-transmission and weekly calendar model: **400 fits in total,
160 new and 240 reused**. Both models retain the POLYMOD FoI, reconstructed
from all original reported cases before censoring (duration 7, reporting
shift 2, lag 1, theta 0). There are no additional age-calibration
coefficients. Retain the MF-03 priors and original daily VE walk.

| Rule | People censored at vaccination |
|---|---|
| 0 days | None |
| 7 days | Reported 1–7 days after vaccination, by study end |
| 14 days | Reported 1–14 days after vaccination, by study end |
| Prior-infection oracle | Anyone with any infection on or before their vaccination day, including unreported infections |
| Report-source oracle | Observed vaccinated cases whose report arose from an infection on or before vaccination |

The first oracle is the infection-state rule used in the original
censoring investigation. The second isolates perfect identification of
pre-vaccination-origin **reports**, retaining genuine post-vaccination
reports. Both use otherwise identical reporting-date analysis; neither
fits an infection-to-reporting delay model. A vaccination on day k occurs
between the simulated days k and k+1, so infection on day k is already
present at vaccination (`infection_day <= vaccination_day`).

## Why full event histories matter

The archived simulator changes vaccinated infectious/recovered people to
the susceptible-with-vaccine state. These people can be infected again.
A later infection overwrites `time_of_infection`, while an asymptomatic
reinfection can leave an earlier symptom onset in place. The final
infection date alone therefore cannot reliably identify the infection
that generated a report. This simulator behaviour is preserved to replay
the same datasets; it is a limitation of their interpretation.

The replay runner verifies the original source hashes and other tracked
files against the archived base commit. It adds deterministic observers
to the in-memory infection and seed-infection assignments. These observers
record every infection, symptom indicator and onset without consuming
random numbers or modifying the source files. A report is attributed to
the last symptomatic infection that supplied its stored symptom onset.

For all 40 replays, require exact demographic, vaccination, reporting,
parameter and study-end equality with the saved simulations; matching
initial population checksums; agreement of pre-vaccination states with
infection dates; and agreement with final infection/onset records.
Daily simulator matrices are removed only after these checks pass.
Compact event histories, per-person truth and audits are retained under
`dev/results/2026-12-13_13_infection_censoring/histories/` (ignored by Git).

## Targets and diagnostics

Use the **uncensored reference person-time weights** for every comparative
VE target from day 15 onward. The 0-/7-/14-day rules have identical weights
there, so their saved band summaries can be reused exactly. Oracle rules
can change later person-time and cases; fit their actual risk sets but
standardise their posterior band averages to the same reference weights.
Store actual person-time and case counts separately. This avoids changing
the truth being compared when the censoring rule changes.

Report bands 15–29, 30–44, 45–59, 60–89, 90–119 and 120+, plus combined
15+ and 90+ targets. Earlier summaries are retained for diagnosis only,
not used for cross-rule comparisons or claims that reporting-delay bias
has been resolved. Keep all 20 seeds, including event-free periods.

For each rule, audit pre-vaccination reports removed/missed, genuine
post-vaccination reports removed, people affected and person-time lost.
Sensitivity and post-report loss fractions use explicit denominators;
summarise seed-level rates rather than treating pooled people as
independent simulations. For fitted VE, report bias and Monte Carlo SE,
RMSE, 90% interval coverage with Wilson uncertainty and interval widths.
Paired contrasts use the same seed and model, against both seven-day
censoring and the report-source oracle.

Four chains initially use 1,000 warm-up and 1,000 retained iterations,
delta 0.995/depth 12. Prespecified numerical retries use 2,000/1,000,
delta 0.999/depth 13, then 2,000/2,000, delta 0.999/depth 14. Require
R-hat <1.01, bulk/tail ESS ≥400, no retained divergences/depth hits and
minimum E-BFMI ≥0.3. All attempts are kept; failures remain explicit.

## Reproduction

Run from the package root, with the original MF-06 checkpoints, its exact
patched HERMES clone and the previous MF-04/MF-05 bundle available.
`HERMES_PATH` can locate that clone. The runner also uses the previously
saved local dependency libraries, when present; otherwise install the
package dependencies, `pkgload`, `progress`, `extraDistr`, `cmdstanr`,
`posterior` and `jsonlite`. Reporting additionally uses `ggplot2` and
`scales`. CmdStan is needed for fitting.

```sh
# Use a fresh output directory for a fresh run. Repeat replay/prepare-one
# for dataset indices 1 through 40; completed verified histories resume.
Rscript --vanilla dev/checks/2026-12-13_13_infection_censoring.R replay /path/to/output 1
Rscript --vanilla dev/checks/2026-12-13_13_infection_censoring_analysis.R prepare-one /path/to/output 1
# After all 40 datasets have been prepared:
Rscript --vanilla dev/checks/2026-12-13_13_infection_censoring_analysis.R assemble /path/to/output
Rscript --vanilla dev/checks/2026-12-13_13_infection_censoring_test.R /path/to/output
# Fit indices 1 through 160; matching completed fits resume:
Rscript --vanilla dev/checks/2026-12-13_13_infection_censoring_analysis.R fit /path/to/output 1
Rscript --vanilla dev/checks/2026-12-13_13_infection_censoring_analysis.R status /path/to/output
Rscript --vanilla dev/checks/2026-12-13_13_infection_censoring_report.R /path/to/output
```

The local executable is reused only because its model/platform/hash
matches. On another platform compile the prepared model first with
`Rscript /path/to/output/bundle/run.R compile /path/to/output/bundle`.
Original package defaults and reference fits are preserved.
