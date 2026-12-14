# Model-fitting checklist

Working checklist for Fanny and Cathal. Created 2026-12-07 from Kylie's
[handover](../vignettes/articles/handover.Rmd) and
[lab notebook](../vignettes/articles/lab-notebook.Rmd), both dated 2026-11-26.

The focus is fitting and validating time-varying vaccine effectiveness,
VE(t). This checklist adds explicit fitting checks and completion criteria
to the priorities in the handover.

## How to track progress

Agree an owner for each task, update its status to **In progress** or
**Blocked** as needed, and tick its checkbox when complete. Add dated
updates and links to scripts, figures and lab-notebook entries under
**Results / updates**. Unassigned tasks are marked **To agree**.

**First milestone: complete — 2026-12-07.** A reproducible comparison of
the constant-transmission and weekly calendar models is saved for both
existing simulated datasets; see MF-02. Sensitivity and repeated-simulation
validation remain separate tasks.

**Repeated-simulation milestone — 2026-12-13:** MF-04 is complete for the
specified 20-seed-per-scenario random-vaccination comparison. All 240
model/censoring fits passed. MF-05 is also complete for this design:
infection histories reproduce all 40 datasets, and all 160 added
infection-based fits passed (400 fits in the combined comparison).
Seven days remains the reference, with fourteen days as sensitivity;
residual bias and low coverage remain model-validation work.

## Checklist

- [x] **MF-01: Reproduce the current model fits.**

  **Owner:** Fanny (with Codex). **Status:** Complete — 2026-12-07.

  Fit the waning and no-waning datasets using the standard seven-day
  censoring rule. Compare estimated VE(t) with the known truth and fitted
  versus observed cases. Exclude the first seven days from interpretation.

  **Done when:** both fits, settings, diagnostics and comparison plots are
  saved as a reproducible reference. Start from `data-raw/ve_fits.R`.

  **Results / updates:** 2026-12-07: reproduced both standard fits with
  seven-day censoring, four chains, 1,000 warm-up plus 1,000 sampling
  iterations per chain, and seed 42. Censored 25 people in the waning
  scenario and 31 in the no-waning scenario; retained 157 and 87 vaccinated
  cases. Both fits had zero divergences and zero maximum-treedepth hits;
  maximum R-hat was 1.00591 and 1.00394, respectively. VE medians, 90%
  interval limits and daily expected-case means matched Kylie's saved
  reference at stored precision, despite local CmdStan 2.37.0 versus the
  reference's recorded 2.39.0. The original reference was preserved.
  The known waning-scenario underestimate remains: mean error from day 90
  is −21.4 percentage points, with wide intervals. See MF-02 for the
  subsequent calendar-time comparison; reproduction itself does not
  resolve this model limitation.

  **Evidence:** [dated lab-notebook entry](../vignettes/articles/lab-notebook.Rmd#e13),
  [reproduction script](checks/2026-12-07_07_current_fits.R),
  [saved summaries and run instructions](checks/results/2026-12-07_07_current_fits/README.md),
  [VE against truth](../vignettes/articles/figures/2026-12-07_07_ve_vs_truth.png),
  and [observed versus fitted cases](../vignettes/articles/figures/2026-12-07_07_observed_vs_expected.png).

- [x] **MF-02: Add calendar-time variation to the Stan model.**

  **Owner:** Fanny (with Codex). **Status:** Complete — 2026-12-07. **Depends on:** MF-01.

  Start with a weekly random walk on transmission (`log_beta`), retaining
  the force-of-infection (FoI) offset. Add the calendar index to the Stan
  inputs and expose the new model through the fitting functions. Compare
  it with the constant-transmission model using identical prepared data,
  especially for VE beyond 90 days.

  **Done when:** the new model can be fitted through the package and the
  comparison on both existing datasets is recorded. Relevant files:
  `R/stan.R`, `inst/stan/`, and
  `dev/checks/2026-11-25_03_calendar_time.R`.

  **Results / updates:** 2026-12-07: added `fit_ve(model = "calendar")`
  with a non-centred weekly transmission random walk constrained to sum
  to zero, retaining the FoI offset and VE priors. `make_stan_data()` now
  supplies calendar indices (seven-day bins by default). The comparison
  verifies exact equality of all original MF-01 cells and Stan inputs.
  Both datasets were fitted with four chains, 1,000 warm-up plus 1,000
  sampling iterations and seed 42. Tightened `adapt_delta` from 0.95 to
  0.99 after seven divergences in the initial waning pilot; the final
  fits have zero divergences, zero maximum-treedepth hits and maximum
  R-hat 1.00568 (waning) / 1.00570 (no waning). The package tests passed.

  Mean VE error from day 90 changed from −21.4 to −10.1 percentage points
  in the waning dataset, and from +6.2 to +7.8 in the no-waning dataset.
  Daily case fit improved modestly in both, assessed in sample. This is
  an encouraging waning result, not evidence of improvement in every
  scenario. Subsequent prior/bin-width checks are recorded under MF-03.
  The constant-transmission model remains the package default pending
  replicated validation (MF-04).

  **Evidence:** [dated lab-notebook entry](../vignettes/articles/lab-notebook.Rmd#e14),
  [comparison script](checks/2026-12-07_08_calendar.R),
  [saved results and run instructions](checks/results/2026-12-07_08_calendar/README.md),
  [VE comparison](../vignettes/articles/figures/2026-12-07_08_ve_comparison.png),
  and [case-fit comparison](../vignettes/articles/figures/2026-12-07_08_case_comparison.png).

- [x] **MF-03: Check convergence and sensitivity.**

  **Owner:** Fanny (with Codex). **Status:** Complete — 2026-12-07. **Depends on:** MF-02.

  Review R-hat, effective sample sizes, divergences and trace plots.
  Check sensitivity to smoothing priors, the initial log-hazard-ratio
  prior, and daily versus weekly calendar effects. Identify periods where
  estimates depend strongly on priors or sparse data.

  **Done when:** diagnostic problems are resolved or documented, and a
  justified model specification and fitting settings are chosen for
  repeated-simulation validation.

  **Results / updates:** 2026-12-07: completed eight configurations on
  each dataset (16 fits): refitted weekly reference; initial log-HR mean
  0; halved/doubled VE and calendar smoothing-prior scales; daily effects
  with a matched seven-day increment prior; and daily effects with the
  unscaled prior. All fits passed on their first attempts: zero retained
  divergences or maximum-treedepth hits, maximum R-hat 1.00777, minimum
  bulk ESS 744 and tail ESS 540. Worst-R-hat trace plots were checked.

  Across weekly prior alternatives, the largest changes in time-band
  averages of daily VE medians were 1.34 percentage points (waning) and
  1.04 (no waning). Matched daily versus weekly changes were at most
  1.29 / 0.52 points, respectively. Daily fits showed no consistent
  advantage across the two datasets and had longer warm-up in this run.
  Late estimates remain uncertain; the first seven days remain excluded.

  **Specification for MF-04:** carry forward the weekly reference as
  the provisional primary calendar model: initial log-HR Normal(−1, 1),
  half-normal scales 0.5 for VE and weekly transmission step SDs, four
  chains, 1,000 warm-up plus 1,000 sampling iterations, `adapt_delta =
  0.995`, maximum treedepth 12. Keep initial-mean-zero and matched-daily
  settings as sensitivity arms. This preserves the earlier benchmark
  with stable results across tested settings and fewer calendar effects
  (26 versus 180). Replicated bias/coverage validation remains MF-04;
  no package-wide model default has been changed.

  **Evidence:** [lab-notebook entry 15](../vignettes/articles/lab-notebook.Rmd#e15),
  [analysis script](checks/2026-12-07_09_prior_sensitivity.R),
  [saved results and methods](checks/results/2026-12-07_09_prior_sensitivity/README.md),
  [provisional MF-04 specification](checks/results/2026-12-07_09_prior_sensitivity/mf04_candidate.json),
  [prior sensitivity](../vignettes/articles/figures/2026-12-07_09_prior_sensitivity.png),
  and [daily versus weekly effects](../vignettes/articles/figures/2026-12-07_09_calendar_resolution.png).

- [x] **MF-04: Validate across repeated simulations.**

  **Owner:** Fanny (with Codex). **Status:** Complete for the specified
  20-seed comparison — 2026-12-13. **Depends on:** MF-03 and
  repeated simulated datasets.

  Start with Kylie's suggested 20–50 simulations per scenario. Fit the
  current and calendar-adjusted models to the same simulated datasets.
  Summarise bias, coverage of 90% credible intervals across simulations,
  interval width and fitting failures by time since vaccination. Record
  vaccinated case counts, particularly after day 90, and uncertainty in
  the validation summaries. Distinguish coverage across simulations from
  the fraction of days covered within a single fitted curve.

  **Done when:** a reproducible comparison shows whether calendar-time
  adjustment improves estimation and whether systematic late bias remains.

  **Results / updates:** 2026-12-13: completed the paired constant versus
  weekly-calendar comparison on the 40 saved random, single-dose MF-06
  simulations (20 seeds each for waning/no waning), at 0-, 7- and 14-day
  censoring: 240 Bayesian fits. Both models retain the POLYMOD
  FoI, with the original MF-03 priors and no additional age-calibration
  coefficients. All **240/240 fits passed**, with zero retained
  divergences/treedepth hits, maximum R-hat 1.009945 and minimum bulk/tail
  ESS 422.7/417.5. Thirteen fits needed numerical retries. The full grid
  finished locally; a tested transfer bundle and Slurm templates support
  optional reproduction.

  At seven-day censoring, **mean late (90+) VE error** improved from
  −12.9 to −7.5 percentage points with waning, and −5.8 to −3.4 without
  waning (constant → weekly). Paired changes towards zero were +5.40
  points (Monte Carlo SE 0.71) / +2.45 (SE 0.42), with lower mean absolute
  error and RMSE. Late coverage of 90% intervals changed from 11/20 to
  16/20 with waning, and stayed 17/20 without waning. Median interval
  widths were 39.6 → 38.4 and 26.8 → 23.5 points, respectively.

  **Conclusion for this design:** weekly adjustment improves late recovery
  in both scenarios, but residual bias and low coverage remain. For the
  combined day-15-onward estimate, seven-day coverage is only 4/20 → 9/20
  with waning and 3/20 → 4/20 without waning. Late case counts have medians
  54 and 8.5; one simulation per scenario has none and remains included.
  Twenty seeds give uncertain coverage estimates. This completes the
  comparison, rather than establishing a generally calibrated model.
  Keep the package default unchanged and prioritise MF-05/MF-08 checks;
  broader simulation designs and prior sensitivity remain follow-ups.

  **Evidence:** [lab-notebook entry 18](../vignettes/articles/lab-notebook.Rmd#e18),
  [results and run instructions](checks/results/2026-12-13_12_mf04_mf05/README.md),
  [summary metrics](checks/results/2026-12-13_12_mf04_mf05/summary.csv),
  [paired model contrasts](checks/results/2026-12-13_12_mf04_mf05/model_contrasts.csv),
  [diagnostics](checks/results/2026-12-13_12_mf04_mf05/diagnostics.csv),
  [runner](checks/2026-12-13_12_mf04_mf05.R),
  [reporter](checks/2026-12-13_12_mf04_mf05_report.R),
  [bias](../vignettes/articles/figures/2026-12-13_12_bias.png),
  [coverage](../vignettes/articles/figures/2026-12-13_12_coverage.png),
  [interval widths](../vignettes/articles/figures/2026-12-13_12_width.png),
  and [optional Slurm bundle](checks/results/2026-12-13_12_mf04_mf05/mf04-mf05-slurm.tar.gz).

- [x] **MF-05: Evaluate the censoring rule.**

  **Owner:** Fanny (with Codex). **Status:** Complete for the specified
  40-simulation comparison — 2026-12-13. **Run alongside:** MF-04.

  Compare seven-day censoring with alternatives, including no censoring,
  a 14-day window, and censoring based on known infection histories in
  the simulations. Check the trade-off between removing infections
  acquired before vaccination and discarding genuine post-vaccination
  cases. Only interpret time ranges supported under each rule.

  **Done when:** the recommended censoring rule and supported reporting
  period are documented with bias and coverage results. Start from
  `dev/checks/2026-11-26_06_censor_prior_infection.R`.

  **Results / updates:** 2026-12-13: the requested observable 0-/7-/14-day
  comparison is **complete**, alongside MF-04. Censor only people reported
  within the window and by study end, avoiding future information in the
  14-day arm. All 40 seven-day input audits match the saved MF-06
  references. Unvaccinated data and vaccinated data from day 15 are
  identical under all three windows; later differences therefore
  propagate through the joint model. Early unsupported bands are
  excluded from scoring.

  In weekly models, mean day-15-onward errors at 0/7/14 days are
  −11.7 / −9.2 / −6.9 points with waning and −10.5 / −8.3 / −6.1 without
  waning. Fourteen versus seven days improves this average by +2.33
  points (Monte Carlo SE 0.18) / +2.20 (SE 0.18); constant-model changes
  are similar. Coverage improves but remains below 90%. Additional late
  improvement is small and inconsistent: weekly 90+ errors are
  −8.0 / −7.5 / −7.9 and −5.3 / −3.4 / −3.3 points, respectively.
  The median number censored rises from 25 to 57.5 with waning and
  24.5 to 47.5 without waning (7 → 14 days).

  This first stage motivated the completed infection-history comparison
  below, which quantifies the trade-off behind the fourteen-day result.

  **Evidence:** [protocol and validation checks](checks/results/2026-12-13_12_mf04_mf05/README.md),
  [paired censoring contrasts](checks/results/2026-12-13_12_mf04_mf05/censor_contrasts.csv),
  [input/case audits](checks/results/2026-12-13_12_mf04_mf05/input-audit.csv),
  and [preflight checks](checks/2026-12-13_12_mf04_mf05_test.R).

  **Infection-history completion — complete, 2026-12-13:** all 40
  simulations have now been replayed with exactly matching observations,
  parameters and pre-vaccination states. Complete infection events are
  retained, including reinfections that can overwrite final infection
  dates. All 160 new constant/weekly fits passed, comparing censoring all people
  infected by vaccination with a report-source oracle that removes only
  reports arising from pre-vaccination infections. The existing 240
  observed-window fits are reused, with common reference weights from
  day 15 onward and checked provenance. New-fit maximum R-hat is
  1.009620, minimum bulk/tail ESS 409.7/593.0, with zero retained
  divergences/treedepth hits. Ten fits needed numerical retries; there
  are zero final failures across the combined 400 fits.

  Seven days catches **90.5% / 91.1%** of prior-origin reports, while
  discarding **2.3% / 5.1%** of genuine post-vaccination reports
  (waning / no waning; means across 20 seeds). Fourteen days catches
  100% in both scenarios but discards **12.9% / 25.0%** of genuine
  post-vaccination reports. Across all 40 datasets, it catches 84 extra
  prior-origin reports at the cost of 963 extra genuine reports.

  In weekly models, day-15-onward mean errors are −9.2 / −8.5 points
  under the report-source oracle, versus −9.2 / −8.3 at seven days.
  Paired oracle-minus-seven changes are +0.03 points (Monte Carlo SE
  0.18) / −0.22 (SE 0.12). Fourteen days raises VE relative to that
  oracle by +2.30 (SE 0.27) / +2.41 (SE 0.23) points; its extra exclusions
  are all genuine post-vaccination reports. The all-prior oracle also
  removes 730 genuine reinfection reports and changes later risk sets,
  so it is a separate benchmark rather than an automatically unbiased
  gold standard. Constant-model results tell the same broad story.

  **Recommendation and supported period:** retain **seven-day censoring
  as the reference**, with **fourteen days as sensitivity**. It catches
  most prior-origin reports, preserves more genuine cases and gives
  results close to the report-source oracle. Use **day 15 onward for
  cross-rule comparisons** and exclude each window's first k days.
  This does not establish a universally optimal rule or remove early
  reporting-date bias: weekly report-source-oracle day-15-onward coverage
  is only 8/20 / 4/20, and late errors remain −6.8 / −3.6 points. Prior
  infection alone does not explain the remaining error. Investigate
  reporting delay and other model mismatch under MF-08; no package
  default has been changed. MF-05's specified comparison is complete.

  **New evidence:** [lab-notebook entry 19](../vignettes/articles/lab-notebook.Rmd#e19),
  [results and run instructions](checks/results/2026-12-13_13_infection_censoring/README.md),
  [complete infection events](checks/results/2026-12-13_13_infection_censoring/infection-events.csv.gz),
  [report-source truth](checks/results/2026-12-13_13_infection_censoring/vaccinated-truth.csv.gz),
  [rule performance](checks/results/2026-12-13_13_infection_censoring/rule-summary.csv),
  [VE summaries](checks/results/2026-12-13_13_infection_censoring/summary.csv),
  [paired contrasts](checks/results/2026-12-13_13_infection_censoring/contrasts-versus-report-oracle.csv),
  [diagnostics](checks/results/2026-12-13_13_infection_censoring/diagnostics.csv),
  [history replay](checks/2026-12-13_13_infection_censoring.R),
  [analysis runner](checks/2026-12-13_13_infection_censoring_analysis.R),
  [classification figure](../vignettes/articles/figures/2026-12-13_13_rule-performance.png),
  and [bias comparison](../vignettes/articles/figures/2026-12-13_13_bias.png).

- [x] **MF-06: Test whether the FoI improves estimation.**

  **Owner:** Fanny (with Codex). **Status:** Complete for the specified
  20-seed comparison — 2026-12-07. **Depends on:** MF-03 and
  targeted-vaccination simulations.

  Fit scenarios where vaccination is targeted, for example by age, so
  vaccinated and unvaccinated people face different exposure. Compare
  the calendar-adjusted FoI model with a calendar-time-and-age benchmark.
  Compare POLYMOD, HERMES-derived and overall-prevalence FoI versions
  where useful. Assess bias and precision across repeated simulations;
  the existing random-vaccination scenarios have not demonstrated an
  improvement in VE estimation from the FoI.

  **Done when:** the comparison establishes whether, and under which
  simulated conditions, the FoI improves estimation.

  **Initial screen — 2026-12-07:** completed 20 paired seeds per setting:
  oldest-first/random single-dose campaigns × waning/no-waning VE, giving
  80 datasets and 240 Poisson fits. Every model has the same calendar-day
  and age adjustment; only the FoI offset changes (HERMES, POLYMOD or none).
  All fits converged without warnings. Twenty-two dataset/time-band
  combinations had zero vaccinated events and are explicitly unestimable.
  Simulator policy/single-dose audits, exact legacy reproduction of both
  packaged datasets, seed pairing and focused fitting checks passed.

  Targeting produced the intended exposure contrast. In the waning,
  oldest-first setting, mean late (90+) VE error was −40.6 points without
  FoI, −21.9 with HERMES and −14.3 with POLYMOD, on 18/20 seeds with both
  late bands estimable. Paired changes towards zero were +18.7 points
  (Monte Carlo SE 5.1) / +26.4 (SE 6.7). Random-vaccination results changed
  very little; no-waning targeted gains were smaller and uncertain.

  Log-HR SEs changed by less than 0.6%. Late VE intervals and coverage
  improved under targeted waning, but coverage remains uncertain and early
  bias persists. About 64% of targeted vaccinated follow-up is in age/day
  strata over 95% vaccinated. This is a promising bias result from an
  initial Poisson screen. The completed weekly Bayesian comparison is
  recorded below; wider validation remains a follow-up.

  **Evidence:** [lab-notebook entry 16](../vignettes/articles/lab-notebook.Rmd#e16),
  [simulation/fitting script](checks/2026-12-07_10_targeted_vaccination.R),
  [results and reproduction instructions](checks/results/2026-12-07_10_targeted_vaccination/README.md),
  [per-seed estimates](checks/results/2026-12-07_10_targeted_vaccination/estimates.csv),
  [bias](../vignettes/articles/figures/2026-12-07_10_bias.png),
  [precision](../vignettes/articles/figures/2026-12-07_10_precision.png),
  and [coverage](../vignettes/articles/figures/2026-12-07_10_coverage.png).

  **Weekly Bayesian confirmation — complete, 2026-12-07:** fitted the
  same 80 simulations with common age adjustment, weekly calendar effects
  and daily VE random walks: 240 no-FoI/HERMES/POLYMOD fits. All passed
  final checks: maximum R-hat 1.00996, minimum bulk/tail ESS 442/583,
  no retained divergences or treedepth hits. Twenty fits needed longer
  sampling; all attempts and input checks are saved.

  Across all 20 targeted-waning seeds, mean late VE error was −25.6
  points without FoI, −18.2 with HERMES and −11.1 with POLYMOD. Paired
  changes towards zero were +7.4 points (Monte Carlo SE 1.9) / +14.5
  (SE 3.2). The benefit persists on the 18 case-supported late seeds.
  Coverage of the combined late 90% interval was 13/20, 17/20 and 18/20.
  Log-HR posterior SDs changed little; no clear accuracy benefit appeared
  in the random or no-waning settings. Mean late errors were slightly
  more negative with FoI there. Weekly in-sample case fit favoured no FoI.

  **Conclusion for this design:** the Bayesian comparison supports a
  late-bias benefit under oldest-first vaccination with waning, with
  smaller gains than the screen and little precision gain. Residual bias,
  early undercoverage, poor age/time overlap and dependence on the
  specified priors remain. Package defaults are unchanged. **Follow-up:**
  age-prior sensitivity, better-overlap rollouts, more seeds, and
  censoring/reporting-delay checks alongside MF-05/MF-08. MF-04's separate
  current-versus-calendar comparison was still outstanding at that date;
  it was completed on 2026-12-13 under MF-04 above.

  **Bayesian evidence:** [lab-notebook entry 17](../vignettes/articles/lab-notebook.Rmd#e17),
  [fitting script](checks/2026-12-07_11_bayesian_targeted.R),
  [results and methods](checks/results/2026-12-07_11_bayesian_targeted/README.md),
  [paired contrasts](checks/results/2026-12-07_11_bayesian_targeted/contrasts.csv),
  [numerical checks](checks/results/2026-12-07_11_bayesian_targeted/diagnostics.csv),
  [bias](../vignettes/articles/figures/2026-12-07_11_bias.png),
  [precision](../vignettes/articles/figures/2026-12-07_11_precision.png),
  and [coverage](../vignettes/articles/figures/2026-12-07_11_coverage.png).

- [ ] **MF-07: Decide whether frailty is needed.**

  **Owner:** To agree. **Status:** Not started. **Depends on:** MF-04 and
  MF-05.

  Revisit frailty after calendar-time adjustment and repeated-simulation
  validation. If systematic bias remains, investigate an extension
  compatible with the aggregated data and validate it against the
  simpler model.

  **Done when:** the evidence-based decision to add or defer frailty is
  recorded, together with validation results if it is added. A documented
  decision to defer completes this task.

  **Results / updates:** —

- [ ] **MF-08: Develop the infection-to-reporting delay extension.**

  **Owner:** Fanny (with Codex). **Status:** In progress — 2026-12-13. **Depends on:** a validated
  calendar-adjusted model and simulated infection-time truth.

  Compare approaches using estimated infection dates or latent infection
  times. Validate against known simulated infection times and assess the
  effect on VE(t). Check whether the extension supports estimation in
  the first week before interpreting that period.

  **Done when:** the chosen delay approach, its validation and its supported
  reporting period are documented.

  **Results / updates:** 2026-12-13: completed a true-date benchmark using
  the same 40 simulations and verified MF-05 infection histories. Cross
  reporting/infection dates for the outcome with reporting/infection dates
  for the FoI proxy: 160 new weekly fits. Keep the case IDs fixed to those
  reported by day 180, update follow-up and vaccination status at each
  endpoint, and use common uncensored-reporting reference weights.
  Include the same ten initial seed infections in both FoI proxies;
  their contribution changes only calendar days 1–7, before vaccination.
  The original uncensored, seven-day and report-source-oracle fits are
  saved references (120 reused fits), including a bridge to assess the
  seed adjustment. All **160 new fits passed**, giving 280 reliable fits
  in the combined report. New-fit maximum R-hat is 1.009624, minimum
  bulk/tail ESS 493.7/632.7, with zero retained divergences/treedepth hits.
  Seven fits needed numerical retries; there are zero final failures.
  Inputs, paired denominators, timing tables and provenance checks passed.

  The same 58,064 observed cases are used in each main arm. True dates
  shorten follow-up by 375,004 person-days and reclassify 852 apparent
  vaccinated reports as unvaccinated infections. Keep 692 infections whose
  reports occur after day 180 outside both outcome sets; unreported-case
  and right-truncation effects are not resolved by this benchmark.

  **Days 8–14 improve:** with both clocks aligned to infection dates,
  mean VE error is −16.9 points with waning and −11.0 without waning,
  versus −23.8 / −25.0 in the original seven-day reporting analysis.
  Paired changes towards zero are +6.89 points (Monte Carlo SE 3.09) /
  +14.05 (SE 4.28). Coverage changes from 6/20 to 7/20 and 9/20 to 13/20;
  median interval widths fall from 45.4 to 29.9 and 49.9 to 32.4 points.
  In the strictly matched-case factorial, II versus RR improves error by
  +22.85 (SE 2.27) / +32.89 (SE 2.79) points. Changing only FoI timing
  has little second-week effect; most improvement comes from retiming
  endpoints and risk sets.

  **Limits:** first-week II errors are −4.6 / −6.9 points, with wide
  intervals (median widths 50.9 / 55.7 points), coverage 17/20 / 14/20,
  and no consistent RMSE gain. The original seven-day first-week result
  remains unscored. Later gains are mixed: II versus original R7 mean
  day-15-onward error changes from −9.2 to −10.7 with waning and −8.3
  to −7.1 without waning. Thus true dates do not generally remove bias
  or undercoverage, and first-week estimation is not validated.

  **2026-12-13 continuation — estimated dates/window correction:**
  implemented a latent infection-date likelihood with reporting-window
  correction. Prepared all **160 inputs for the same 40 simulations**:
  estimated/true dates × corrected/complete reporting windows. All arms
  use the same 58,064 observed reports, weekly calendar/daily VE priors,
  fixed reporting-based FoI and common VE targets. The 692 eventual
  reports after day 180 are held out for validation. Estimated fits do
  not use recovered infection dates or future reports. Clinical delay
  and symptom/reporting probabilities are fixed to the simulator's known
  settings; robustness to estimating these remains open.

  The new cohort likelihood also handles latent survival, unreported
  infections and vaccination's susceptibility reset. New true-date
  controls distinguish those changes from date estimation; comparisons
  with the earlier Poisson benchmark alone cannot isolate the cause.
  Probability, kernel, zero-delay identity, data-boundary, frozen-input
  and portable Slurm submission checks passed. Both corrected pilot fits
  on `waning_2026_random` passed on their first attempts: maximum R-hat
  1.00649, minimum bulk/tail ESS 1,220/1,357, no divergences/depth hits.
  In this seed, days-8–14 VE is 56.2% with estimated dates and 57.3% with
  the new true-date control (truth 62.6%; earlier II benchmark 48.6%).
  First-week errors are +13.6 versus +1.6 points; first-week estimation
  remains unvalidated. Infection-date MAE is 1.66 days; 90% date intervals
  contain 95.3% of true dates in this seed. Estimated late reports are
  33.8 versus 23 held out (new true-date control: 35.1).
  These are **one-seed pilot results, not replicated validation**.
  The complete-window controls and no-waning scenario await the cluster
  run. **2/160 new fits completed; full comparison not submitted.**
  The full 160-fit Slurm bundle is ready.

  **2026-12-14 cluster update:** compile job `14205277` failed because
  `Rscript` was unavailable in the batch environment. Array `14205278`
  is pending with `DependencyNeverSatisfied`; none of its fits started.
  Configure the R module in the external setup file and verify packages
  and CmdStan before replacing the dependency chain. The two local pilot
  fits remain the only completed new fits; no cluster VE results exist.

  Interactive job `14207563` subsequently confirmed R 4.5.2 via
  `R/4.5.2-gfbf-2025b`, the four required packages and CmdStan 2.39.0.
  The detected module, CmdStan path and R libraries are the settings for
  the external batch setup. Replacement submission is confirmed:
  compile `14207631` is pending for `Priority`, fit array `14207632`
  (160 tasks, concurrency four) and report `14207633` are pending for
  `Dependency`. The compile job has not started, so batch R loading and
  compilation remain unverified; no new cluster fits have completed.

  **Next MF-08 work:** verify compilation, monitor the full Slurm comparison, inspect
  all diagnostics and paired VE/date/window results, and update this
  checklist from the returned report. Then test unknown/misspecified
  delays and ascertainment, remaining FoI approximation and first-week
  calibration. Keep MF-08 **in progress**; no new default is adopted.

  **Continuation evidence:** [entry 21](../vignettes/articles/lab-notebook.Rmd#e21),
  [new protocol and cluster run instructions](checks/results/2026-12-13_15_reporting_window/README.md),
  [pilot estimates](checks/results/2026-12-13_15_reporting_window/pilot-estimates.csv),
  [pilot diagnostics](checks/results/2026-12-13_15_reporting_window/pilot-diagnostics.csv),
  [Slurm instructions](checks/slurm/mf08-reporting-window/README.md),
  [new runner](checks/2026-12-13_15_reporting_window.R),
  [focused checks](checks/2026-12-13_15_reporting_window_test.R), and
  [prepared cluster archive](results/2026-12-13_15_reporting_window/mf08-reporting-window-bundle.tar.gz).

  **Evidence:** [lab-notebook entry 20](../vignettes/articles/lab-notebook.Rmd#e20),
  [results and run instructions](checks/results/2026-12-13_14_infection_dates/README.md),
  [summary metrics](checks/results/2026-12-13_14_infection_dates/summary.csv),
  [paired contrasts](checks/results/2026-12-13_14_infection_dates/contrasts.csv),
  [matched case timings](checks/results/2026-12-13_14_infection_dates/matched-case-timings.csv.gz),
  [numerical checks](checks/results/2026-12-13_14_infection_dates/diagnostics.csv),
  [analysis runner](checks/2026-12-13_14_infection_dates.R),
  [focused checks](checks/2026-12-13_14_infection_dates_test.R),
  [VE curves](../vignettes/articles/figures/2026-12-13_14_ve-curves.png),
  [bias](../vignettes/articles/figures/2026-12-13_14_bias.png),
  and [coverage](../vignettes/articles/figures/2026-12-13_14_coverage.png).

- [ ] **MF-09: Apply the validated model to the workshop case study.**

  **Owner:** To agree. **Status:** Not started. **Depends on:** agreement
  on the validated model and resolution of the case-study `theta` setting.

  Resolve the inconsistent `theta` setting in the workshop materials
  before fitting. Record its definition and justification. Apply the
  chosen model, check fit and diagnostics, and report sensitivity to
  assumptions and the remaining limitations.

  **Done when:** the case-study analysis is reproducible and its results,
  assumptions and sensitivity analyses are recorded in the lab notebook.

  **Results / updates:** —

## Coordination with Cathal

- [ ] Agree owners for fitting, diagnostics and comparison of results.
- [ ] Agree who will generate repeated simulations and provide seeds,
  parameters, simulator versions and case counts.
- [ ] Agree who will generate targeted-vaccination scenarios and provide
  infection-time truth and relevant contact information.

## Recording results

For each experiment, save settings, seeds, versions, diagnostics and
figures. Follow Kylie's convention: add a dated script in `dev/checks/`
and a dated entry in `vignettes/articles/lab-notebook.Rmd`; add new results
without rewriting historical findings. Refresh the precomputed fits and
published example figures when the adopted standard analysis changes.
