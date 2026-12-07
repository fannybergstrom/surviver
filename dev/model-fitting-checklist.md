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

- [ ] **MF-04: Validate across repeated simulations.**

  **Owner:** To agree. **Status:** Not started. **Depends on:** MF-03 and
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

  **Results / updates:** —

- [ ] **MF-05: Evaluate the censoring rule.**

  **Owner:** To agree. **Status:** Not started. **Run alongside:** MF-04.

  Compare seven-day censoring with alternatives, including no censoring,
  a 14-day window, and censoring based on known infection histories in
  the simulations. Check the trade-off between removing infections
  acquired before vaccination and discarding genuine post-vaccination
  cases. Only interpret time ranges supported under each rule.

  **Done when:** the recommended censoring rule and supported reporting
  period are documented with bias and coverage results. Start from
  `dev/checks/2026-11-26_06_censor_prior_infection.R`.

  **Results / updates:** —

- [ ] **MF-06: Test whether the FoI improves estimation.**

  **Owner:** To agree. **Status:** Not started. **Depends on:** MF-03 and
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

  **Results / updates:** —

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

  **Owner:** To agree. **Status:** Not started. **Depends on:** a validated
  calendar-adjusted model and simulated infection-time truth.

  Compare approaches using estimated infection dates or latent infection
  times. Validate against known simulated infection times and assess the
  effect on VE(t). Check whether the extension supports estimation in
  the first week before interpreting that period.

  **Done when:** the chosen delay approach, its validation and its supported
  reporting period are documented.

  **Results / updates:** —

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
