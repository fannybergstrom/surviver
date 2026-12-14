# MF-08: true infection dates versus reporting dates

Run date 2026-12-13. **Oracle-date benchmark complete:** all 160 new weekly
fits passed, giving 280 reliable fits including 120 saved references on
the same 40 simulations. **MF-08 remains in progress:** no estimated-date
or latent-delay model has been fitted.

## Results

True infection dates substantially improve **days 8–14**, but do not
eliminate bias or low coverage. The main matched-case comparison aligns
both clocks (II) versus keeping both on reporting dates (RR). The practical
reference is the original seven-day-censored reporting model (R7), which
has different censoring and is not the pure timing contrast.

Mean days-8–14 VE errors and widths are percentage points; each cell has
20 simulations and coverage concerns a 90% posterior interval.

| Scenario | RR error | Original R7 error | True dates / II error | Coverage: R7 → II | Median width: R7 → II |
|---|---:|---:|---:|---:|---:|
| Waning | −39.8 | −23.8 | −16.9 | 6/20 → 7/20 | 45.4 → 29.9 |
| No waning | −43.9 | −25.0 | −11.0 | 9/20 → 13/20 | 49.9 → 32.4 |

Paired II-minus-RR error changes are **+22.85 points (Monte Carlo SE
2.27)** with waning and **+32.89 (2.79)** without waning. Against original
R7, they are **+6.89 (3.09)** / **+14.05 (4.28)** points; mean absolute
error falls by 7.45 (SE 3.01) / 15.44 (4.00). Median paired width ratios
against R7 are 0.683 / 0.678. Residual II errors still have Monte Carlo
SEs 2.25 / 2.18 points, and coverage remains below nominal 90%.

Most of that improvement comes from **retiming endpoints and risk sets**.
Changing only the FoI dates (RI minus RR) changes second-week mean error
by +0.001 / +0.12 points (MC SE 0.14 / 0.17). Changing the FoI after
retiming endpoints (II minus IR) changes it by −0.07 / −0.20 points
(SE 0.09 / 0.12). The common seed adjustment shifts the first-week bridge
by −0.54 / −0.80 points and the second-week bridge by −0.52 / −0.65;
these are much smaller than the endpoint-timing effects.

**The first week is not validated.** II mean errors are −4.6 points
(MC SE 4.9) with waning and −6.9 (5.6) without waning. Median 90% interval
widths are 50.9 / 55.7 points, with coverage **17/20 / 14/20**. Wilson 95%
intervals for coverage are 64–95% / 48–85%. First-week RMSE is 21.6 / 25.2
points, compared with 14.7 / 21.1 under RR. Having true dates permits a
scored first-week estimate, but does not show a consistent accuracy gain.
The original R7 first-week posterior is explicitly unscored and unplotted.

Later results are mixed, shown against the practical R7 reference:

| Scenario / period | R7 error | II error | Coverage: R7 → II |
|---|---:|---:|---:|
| Waning / 15+ | −9.2 | −10.7 | 9/20 → 5/20 |
| No waning / 15+ | −8.3 | −7.1 | 4/20 → 11/20 |
| Waning / 90+ | −7.5 | −4.5 | 16/20 → 19/20 |
| No waning / 90+ | −3.4 | −2.9 | 17/20 → 18/20 |

For 15+, paired II-minus-R7 error changes are −1.51 points (SE 0.30) /
+1.17 (0.34), respectively. Thus true dates do not uniformly improve
recovery. Even relative to RR, lower late mean bias need not imply better
individual-seed accuracy: waning late RMSE increases from 14.6 to 16.5
points. Late case counts also move earlier with retiming; II has a median
41 / 7 late vaccinated cases, with one zero-event late seed per scenario.
All seeds remain included and zero-event bands are flagged.

**Decision and remaining work:** complete this oracle-date benchmark and
retain the original seven-day reporting analysis as the existing reference.
The known-date results show that endpoint timing explains part of the
second-week error, not all remaining model mismatch. Investigate residual
oracle-date bias, including ascertainment/right truncation, risk-set
conventions and the FoI approximation. Develop and validate estimated or
latent infection dates with reporting-window correction and uncertainty
propagation, then reassess first-week calibration. MF-08 remains open for
that work; no package default has changed.

## Comparison fixed before fitting

Use the same 20 seeds in each waning/no-waning scenario and the verified
MF-05 histories. The main comparison holds the **case IDs fixed**: include
only cases reported by the original day-180 study end. Move each case back
to the infection that generated its stored report, using the event history
rather than a potentially overwritten final infection date. End follow-up
at the chosen endpoint date and classify vaccination at that date. Keep
the original report-based convention for people without an observed case.

This compares surveillance-selected, report-generating infections. It does
not add unreported/asymptomatic infections or replace the outcome with a
first-infection/recurrent-event analysis. In particular, **692 infections
whose reports occur after day 180 remain excluded as outcomes** in both
clocks. Right-truncation/ascertainment effects therefore remain.

Cross outcome dates with the dates used to reconstruct the FoI proxy:

| Arm | Outcome and follow-up endpoint | FoI proxy |
|---|---|---|
| RR | Reporting date | Reporting dates |
| IR | True report-generating infection date | Reporting dates |
| RI | Reporting date | True report-generating infection dates |
| II | True report-generating infection date | True report-generating infection dates |

RR versus IR changes endpoint timing/risk sets while holding the FoI fixed.
RR versus RI changes only the FoI. II aligns both clocks. Mixed-clock arms
are diagnostics, not proposed standard analyses. All 160 fits use weekly
calendar effects, the original daily VE walk and MF-03 priors; there are
no additional age-calibration coefficients.

## FoI and initial conditions

Both FoI proxies use the same observed cases, POLYMOD contacts, seven-day
infectious-period approximation, lag 1, theta 0 and positivity floor
1e-10. The reporting proxy retains the original shift of two days before
reporting; the infection-dated proxy starts at the known infection date
(shift zero). Neither is exact simulator infectiousness/contact truth.

Include the **same ten known initial seed infections** in both proxies,
contributing proxy prevalence on days 0–6. They are additional infectious
sources, not additional outcome cases. This supplies initial infection
pressure before descendants become observed and avoids attributing early
infections to a zero-pressure outbreak. The seed addition changes FoI only
on calendar days 1–7, before vaccination begins on day 20.

Refit RR to keep the seed treatment identical across all four new arms.
Retain the original uncensored reporting fit as a bridge to quantify the
seed adjustment, plus the original seven-day reporting fit and MF-05
report-source oracle as practical references. That gives **280 fits in the
combined report: 160 new and 120 reused**, with provenance checked.

## Targets, support and checks

Use the original uncensored reporting-person-time weights for every
comparative VE target, with actual endpoint-specific person-time and cases
saved separately. Summarise days 1–7, 8–14, 15–29, 30–44, 45–59, 60–89,
90–119 and 120+, plus combined 15+/90+ targets. Seven-day reporting
censoring has no supported first-week estimate; exclude that cell from
scoring and paired comparisons. Known dates provide a first-week
diagnostic, not an automatic claim that first-week VE is validated.
The target for both clocks is the generating **infection-time VE(t)**.
Reported-date recovery error therefore includes the difference between
that target and the reporting-date association being fitted.

Report bias with Monte Carlo SE, RMSE, 90% interval coverage with Wilson
uncertainty, interval width, event counts and paired changes across seeds.
Retain all 20 seeds and flag zero-event periods. The main aligned-clock
contrast is II minus RR; practical contrasts compare II with the original
seven-day and report-source-oracle fits. Also report the four one-clock
contrasts and the seed bridge.

Four chains initially use 1,000 warm-up and 1,000 retained iterations,
delta 0.995/depth 12. Prespecified numerical retries use 2,000/1,000,
delta 0.999/depth 13, then 2,000/2,000, delta 0.999/depth 14. Require
R-hat <1.01, bulk/tail ESS ≥400, no retained divergences/depth hits and
minimum E-BFMI ≥0.3. All attempts are kept; failures remain explicit.

Preflight checks cover all matched-case and fixed-target audits, exact
reproduction of the unseeded RR inputs, correct vaccination at infection,
follow-up shortening equal to summed delays, exclusion of future reports,
the common seed window, and 160 independent likelihood checks against
full cells (maximum difference 9.28 × 10^-11^).

## Checks and saved results

Final new-fit diagnostics: maximum R-hat **1.009624**, minimum bulk/tail
ESS **493.7 / 632.7**, minimum E-BFMI **0.692**, zero retained divergences
or treedepth hits. Of 160 fits, 153 passed first attempts, six second and
one third. All 280 fits in the combined report are reliable. Worst-R-hat
traces in all eight scenario/arm groups were inspected. Full-report tests
verify 2,800 band records, 20 paired seeds, common targets, unsupported-band
exclusion and all 58,064 exported case timings. All original simulation,
history, reference-fit and packaged-fit hashes remain unchanged.

Evidence: [group summaries](summary.csv), [paired contrasts](contrasts.csv),
[per-fit estimates](estimates.csv), [matched case timings](matched-case-timings.csv.gz),
[clock audits](clock-audit.csv), [input audits](input-audit.csv),
[FoI audits](foi-audit.csv), [diagnostics](diagnostics.csv),
[all attempts](attempts.csv), [full validation log](final-report.log),
[provenance rejection check](provenance-test.log), [bias](bias.png),
[coverage](coverage.png), [widths](width.png), [VE curves](ve-curves.png),
and [trace checks](traces.png). Every multi-panel plot has panel letters.
Full posterior checkpoints and raw chains are retained in the ignored
`dev/results/2026-12-13_14_infection_dates/bundle/` directory.

## Reproduction

Run from the package root with the original simulation checkpoints,
MF-05 recovered histories and saved fit bundles available. The runner uses
the saved local dependency libraries when present. Required packages are
the surviver dependencies, `pkgload`, `cmdstanr`, `posterior`, `jsonlite`,
`ggplot2` and `scales`, with working CmdStan for fitting.

```sh
# Use a fresh output directory; prepare dataset indices 1 through 40.
Rscript --vanilla dev/checks/2026-12-13_14_infection_dates.R prepare-one /path/to/output 1
# After all 40 inputs are prepared:
Rscript --vanilla dev/checks/2026-12-13_14_infection_dates.R assemble /path/to/output
Rscript --vanilla dev/checks/2026-12-13_14_infection_dates_test.R /path/to/output
# Fit indices 1 through 160; matching completed fits resume:
Rscript --vanilla dev/checks/2026-12-13_14_infection_dates.R fit /path/to/output 1
Rscript --vanilla dev/checks/2026-12-13_14_infection_dates.R status /path/to/output
Rscript --vanilla dev/checks/2026-12-13_14_infection_dates_report.R /path/to/output
```

The identical local executable is reused after model/platform/hash checks.
On another platform compile the prepared model first with
`Rscript /path/to/output/bundle/run.R compile /path/to/output/bundle`.
Package defaults, original simulations, histories and prior fits are preserved.
