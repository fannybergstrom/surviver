# MF-06: targeted vaccination, initial replicated screen

Run date: 2026-12-07. This is the piecewise Poisson screening experiment
suggested in Kylie's handover. It starts MF-06; the MF-03 weekly Bayesian
random-walk specification has not been fitted in this experiment.

## Results

Completed **80 datasets and 240 model fits**: 20 seeds in every
policy/scenario combination. All fitted models converged without warnings;
22 of the 560 dataset/time-band combinations had no vaccinated events
(66 undefined estimates across three models). These are recorded rather
than replaced. Policy, single-dose, pairing and event/person-time audits
passed, as did exact legacy reproduction and the focused fitting tests.

Oldest-first recipients had a mean vaccination age of 65.2 versus 40.4
under random vaccination. Their estimated HERMES exposure relative to
unvaccinated people on the same days was 0.42 (waning) / 0.39 (no waning),
versus about 0.82 under random vaccination. Thus targeting created the
intended exposure contrast. Practical age/day overlap was about 36% of
vaccinated follow-up under targeting versus 99.7% under random vaccination;
about 64% of targeted follow-up was in strata more than 95% vaccinated.

Mean VE error from day 90, in percentage points, using person-time weights
across both late bands and requiring both to be estimable:

| Scenario | Vaccination | Estimable seeds | No FoI | HERMES FoI | POLYMOD FoI |
|---|---|---:|---:|---:|---:|
| Waning | Oldest first | 18/20 | −40.6 | −21.9 | −14.3 |
| Waning | Random | 19/20 | −9.6 | −9.8 | −9.8 |
| No waning | Oldest first | 17/20 | −14.0 | −12.6 | −13.4 |
| No waning | Random | 14/20 | −2.3 | −2.4 | −2.4 |

In the waning/oldest-first setting, paired late error changed by +18.7
points with HERMES (Monte Carlo SE 5.1) and +26.4 with POLYMOD (SE 6.7),
moving the average underestimate towards zero. Paired mean absolute late
error fell by 16.0 / 22.6 points (MCSE 5.6 / 7.3). This is the clearest
signal of incremental FoI benefit in this pilot. POLYMOD's better result
here does not establish it as the generally preferable contact matrix.
The no-waning targeted improvements were much smaller and uncertain;
random-vaccination bandwise mean errors changed by less than 0.3 points.

There is **little additional precision on the log-HR scale**: bandwise
mean paired SE ratios range from 0.9948 to 1.0006. In targeted waning
simulations, median paired VE interval widths after day 90 were about
12% smaller with HERMES and 18–21% smaller with POLYMOD; much of this
change accompanies the less negative VE estimates. It should not be
reported as an equivalent gain in information.

Coverage improved in the targeted waning scenario: 90–119 days,
12/20 without FoI to 15/20 with HERMES and 16/20 with POLYMOD; 120+ days,
10/18 to 14/18 and 15/18. These estimates are imprecise and some remain
below nominal 90% coverage. Coverage is conditional on estimability.
All models still substantially underestimate VE at days 8–13 (mean
errors about −48 to −62 points across settings), despite seven-day
censoring. No explanation of that early error is established by this run.

**Decision:** initial screen complete; MF-06 remains in progress. FoI
shows a promising bias benefit under targeted vaccination with waning,
with little log-HR precision gain. Confirm with the weekly Bayesian
calendar specification, increase seeds, test a rollout with better
age/time overlap, and examine censoring/reporting-delay sensitivity
alongside MF-05 before choosing a general default.

Figures: [bias](bias.png), [precision](precision.png),
[coverage](coverage.png), [campaign](campaign.png).
Tables: [band summaries](summary.csv), [paired contrasts](contrasts.csv),
[late summaries](late-summary.csv), [late paired contrasts](late-contrasts.csv),
[per-seed estimates](estimates.csv), [practical overlap](overlap-summary.csv).

## Design fixed before the main run

- Twenty replicate seeds: `2026 + 1000 * (0:19)`. Spacing avoids sharing
  HERMES's `seed + round` random streams between replicates.
- Two vaccination policies: oldest first, with randomly ordered age ties,
  and random selection. Both use a single-dose campaign. First doses can
  still go to infectious/recovered people, as in Kylie's scenario.
- Two VE scenarios: waning to 0.1 and no waning (floor 0.8); peak 0.8,
  ramp 14 days and waning half-life 45 days. Otherwise use the original
  HERMES settings: population 10,000, 180 days, initial 20-day spread,
  16 vaccination rounds ten days apart, 3% of the eligible pool per round.
- Pair policies by the same seed, population and pre-campaign epidemic.
  Subsequent transmission paths can diverge. Do not replace small outbreaks
  or add seeds in response to their results.
- Three models per dataset, all with additive fixed effects for calendar
  day, five age groups (0–4, 5–17, 18–49, 50–64, 65+) and time since
  vaccination. Exposure offsets are HERMES-derived FoI, POLYMOD FoI, or none.
  The Poisson mean is person-days × exposure × exp(day + age + vaccine band).
- FoI is reconstructed from the full simulated reported-case population
  before analysis censoring; duration 7 days, reporting shift 2 days,
  transmission lag 1 day, theta 0 and positivity floor 1e-10, as in earlier
  checks. HERMES contacts are age-group averages of each population's
  contact structure, not individual infection-exposure truth.
- Seven-day report-based censoring, with bands 8–13, 14–29, 30–44,
  45–59, 60–89, 90–119 and 120+. Days 1–7 are excluded from interpretation.
  All models use exactly the same cells, event-day selection and bands.
- Daily baselines absorb purely calendar-wide prevalence offsets; age
  effects absorb constant age multipliers. Only nonseparable age-by-day
  structure in FoI can add information here. Fully saturated age-by-day
  effects would absorb the age/day FoI altogether.

This deliberately tests the incremental value of FoI after age and day
adjustment. The existing Bayesian calendar model has no separate age
coefficients; these screening fits do not estimate its posterior or test
the precision trade-off from omitting age calibration in a FoI model.

## Estimation, failures and interpretation

Use maximum-likelihood Poisson fits and 90% Wald intervals on log hazard
ratios, transformed to VE. No smoothing priors or Stan sampling are used.
Event-free days provide no vaccine information with unrestricted daily
baselines and are dropped. Zero-event vaccine bands have a boundary HR=0
maximum and no finite log-HR estimate: remove those band cells at the
likelihood limit, report `zero_events`, and leave their estimates and
intervals undefined. Retain every attempted seed in the exported tables.
Other convergence, aliasing or unstable-SE failures are also explicit.

The comparison target is vaccinated-person-day-weighted true VE within
each band. Mean estimation error is labelled bias for this defined band
summary; reporting rather than infection dates and within-band averaging
also contribute to it. It is not an isolated test of exposure confounding.

Summarise band-specific mean error and its Monte Carlo SE, RMSE, conditional
coverage of the 90% interval, a Wilson 95% interval for that coverage,
median interval width and mean log-HR SE. Compare FoI against no FoI on
common estimable seeds, saving paired changes and their Monte Carlo SEs.
The late summary requires *both* late bands to be estimable and uses
person-time rather than observed-case weights. It has a smaller denominator
when outbreaks/bands are sparse. Undefined intervals are not counted as
successful estimates or silently included in conditional coverage.

With only 20 seeds per setting, coverage is a coarse pilot measure; for
example, 18/20 covered gives a Wilson interval of about 70–97%. Wald
intervals condition on the estimated FoI and do not propagate uncertainty
in its reconstruction. Narrower intervals alone do not establish better
precision if their coverage deteriorates. These results concern the
specified simulator, age groups and adjustment structure.

`diagnostics.csv` reports the geometric mean HERMES exposure ratio between
vaccinated person-time after day 7 and unvaccinated people on the same
calendar day, before age adjustment. `practical-overlap.csv` additionally
counts vaccinated time in age/day strata with at least 20 vaccinated and
20 unvaccinated people and a vaccinated fraction between 5% and 95%.
This is a descriptive support check, not a criterion used to select fits.
Risk sets follow the package's observed-report analysis convention.

## Reproduction

Use an isolated clone of the simulator; the packaged reference datasets
and fits are not regenerated or overwritten. The archived
[patch](hermes-targeted-single-dose.patch) adds optional policies and
single-dose eligibility. Keeping the legacy default preserves both
original datasets exactly. Single-dose eligibility prevents recovered
people who were vaccinated earlier from being selected again and having
their vaccination date reset, particularly under oldest-first selection.

The public base is `kylieainslie/ibm_hermes`, branch
`waning-vaccine-effectiveness`, commit
`8b1186484f357f00cddd9350867ee5aa237fcbe0`. This run used the clean local
commit `e6c7608b04858d9670711c1a218a777813a68069` (base plus archived patch).
Nothing was pushed upstream. A new local commit will have a different ID;
the script verifies patched source contents and all other tracked files
against the base, and saves source hashes and the actual commit per dataset.

From the surviver package root, with `pkgload`, package dependencies,
`progress`, `extraDistr`, `ggplot2`, `scales` and `jsonlite` installed:

```sh
# Use a NEW, dedicated directory for this clone.
git clone --branch waning-vaccine-effectiveness https://github.com/kylieainslie/ibm_hermes.git /tmp/mf06-hermes
git -C /tmp/mf06-hermes checkout -B waning-vaccine-effectiveness 8b1186484f357f00cddd9350867ee5aa237fcbe0
git -C /tmp/mf06-hermes apply "$PWD/dev/checks/results/2026-12-07_10_targeted_vaccination/hermes-targeted-single-dose.patch"
git -C /tmp/mf06-hermes commit -am 'Add explicit single-dose random and oldest-first rolling campaigns'
export HERMES_PATH=/tmp/mf06-hermes
export SURVIVER_CHECKS_OUT="$PWD/dev/results/2026-12-07_10_targeted_vaccination"
MF06_MODE=all Rscript --vanilla -e 'source("dev/checks/2026-12-07_10_targeted_vaccination.R")'
Rscript --vanilla dev/checks/2026-12-07_10_targeted_vaccination_overlap.R
Rscript --vanilla dev/checks/2026-12-07_10_targeted_vaccination_report.R
Rscript --vanilla dev/checks/2026-12-07_10_targeted_vaccination_test.R
```

`MF06_MODE=preflight`, `simulate`, or `analyse` runs one stage.
`MF06_SCENARIO=waning` or `no_waning`, and a comma-separated `MF06_SEEDS`,
select disjoint simulation workers. Completed dataset checkpoints resume
automatically; use a fresh output directory if changing scientific inputs.
This run used four processes split by scenario and seed half.

Compact summaries, estimates, policy/overlap audits, hashes, checks and
figures are archived beside this README. Full simulated person records
and checkpoints are in the ignored local output directory above. Large
daily health-history snapshots are removed after their campaign audit.
`provenance.rds` records per-dataset source hashes; `run-manifest.json`
provides a readable run specification and hashes. The helper test checks
exact-mean recovery, boundary handling and age/day offset invariance.
