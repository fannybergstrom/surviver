# MF-08: estimated infection dates and reporting-window correction

**Latest queue update, 2026-12-14:** the replacement workflow is submitted:
compile `14207631`, fit array `14207632` (160 tasks, concurrency four)
and report `14207633`. Compilation is pending for `Priority`; the array
and report are pending for `Dependency`. This queue snapshot shows no
failed dependency in the new chain. Batch R loading and model compilation
are still awaiting verification because the compile job has not started.
There are no new cluster fit results; MF-08 remains in progress.

**2026-12-14 cluster attempt — R setup needed.** Compile job `14205277`
failed with `Rscript: command not found`. The dependent fit array
`14205278` remains pending with `DependencyNeverSatisfied`; none of its
160 fits started. Load the cluster's R module in the external
`cluster-setup.sh`, verify R packages and CmdStan, then replace the failed
dependency chain. The two completed local pilot fits remain the only new
scientific results. The dated handoff status below records the earlier
state; the frozen bundle and model inputs are unchanged.

**Interactive software check, 2026-12-14:** job `14207563` confirmed
`R/4.5.2-gfbf-2025b`, all four required R packages and CmdStan 2.39.0.
The batch setup must load this explicit R module and retain the detected
CmdStan path and effective R library directories. Cancel the old waiting
report (`14205279`) before the old array (`14205278`), then submit a fresh
dependency chain after configuring that external setup. The latest queue
update above records the subsequently confirmed replacement submission.

**2026-12-13 — in progress.** The extension, frozen inputs and Slurm
submission bundle are prepared. Both local corrected estimated/true-date
pilot fits passed on `waning_2026_random` (2/160 new fits completed).
The full comparison has not been run or submitted to a cluster.
No 40-simulation accuracy or coverage conclusion is available for this
extension yet. The earlier
[true-date benchmark](../2026-12-13_14_infection_dates/README.md) remains
the completed reference. Package fitting defaults are unchanged.

## Completed local pilot — one waning simulation

Both fits used four chains with 1,000 warm-up + 1,000 retained iterations
per chain and passed on their first attempts. Maximum R-hat was 1.00649;
minimum bulk/tail ESS across the pair was 1,220 / 1,357, minimum E-BFMI
.848, with zero retained divergences or treedepth hits. Elapsed times
were 845 and 894 seconds while running the pair concurrently. This is a
pipeline check on one seed, not replicated model validation.

VE percentages below are posterior medians with 90% intervals. The
earlier II column is the original aligned true-date benchmark from entry
20; the new true-date column uses the new observation likelihood.

| Days since vaccination | True VE | Estimated + correction | True dates + correction | Earlier II |
|---|---:|---:|---:|---:|
| 1–7 | 22.8 | 36.5 (11.1, 56.1) | 24.4 (0.2, 43.1) | 5.2 (−22.0, 28.6) |
| 8–14 | 62.6 | 56.2 (43.0, 67.2) | 57.3 (44.1, 68.0) | 48.6 (33.0, 62.3) |
| 15+ | 45.7 | 47.8 (39.0, 55.1) | 47.8 (38.3, 55.5) | 41.5 (32.1, 49.7) |
| 90+ | 25.3 | 31.3 (7.3, 49.1) | 29.7 (4.9, 48.4) | 25.8 (2.3, 45.0) |

In this seed the estimated-date and new true-date fits are close after
the first week. First-week errors are +13.6 versus +1.6 percentage points,
so these results do not establish reliable first-week estimation. The
complete-window controls and no-waning scenario have not been fitted
locally. Therefore the effect of window correction itself and repeated
bias/coverage remain untested.

For the 1,870 reported cases, infection-date mean absolute error is 1.66
days and 90% discrete intervals contain 95.3% of true dates. Among 69
reports within 14 days after vaccination, these are 1.55 days and 95.7%.
The estimated model predicts 33.8 reports after day 180 from infections
by day 180, versus 23 held
out; the new true-date control predicts 35.1. These are posterior means,
not predictive intervals, and one seed cannot assess their calibration.
Increasing date-reconstruction draws from 200 to 400 changes mean dates
by a case-weighted 0.00486 days on average (maximum 0.0390 days), and
the expected late-report count by 0.55. Primary VE summaries use all
4,000 retained draws and do not depend on this reconstruction step.

See [pilot estimates](pilot-estimates.csv),
[paired contrasts](pilot-contrasts.csv),
[diagnostics](pilot-diagnostics.csv),
[infection-date validation](pilot-date_scores.csv),
[future-report check](pilot-nowcasts.csv),
[draw-count sensitivity](date-draw-sensitivity.csv),
[validation log](validation.log), and
[pilot figure](pilot-ve-error.png).

![One-seed pilot; the full replicated comparison is pending](pilot-ve-error.png)

## Comparison

Use the **same 40 saved random, single-dose vaccination simulations**:
20 paired seeds, 2026 + 1000 × (0:19), in the waning and no-waning scenarios.
All four arms use the same 10,000 people per simulation and the same
**58,064 reports observed by day 180**. There are **692 eventual reports
after day 180**, held out of estimated fitting and retained for validation.

| Arm | Infection dates in the likelihood | Reporting window |
|---|---|---|
| `estimated_corrected` | Latent, integrated over the delay distribution | Corrected for reports arriving after day 180 |
| `estimated_complete` | Latent, integrated over the delay distribution | Complete-window control; no right-truncation loss |
| `true_corrected` | Recovered date of the infection supplying each report | Same correction as the estimated arm |
| `true_complete` | Recovered date of the infection supplying each report | Same complete-window control |

This gives **160 planned new fits**, plus **120 frozen references**: the
previous report-based-FoI true-endpoint arm `IR`, the aligned true-date arm
`II`, and the original seven-day reporting analysis. These references are
copied as compact summaries with their original data/fitter/summary hashes;
they are not refitted. Primary paired comparisons are estimated versus
true dates within the corrected model, and corrected versus complete
windows within each date method. Compare with `IR` to keep the FoI clock
matched; use `II` as the earlier fully aligned benchmark.

Hold the seed-augmented **report-based FoI** fixed across the four new
arms: POLYMOD mixing, seven-day infectiousness proxy, reporting shift two,
lag one, theta zero and the existing 1e-10 floor. Use the same weekly
calendar effect, daily VE random walk and priors as MF-03/MF-08: log beta
N(0,2), initial log HR N(-1,1), and half-N(0,.5) innovation scales.
There is no hard 0/7/14-day case-censoring rule in this extension.

**The observation likelihood also changes.** It now represents survival
to infection, unreported infections, vaccination's susceptibility reset
and reports missing at study end. Thus changes from the earlier Poisson
`IR`/`II` fits cannot all be credited to date estimation or window
correction. The two new true-date controls separate these issues.
All VE bands retain the original uncensored reporting-person-time target
weights and the same infection-time VE truth. Day 15+ is the common
comparison period; days 1–7 and 8–14 are prespecified early-period checks.

## Dates and reporting likelihood

This is a favourable, simulation-calibrated test. Fix the clinical
assumptions from the documented simulator, independently of the recovered
individual dates: symptom probability s = .8, symptomatic reporting
probability a = .9, and total delay equal to floor-Gamma(shape 10, scale
.5) plus an independent Poisson(2) reporting delay truncated to 0:6.
The combined kernel has mean 6.475831 days. Its 0:40-day approximation
omits less than 1e-12 probability and is normalized. These quantities are
**known inputs**, not parameters estimated from these 40 histories.

For group g (age, vaccination day and known initial-seed status), let
q_pre(t) and q_post(t) be the discrete first-infection masses before and
after vaccination. Each is survival × (1 − exp(−hazard)); the
post-vaccination episode starts a new susceptible period. An initially
seeded person's pre-vaccination episode is unavailable. The simulator
retains the *last symptomatic* onset: a later symptomatic infection
overwrites it, while a later asymptomatic infection does not. Therefore
the relevant event mass is

J_g(t) = q_pre(t) × (1 − s × P_post) + q_post(t),

with each term restricted to its own episode and P_post = sum q_post(t).
The factor s is kept outside J in the observation probabilities.
This two-episode approximation is derived from the simulator's saved
single-dose/reset convention. It is not a general recurrent-infection model.

If f is the combined delay mass and F its CDF, corrected report probability
on day r is s × a × sum_t J_g(t) f(r−t). The probability of no report by
day T is

1 − s × a × sum_t J_g(t) F(T−t).

For the true-date control, an observed infection on t has probability
s × a × J_g(t) F(T−t). Including its known reporting date instead would
only multiply by a parameter-independent factor. For the complete-window
controls, use F = 1 for the noncase probability and f(r−t)/F(T−t) within
the observed reporting window. This is a normalized control assuming all
eventual selected reports arrive within the window; it does not mean
that 100% of infections are reported. Merely deleting the CDF from the
noncase probability would give an inconsistent observation model.

CDF weighting for right truncation is a standard reporting-delay
principle; see [Overton et al., 2023](https://journals.plos.org/ploscompbiol/article?id=10.1371/journal.pcbi.1011463).
The cohort/reset likelihood above is our simulation-specific extension.
The FoI remains a fixed, estimated proxy for network exposure; its
uncertainty, death and individual contact heterogeneity are not explicitly
modelled.

Infection dates are integrated out during inference. Post-fit date
distributions average the **normalized conditional distribution in each
parameter draw** (not a ratio of averaged masses). Retain mean dates,
90% discrete intervals, probabilities of infection after vaccination and
expected vaccine-day event counts, using 200 distributed posterior
parameter draws. VE uncertainty uses all retained draws. Assess these
estimated dates against recovered histories only after fitting. Expected
late reports among noncases are also compared with the held-out counts.

## Data boundary and checks

Estimated Stan inputs contain observed reports through day 180,
vaccination and age, known initial seed IDs, fixed clinical parameters
and the reporting FoI. They contain **no recovered individual infection
dates, future reports or VE truth**. VE truth is scoring metadata outside
Stan; recovered dates are confined to the true-control operator and
separate post-fit validation files. Known seed IDs are exogenous initial
conditions, not inferred infection outcomes. No simulation is regenerated.

Focused checks passed for the exact analytic delay kernel, probability
normalization in both windows, two-episode/last-symptomatic accounting,
the zero-delay estimated/true likelihood identity, extreme-hazard
stability, removal of future-report information, and all 160 frozen
input hashes/targets/cohorts. The original 40 simulations, recovered
histories and packaged `ve_fits.rds` retain their hashes. The exported
bundle reproduces all seven pilot result tables and builds the return
archive outside the checkout; a mock scheduler confirms the
compile → 160-task array → report dependencies and forwarding of cluster
account/partition options. No actual cluster jobs have been submitted.

Each scientific fit uses four chains and initially 1,000 warm-up + 1,000
sampling iterations per chain, adapt_delta .995 and depth 12. The frozen
MF-04/MF-08 retry plan increases these if diagnostics fail. Require
max R-hat < 1.01, bulk/tail ESS ≥ 400, no retained divergences/depth hits
and minimum E-BFMI ≥ .3, including daily VE and weighted bands. Raw
attempts are retained. Failed or missing fits are explicitly unscored.
An initial warm-up test exposed cancellation when subtracting large
pre-vaccination cumulative hazards; the model now accumulates each
episode separately. Those interrupted tests supply no results.

## Running and returning the full comparison

The [Slurm instructions](../../slurm/mf08-reporting-window/README.md)
describe cluster setup. The exported archive is saved locally at
[`dev/results/2026-12-13_15_reporting_window/mf08-reporting-window-bundle.tar.gz`](../../../results/2026-12-13_15_reporting_window/mf08-reporting-window-bundle.tar.gz).
It contains frozen inputs, observed cohorts, held-out validation,
benchmark summaries, model, fitter, reporter and job scripts, excluding
local binaries and raw chains. It is about 26 MiB.

Transfer the archive to the cluster, then:

```bash
tar -xzf mf08-reporting-window-bundle.tar.gz
cd mf08-reporting-window-bundle
# Adapt the example outside this frozen directory to load R and CmdStan.
export MF15_CLUSTER_SETUP=/absolute/path/to/cluster-setup.sh
bash slurm/submit.sh --account=YOUR_ACCOUNT --partition=YOUR_PARTITION
```

Omit account/partition flags when the cluster supplies defaults. At eight
concurrent tasks, this uses up to 32 CPUs; set `MF15_MAX_CONCURRENT=4`
for 16. The job scripts request four hours per fit including retries;
wall time depends on cluster performance. Local 100+100-iteration timing
tests took approximately 80–90 seconds per chain, so a full replicated
run is better suited to the cluster. It is not yet a measured full-grid
runtime estimate.

Return `mf08-reporting-window-return.tar.gz`. The report records completed,
reliable, failed and missing fits, per-band bias/RMSE/90% coverage/width,
paired differences with Monte Carlo SE across seeds, held-out date error
and interval coverage (including reports within 14 days of vaccination),
post-vaccination probability calibration and future-report counts. Reference summaries in
a partial report are restricted to the datasets with new completed fits;
each table gives its actual n, so a pilot is not presented as 20 seeds.
Raw chains remain on the cluster. Full results must be checked and
interpreted before changing the checklist status or first-week guidance.

### Practical submission and return checklist

1. Connect using your normal cluster login/VPN. Use your usual project or
   scratch directory: one first-attempt pilot stored about 30 MiB of raw
   output, so the 160-fit run needs several GiB, with more for retries.
   Transfer the archive linked above to that directory. The cluster needs
   the bundle, R, CmdStan and the four R packages listed in the Slurm
   instructions; it does not need the simulator or a surviver installation.
2. Unpack it and copy `slurm/cluster-setup.example.sh` to a file outside
   the unpacked bundle. Put your usual R/CmdStan module and library
   commands in that file. Point `MF15_CLUSTER_SETUP` at its absolute path
   before submitting. Account and partition names should come from a
   working job on your cluster; the placeholders above are not real names.
3. Run `bash slurm/submit.sh`, adding your account/partition flags when
   required. It submits the compile job, then the 160-fit array, then the
   report job. Save the three printed job IDs. To limit the run to four
   simultaneous fits (16 CPUs), set `export MF15_MAX_CONCURRENT=4` first.
   The frozen bundle excludes local pilot results, so all 160 fits run on
   the cluster. Do not start the array manually before compilation finishes.
4. Once the report job finishes, `run-status.txt` and `report/status.csv`
   should show **160 planned, 160 completed, 160 reliable, 0 unreliable,
   0 remaining**. A partial return is still useful if any jobs fail.
5. **Send back `mf08-reporting-window-return.tar.gz` from the unpacked
   bundle directory.** No manual selection of CSV files is necessary.

The single return archive includes:

| Included output | Purpose |
|---|---|
| `report/summary.csv`, `estimates.csv`, `contrasts.csv`, `daily-ve.csv.gz` | VE recovery, uncertainty and paired comparisons |
| `report/diagnostics.csv`, `attempts.csv`, `status.csv` | Convergence, retries and completeness |
| `report/date_scores.csv`, `nowcasts.csv` | Held-out infection-date and reporting-window checks |
| `results/job_*/summary.rds` | Compact fit summaries and band draws for further interpretation |
| `manifest.rds`, `manifest.json`, `design.csv`, `input-audit.csv`, `cluster-compiler.json`, `run-status.txt` | Input provenance, settings and software |

The table's report filenames all live under `report/`. The report figure
and its file-checksum manifest are included as well. Keep `raw/` on the
cluster until the comparison is reviewed; it need not be transferred
initially.

If the return archive is not produced, send the three printed submission
IDs and the compile/report logs in `logs/`, plus one failed fit's log if
the array started. To send all small logs together, run this inside the
unpacked bundle directory:

```bash
tar -czf mf08-startup-logs.tar.gz logs
```

Send `mf08-startup-logs.tar.gz` and `run-status.txt` if it exists. This also
covers compilation or package-loading failures before any fits finish.

**Connection check, 2026-12-13:** all 535 exported files matched their
saved checksums. The locally configured Oxford gateway and both direct
ARC/HTC login routes refused SSH connections; no jobs were submitted.
A working login route and the user's usual R/CmdStan setup are needed
before remote submission. The frozen archive and scientific inputs were
left unchanged during this check.

Reproduce preparation from the project root (inputs do not require new
simulations):

```r
Sys.setenv(MF15_FUNCTIONS_ONLY=1)
source("dev/checks/2026-12-13_15_reporting_window.R")
out <- file.path(getwd(), "dev/results/2026-12-13_15_reporting_window")
for (i in 1:40) mf15_prepare_one(out, i)
mf15_assemble(out)
```

Then run the [focused checks](../../2026-12-13_15_reporting_window_test.R)
and [exporter](../../2026-12-13_15_reporting_window_export.R). Do not
reassemble a bundle while its fits are running. The
[reporter](../../2026-12-13_15_reporting_window_report.R) consumes only
frozen files and validated result hashes. MF-08 stays **in progress** until
the repeated comparison and calibration checks are complete; robustness
to unknown or misspecified delays and ascertainment is subsequent work.
