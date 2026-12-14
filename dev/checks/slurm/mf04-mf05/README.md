# MF-04/MF-05 Slurm reproduction

This bundle fits the original 40 random, single-dose vaccination
simulations, with two VE scenarios and 20 seeds each. It compares constant
and weekly calendar models at 0-, 7- and 14-day censoring: 240 fits.
The archive contains prepared inputs and truths, code, validation fixtures
and content hashes. It contains no completed fits or Mac executable, so
submission reproduces the complete comparison on your cluster.

Use the local project's saved report for the completed analysis. Cluster
submission is optional for reproduction or further work.

1. Extract the archive in a shared cluster directory and enter `mf04-mf05`.
2. Load an R/CmdStan environment. R packages required: `cmdstanr`,
   `posterior`, `jsonlite`, `ggplot2` and `scales`. CmdStan must be installed
   and discoverable by `cmdstanr::cmdstan_path()`; the `CMDSTAN` environment
   variable can point to it. No HERMES or surviver installation is needed.
3. If batch jobs need module commands, copy
   `slurm/cluster-setup.example.sh`, adapt it, and export
   `MF45_CLUSTER_SETUP=/absolute/shared/path/to/setup.sh` before submission.
4. Optionally run `Rscript --vanilla preflight.R "$PWD"` to verify inputs,
   likelihood equivalence, censoring and posterior summaries.
5. Submit from this directory:

```sh
bash slurm/submit.sh
# Add your site's account/partition if required:
# bash slurm/submit.sh --account=YOUR_ACCOUNT --partition=YOUR_PARTITION
```

The helper submits compilation, then a dependent array of 240 fits, then
a report job. Each fit requests four CPUs, 4 GB RAM and one hour. The
default cap is eight concurrent fits (32 CPUs). Export
`MF45_MAX_CONCURRENT=4`, for example, to cap usage at 16 CPUs. Choose a
compatible node environment for compiling and fitting. These templates
have been checked with a mock scheduler; your site's modules, account,
partition and actual scheduler configuration have not been tested here.

Every fit uses four chains, fixed model/priors and a prespecified numerical
retry plan. All attempts are retained. Completed matching results are
reused on resubmission; a final numerical failure needs review rather than
repeated unchanged submissions. To rerun everything afresh, extract the
original archive into a new directory.

The report runs after the array finishes even if some jobs fail. It labels
partial results, lists missing/unreliable jobs and checks input/code
hashes. Common comparisons start at day 15; unsupported early periods are
excluded. The infection-truth censoring arm is outside this bundle because
infection histories were not retained in the saved observation tables.

Progress: `Rscript --vanilla run.R status "$PWD"`. Logs are in `logs/`.
The report job creates **`mf04-mf05-return.tar.gz`**. Download that archive
to return compact fit summaries, reports and manifests. Keep `raw/` on the
cluster for any investigation of individual chains. The return archive
can be extracted into the original local bundle and reported again with
`Rscript --vanilla report.R /absolute/path/to/bundle`.
