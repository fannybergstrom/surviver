MF-08 estimated infection dates and reporting-window correction
=============================================================

The prepared bundle includes 160 inputs (the same 40 simulations × four
arms), observed cohort data, 120 frozen benchmark summaries and held-out
validation dates. It requires no simulator or surviver installation.
Individual recovered infection dates are used only for the true-date
controls and post-fit validation. Estimated fits use report dates only.

Unpack the exported archive on the cluster. Copy the example setup script
outside the bundle, adapt it to load R and CmdStan, then run:

```bash
cd mf08-reporting-window-bundle
export MF15_CLUSTER_SETUP=/absolute/path/to/cluster-setup.sh
bash slurm/submit.sh --account=YOUR_ACCOUNT --partition=YOUR_PARTITION
```

Omit account/partition flags if the cluster supplies defaults. Set
`MF15_MAX_CONCURRENT=4` before submission to limit simultaneous fits to
four instead of eight. Each fit requests four CPUs, 8 GB and four hours,
including diagnostic retries. The compile job checks dependencies, builds
on Linux, then releases the fit array. The report runs after the array
finishes, including when some jobs fail. Read `logs/`, `run-status.txt`
and `report/status.csv`
for missing fits; do not interpret a partial report as full validation.

To retry a failed or missing fit after resolving its problem:

```bash
export MF15_BUNDLE="$PWD"
sbatch --array=JOB_NUMBER --output='logs/retry-%A_%a.out' slurm/fit.sbatch
```

Successful fits are reused only when frozen input and fitter hashes match.
After retries, run `Rscript --vanilla report.R "$PWD"` and recreate the
return archive using the last commands in `slurm/report.sbatch`.
Return `mf08-reporting-window-return.tar.gz`. Raw chains remain on the
cluster. Compilation must use CmdStan 2.37 or newer (the local check used
2.37.0); reference analyses used R 4.5.2 and cmdstanr 0.9.0. Preserve the
frozen files; configure modules in the external setup script.
