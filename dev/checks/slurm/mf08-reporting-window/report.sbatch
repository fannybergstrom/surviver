#!/usr/bin/env bash
#SBATCH --job-name=mf08-report
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:30:00
set -euo pipefail
cd "${MF15_BUNDLE:?Set MF15_BUNDLE to the unpacked bundle}"
if [[ -n "${MF15_CLUSTER_SETUP:-}" ]]; then source "$MF15_CLUSTER_SETUP"; fi
Rscript --vanilla run.R status "$PWD" > run-status.txt
# Keep the status file even when every fit failed or timed out.
Rscript --vanilla report.R "$PWD"
cp compiled/compiler.json cluster-compiler.json
tar -czf mf08-reporting-window-return.tar.gz report results manifest.json manifest.rds design.csv input-audit.csv cluster-compiler.json run-status.txt
echo "Return $PWD/mf08-reporting-window-return.tar.gz for interpretation and checklist updates."
