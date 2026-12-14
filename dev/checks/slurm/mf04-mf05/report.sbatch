#!/usr/bin/env bash
#SBATCH --job-name=surviver-report
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:30:00
set -euo pipefail
cd "${MF45_BUNDLE:?MF45_BUNDLE must point to the unpacked bundle}"
if [[ -n "${MF45_CLUSTER_SETUP:-}" ]]; then source "$MF45_CLUSTER_SETUP"; fi
Rscript --vanilla run.R status "$PWD"
Rscript --vanilla report.R "$PWD"
cp compiled/compiler.json cluster-compiler.json
# Return compact results, not the large raw Stan chains.
tar -czf mf04-mf05-return.tar.gz report results manifest.json manifest.rds design.csv input-audit.csv cluster-compiler.json
echo "Return $PWD/mf04-mf05-return.tar.gz for interpretation and checklist updates."
