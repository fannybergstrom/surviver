#!/usr/bin/env bash
#SBATCH --job-name=surviver-fit
#SBATCH --cpus-per-task=4
#SBATCH --mem=4G
#SBATCH --time=01:00:00
set -euo pipefail
cd "${MF45_BUNDLE:?MF45_BUNDLE must point to the unpacked bundle}"
if [[ -n "${MF45_CLUSTER_SETUP:-}" ]]; then source "$MF45_CLUSTER_SETUP"; fi
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
Rscript --vanilla run.R fit "$PWD" "${SLURM_ARRAY_TASK_ID:?Missing array index}"
