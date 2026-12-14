#!/usr/bin/env bash
#SBATCH --job-name=mf08-fit
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=04:00:00
set -euo pipefail
cd "${MF15_BUNDLE:?Set MF15_BUNDLE to the unpacked bundle}"
if [[ -n "${MF15_CLUSTER_SETUP:-}" ]]; then source "$MF15_CLUSTER_SETUP"; fi
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
Rscript --vanilla run.R fit "$PWD" "${SLURM_ARRAY_TASK_ID:?Missing array index}"
