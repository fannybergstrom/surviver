#!/usr/bin/env bash
# Extra sbatch arguments (account, partition) are forwarded to all jobs.
set -euo pipefail
MF15_BUNDLE="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
export MF15_BUNDLE
mkdir -p "$MF15_BUNDLE/logs"
limit="${MF15_MAX_CONCURRENT:-8}"
[[ "$limit" =~ ^[1-9][0-9]*$ ]] || { echo "MF15_MAX_CONCURRENT must be positive" >&2; exit 1; }
common=(--chdir="$MF15_BUNDLE" --output="$MF15_BUNDLE/logs/%x-%A_%a.out")
compile_id=$(sbatch --parsable "${common[@]}" "$@" "$MF15_BUNDLE/slurm/compile.sbatch")
compile_id=${compile_id%%;*}
array_id=$(sbatch --parsable "${common[@]}" "$@" --dependency="afterok:$compile_id" --array="1-160%$limit" "$MF15_BUNDLE/slurm/fit.sbatch")
array_id=${array_id%%;*}
report_id=$(sbatch --parsable "${common[@]}" "$@" --dependency="afterany:$array_id" "$MF15_BUNDLE/slurm/report.sbatch")
printf 'Compile: %s\nFit array: %s\nReport: %s\nLogs: %s/logs\n' "$compile_id" "$array_id" "$report_id" "$MF15_BUNDLE"
