#!/usr/bin/env bash
# Run from anywhere. Optional sbatch flags are forwarded to all three jobs.
# Example: bash slurm/submit.sh --account=my_group --partition=standard
set -euo pipefail
MF45_BUNDLE="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
export MF45_BUNDLE
mkdir -p "$MF45_BUNDLE/logs"
limit="${MF45_MAX_CONCURRENT:-8}"
[[ "$limit" =~ ^[1-9][0-9]*$ ]] || { echo "MF45_MAX_CONCURRENT must be positive" >&2; exit 1; }
common=(--chdir="$MF45_BUNDLE" --output="$MF45_BUNDLE/logs/%x-%A_%a.out")
compile_id=$(sbatch --parsable "${common[@]}" "$@" "$MF45_BUNDLE/slurm/compile.sbatch")
compile_id=${compile_id%%;*}
array_id=$(sbatch --parsable "${common[@]}" "$@" --dependency="afterok:$compile_id" \
  --array="1-240%$limit" "$MF45_BUNDLE/slurm/fit.sbatch")
array_id=${array_id%%;*}
report_id=$(sbatch --parsable "${common[@]}" "$@" --dependency="afterany:$array_id" \
  "$MF45_BUNDLE/slurm/report.sbatch")
printf 'Compile: %s\nFit array: %s\nReport: %s\nLogs: %s/logs\n' "$compile_id" "$array_id" "$report_id" "$MF45_BUNDLE"
