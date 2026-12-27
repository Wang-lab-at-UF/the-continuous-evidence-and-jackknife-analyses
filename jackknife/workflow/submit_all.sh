#!/bin/bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
if [[ $# -ne 2 ]]; then
  echo "Usage: $0 PROJECT_DIR NEW_OUTPUT_ROOT" >&2
  exit 2
fi
PROJECT_DIR="$(cd "$1" && pwd)"
mkdir -p "$2"
OUTPUT_ROOT="$(cd "$2" && pwd)"
if [[ -n "$(ls -A "$OUTPUT_ROOT")" ]]; then
  echo "Choose an empty output directory for the jackknife." >&2
  exit 2
fi
mkdir -p "$SCRIPT_DIR/logs"
cd "$SCRIPT_DIR"

exports="ALL,JK_SCRIPT_DIR=$SCRIPT_DIR,PROJECT_DIR=$PROJECT_DIR,OUTPUT_ROOT=$OUTPUT_ROOT"
deg_job=$(sbatch --parsable --export="$exports" "$SCRIPT_DIR/deg_array.sbatch")
det_job=$(sbatch --parsable --export="$exports" "$SCRIPT_DIR/det_array.sbatch")
dtu_job=$(sbatch --parsable --export="$exports" "$SCRIPT_DIR/dtu_array.sbatch")
aggregate_job=$(sbatch --parsable --dependency="afterok:$deg_job:$det_job:$dtu_job" \
  --export="$exports" "$SCRIPT_DIR/aggregate.sbatch")

printf 'DEG array: %s\nDET array: %s\nDTU array: %s\nAggregation: %s\n' \
  "$deg_job" "$det_job" "$dtu_job" "$aggregate_job"
