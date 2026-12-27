#!/bin/bash
#SBATCH --job-name=jk_aggregate_TRUE
#SBATCH --partition=hpg-milan
#SBATCH --cpus-per-task=1
#SBATCH --mem=8gb
#SBATCH --time=02:00:00
#SBATCH --output=logs/aggregate_%j.out
#SBATCH --error=logs/aggregate_%j.err

set -euo pipefail
: "${JK_SCRIPT_DIR:?}" "${OUTPUT_ROOT:?}"
module load R/4.3
Rscript "$JK_SCRIPT_DIR/aggregate_results.R" "$OUTPUT_ROOT"
