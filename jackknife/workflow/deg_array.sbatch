#!/bin/bash
#SBATCH --job-name=jk_deg
#SBATCH --partition=hpg-milan
#SBATCH --array=0-10%6
#SBATCH --cpus-per-task=4
#SBATCH --mem=16gb
#SBATCH --time=06:00:00
#SBATCH --output=logs/deg_%A_%a.out
#SBATCH --error=logs/deg_%A_%a.err

set -euo pipefail
: "${JK_SCRIPT_DIR:?}" "${PROJECT_DIR:?}" "${OUTPUT_ROOT:?}"
module load R/4.3
export OMP_NUM_THREADS="$SLURM_CPUS_PER_TASK"
export OPENBLAS_NUM_THREADS="$SLURM_CPUS_PER_TASK"
Rscript "$JK_SCRIPT_DIR/jackknife_deseq_worker.R" DEG "$((SLURM_ARRAY_TASK_ID + 1))" \
  "$PROJECT_DIR" "$OUTPUT_ROOT" "$JK_SCRIPT_DIR"
