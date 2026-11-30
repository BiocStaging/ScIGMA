#!/bin/bash
# Slurm array of the masking experiment: one task per index (README.md). From reproducibility/:
#   OUT=$(Rscript validation/genotypes/R/10_prepare.R | tail -n 1)
#   N=$(Rscript validation/genotypes/R/20_task.R --count)
#   mkdir -p "$OUT/logs"
#   sbatch --array=1-"$N" --output="$OUT/logs/slurm_%A_%a.log" \
#          --export=ALL,VALIDATION_OUT="$OUT" validation/sbatch_masking.sh
#   # once the array is over:
#   Rscript validation/genotypes/R/30_collect.R --out="$OUT"
# The seeds are in validation.yml; a finished task is not run again.
#SBATCH --job-name=compass_masking
#SBATCH --cpus-per-task=4
#SBATCH --mem=4G
#SBATCH --time=01:00:00

set -euo pipefail
: "${VALIDATION_OUT:?Set VALIDATION_OUT to the folder made by 10_prepare.R}"
: "${SLURM_ARRAY_TASK_ID:?Submit this script as a Slurm array}"

# Load R here if the cluster provides it as a module (the name depends on the site).
Rscript validation/genotypes/R/20_task.R "$SLURM_ARRAY_TASK_ID" --out="$VALIDATION_OUT"
