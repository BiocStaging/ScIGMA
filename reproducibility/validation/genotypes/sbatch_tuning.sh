#!/bin/bash
# Slurm array of the tuning grid of COMPASS: one run per index (README.md, "Tuning").
# From reproducibility/ (add --config=<file> to every Rscript line for a patient):
#   OUT=results/validation/tuning/$(date +%Y%m%d_%H%M%S)
#   Rscript validation/genotypes/R/10_prepare.R --out="$OUT"
#   N=$(Rscript validation/genotypes/R/60_tuning_task.R --count)
#   mkdir -p "$OUT/logs"
#   sbatch --array=1-"$N" --output="$OUT/logs/slurm_%A_%a.log" \
#          --export=ALL,VALIDATION_OUT="$OUT" validation/sbatch_tuning.sh
#   # once the array is over:
#   Rscript validation/genotypes/R/61_tuning_collect.R --out="$OUT"
# With OpenMP (Linux), the chains of a run share its CPUs: the run time then depends on the CPUs
# given, not the results (each chain has its own seed). The choice rule uses the CPU time (summed
# over the threads) or the chain steps (`tuning.plateau.cost`); do not mix runs of different node
# types in one grid. The longest run (8 chains x 4,000 steps) takes 2.4 min on one core for the
# cell lines (1,313 cells, measured) and about 35 min for a patient of 12,500 cells (estimated from a
# 4 x 2,000 run). A run uses two R processes (the task and COMPASS, measured under /usr/bin/time:
# GNU time on Linux), about 2.5 GB in all. A finished run is not run again.
#SBATCH --job-name=compass_tuning
#SBATCH --cpus-per-task=8
#SBATCH --mem=4G
#SBATCH --time=02:00:00

set -euo pipefail
: "${VALIDATION_OUT:?Set VALIDATION_OUT to the folder prepared by 10_prepare.R}"
: "${SLURM_ARRAY_TASK_ID:?Submit this script as a Slurm array}"

# Load R here if the cluster provides it as a module (the name depends on the site).
Rscript validation/genotypes/R/60_tuning_task.R "$SLURM_ARRAY_TASK_ID" --out="$VALIDATION_OUT"
