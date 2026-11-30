#!/usr/bin/env Rscript
# One task of the masking experiment (README.md): a share of the known genotypes of a
# population is hidden (reads and native call), COMPASS runs on what is left, and the
# hidden genotypes with a confident call are judged against it, with the baselines B0
# (most frequent genotype), B2 (nearest cells) and B3 (nearest profile) on the same
# genotypes. A task is one population, fraction, mask seed and MCMC seed (validation.yml).
# Run from reproducibility/, on a folder made by 10_prepare.R:
#   Rscript validation/genotypes/R/20_task.R --count
#   Rscript validation/genotypes/R/20_task.R <task> --out=<folder>
# A task whose results are in the folder is not run again (nothing is overwritten).
script_dir <- local({
    file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
    if (length(file_arg) > 0L) dirname(sub("^--file=", "", file_arg[1L])) else "validation/genotypes/R"
})
source(file.path(script_dir, "..", "..", "common", "00_common.R"))

args <- commandArgs(trailingOnly = TRUE)
cfg <- read_validation_config()
grid <- task_grid(cfg)
if ("--count" %in% args) {
    cat(nrow(grid), "\n", sep = "")
    quit(save = "no", status = 0L)
}
task_arg <- args[!startsWith(args, "--")]
task <- suppressWarnings(as.integer(
    if (length(task_arg) > 0L) task_arg[[1L]] else Sys.getenv("SLURM_ARRAY_TASK_ID", NA)
))
if (is.na(task) || task < 1L || task > nrow(grid)) {
    stop(sprintf("Give a task number between 1 and %d.", nrow(grid)), call. = FALSE)
}
out <- output_dir_arg(args)
if (is.null(out) || !file.exists(file.path(out, "inputs.rds"))) {
    stop("Give the folder made by 10_prepare.R with --out= (or VALIDATION_OUT).", call. = FALSE)
}
label <- task_label(task)
result_file <- function(prefix) file.path(out, sprintf("%s_%s.csv", prefix, label))
if (file.exists(result_file("metrics"))) {
    message("Task ", task, " is done already.")
    quit(save = "no", status = 0L)
}
spec <- grid[task, ]
message(sprintf(
    "Task %d of %d: %s cells, %.0f%% of the known genotypes hidden, mask seed %d, MCMC seed %d",
    task, nrow(grid), spec$population, 100 * spec$fraction, spec$mask_seed, spec$mcmc_seed
))

load_scigma()
prepared <- readRDS(file.path(out, "inputs.rds"))
cells <- prepared$populations[[spec$population]]
prefix <- file.path(out, "compass", paste0("task_", label), "run")
runner <- function(inputs, seed, chains, chain_length, patient_sex) {
    v("validation_run_compass")(inputs, seed, chains, chain_length, patient_sex, prefix = prefix)
}
result <- v("validation_masking_task")(
    inputs = prepared$inputs,
    native = prepared$native,
    known = prepared$known,
    confident = prepared$confident,
    cells = cells,
    fraction = spec$fraction,
    mask_seed = spec$mask_seed,
    mcmc_seed = spec$mcmc_seed,
    compass = list(
        chains = as.integer(cfg$compass$chains),
        chain_length = as.integer(cfg$compass$chain_length),
        patient_sex = cfg$compass$patient_sex
    ),
    baselines = list(
        knn_k = as.integer(cfg$baselines$knn$k),
        knn_min_shared = as.integer(cfg$baselines$knn$min_shared),
        profiles_min_share = cfg$baselines$profiles$min_share
    ),
    bootstrap = list(replicates = as.integer(cfg$bootstrap$replicates), seed = as.integer(cfg$bootstrap$seed)),
    runner = runner
)

# The metrics are written last: their file marks a finished task
with_spec <- function(x) {
    if (is.null(x) || nrow(x) == 0L) {
        return(NULL)
    }
    cbind(spec[rep(1L, nrow(x)), , drop = FALSE], x, row.names = NULL)
}
write_result <- function(x, prefix) {
    x <- with_spec(x)
    if (!is.null(x)) {
        utils::write.csv(x, result_file(prefix), row.names = FALSE)
    }
}
write_result(result$calls, "calls")
write_result(result$paired, "paired")
write_result(result$intervals, "intervals")
write_result(result$summary, "summary")
write_result(result$metrics, "metrics")
compass <- result$metrics[result$metrics$method == "COMPASS", ]
message(sprintf(
    "Task %d done in %.0f s: %d genotypes hidden, %d judged; COMPASS balanced accuracy %.3f, coverage %.3f",
    task, result$summary$seconds, result$summary$n_hidden, result$summary$n_judged,
    compass$balanced_accuracy, compass$coverage
))
