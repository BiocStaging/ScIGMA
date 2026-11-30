#!/usr/bin/env Rscript
# One run of the tuning grid of COMPASS (README.md, "Tuning"): a number of chains, a chain
# length and a seed, on the input prepared by 10_prepare.R with the share of the known genotypes
# of `tuning.masking` hidden (the same mask for every run). Writes the accuracy on the hidden
# genotypes, the scores of the chains, the time and the peak memory of COMPASS (run in a process
# of its own under the time utility) and the imputed genotypes (for the agreement between runs).
# Run from reproducibility/:
#   Rscript validation/genotypes/R/60_tuning_task.R --count [--config=<file>]
#   Rscript validation/genotypes/R/60_tuning_task.R <task> --out=<folder> [--config=<file>]
# A run whose results are in the folder is not run again.
script_dir <- local({
    file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
    if (length(file_arg) > 0L) dirname(sub("^--file=", "", file_arg[1L])) else "validation/genotypes/R"
})
source(file.path(script_dir, "..", "..", "common", "00_common.R"))

args <- commandArgs(trailingOnly = TRUE)
cfg <- read_validation_config()
grid <- tuning_grid(cfg)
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
    stop("Give the folder prepared by 10_prepare.R with --out= (or VALIDATION_OUT).", call. = FALSE)
}
label <- task_label(task)
result_file <- function(prefix, extension = "csv") file.path(out, sprintf("tuning_%s_%s.%s", prefix, label, extension))
if (file.exists(result_file("metrics"))) {
    message("Run ", task, " is done already.")
    quit(save = "no", status = 0L)
}
spec <- grid[task, ]
message(sprintf("Run %d of %d: %d chains x %d steps, seed %d", task, nrow(grid), spec$chains, spec$chain_length, spec$seed))

load_scigma()
prepared <- readRDS(file.path(out, "inputs.rds"))
cells <- prepared$populations[[cfg$tuning$population]]
if (is.null(cells)) {
    stop(sprintf(
        "The population \"%s\" of `tuning` was not prepared (populations: %s).",
        cfg$tuning$population, paste(names(prepared$populations), collapse = ", ")
    ), call. = FALSE)
}
prefix <- file.path(out, "compass", paste0("tuning_", label), "run")
genotypes <- NULL
resources <- NULL
# COMPASS runs in a process of its own, under the time utility: its time and peak memory
runner <- function(inputs, seed, chains, chain_length, patient_sex) {
    run <- run_compass_process(inputs, seed, chains, chain_length, patient_sex, prefix = prefix)
    genotypes <<- run$posteriors$genotype
    resources <<- run$resources
    run$posteriors
}
result <- v("validation_masking_task")(
    inputs = prepared$inputs,
    native = prepared$native,
    known = prepared$known,
    confident = prepared$confident,
    cells = cells,
    fraction = cfg$tuning$masking$fraction,
    mask_seed = as.integer(cfg$tuning$masking$seed),
    mcmc_seed = spec$seed,
    compass = list(chains = spec$chains, chain_length = spec$chain_length, patient_sex = cfg$compass$patient_sex),
    runner = runner,
    with_baselines = FALSE
)
metrics <- result$metrics
metrics$balanced_accuracy_wt_het <- rowMeans(cbind(metrics$recall_wt, metrics$recall_het), na.rm = TRUE)
metrics <- cbind(
    spec, metrics,
    seconds = result$summary$seconds, n_hidden = result$summary$n_hidden,
    resources,
    jobs = suppressWarnings(as.integer(Sys.getenv("TUNING_JOBS", NA))),
    row.names = NULL
)
scores <- v("validation_chain_scores")(prefix)
if (!is.null(scores)) {
    utils::write.csv(cbind(spec[rep(1L, nrow(scores)), ], scores, row.names = NULL), result_file("scores"), row.names = FALSE)
}
saveRDS(genotypes, result_file("genotypes", "rds"))
# The metrics are written last: their file marks a finished run
utils::write.csv(metrics, result_file("metrics"), row.names = FALSE)
message(sprintf(
    "Run %d done: COMPASS %.1f s elapsed, %.1f s CPU, peak memory %.0f MB (%.0f MB above the process before COMPASS); balanced accuracy over WT and HET %.3f, best score %.1f",
    task, metrics$compass_elapsed_s, metrics$compass_cpu_s, metrics$peak_rss_mb, metrics$compass_rss_mb,
    metrics$balanced_accuracy_wt_het, if (is.null(scores)) NA_real_ else max(scores$log_score)
))
