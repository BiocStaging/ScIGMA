#!/usr/bin/env Rscript
# Runs the tuning grid of COMPASS on this machine (README.md, "Tuning"): the preparation
# (10_prepare.R, into a new folder under results/validation/[<output_kind>/]tuning/), every run in
# its own R process, `--jobs` at a time and the longest first, then the collection
# (61_tuning_collect.R). A failed run does not stop the others; a finished run is not run again,
# so the same command with --out= resumes an interrupted folder. Run from reproducibility/:
#   Rscript validation/genotypes/R/run_tuning_local.R --jobs=6                   # new dated folder
#   Rscript validation/genotypes/R/run_tuning_local.R --jobs=6 --out=<folder>    # resume
#   Rscript validation/genotypes/R/run_tuning_local.R --tasks=1,7 --jobs=2       # only these runs (pilot)
#   Rscript validation/genotypes/R/run_tuning_local.R --config=<file>            # another configuration
# Each run uses one core (macOS: COMPASS is compiled without OpenMP), so --jobs is at most the
# number of performance cores.
script_dir <- local({
    file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
    if (length(file_arg) > 0L) dirname(sub("^--file=", "", file_arg[1L])) else "validation/genotypes/R"
})
source(file.path(script_dir, "..", "..", "common", "00_common.R"))
# The scripts started below read the same configuration (--config=<file>, README.md)
Sys.setenv(VALIDATION_CONFIG = config_path())

args <- commandArgs(trailingOnly = TRUE)
cfg <- read_validation_config()
if (is.null(cfg$tuning)) {
    stop("The configuration has no `tuning` section.", call. = FALSE)
}
rscript <- file.path(R.home("bin"), "Rscript")
script <- function(name) file.path(script_dir, name)
jobs_arg <- sub("^--jobs=", "", grep("^--jobs=", args, value = TRUE))
jobs <- if (length(jobs_arg) > 0L) suppressWarnings(as.integer(jobs_arg[[1L]])) else 1L
if (is.na(jobs) || jobs < 1L) {
    stop("--jobs takes a positive whole number.", call. = FALSE)
}

out <- output_dir_arg(args)
if (is.null(out)) {
    out <- new_output_dir("genotypes/tuning", cfg)
    dir.create(file.path(out, "logs"), showWarnings = FALSE)
    log <- file.path(out, "logs", "prepare.log")
    message("Preparing ", out)
    status <- system2(rscript, c(script("10_prepare.R"), paste0("--out=", out)), stdout = log, stderr = log)
    if (!identical(as.integer(status), 0L)) {
        stop("The preparation failed: see ", log, call. = FALSE)
    }
} else if (!file.exists(file.path(out, "inputs.rds"))) {
    stop("This folder has not been prepared: ", out, call. = FALSE)
}
dir.create(file.path(out, "logs"), showWarnings = FALSE)
if (!file.exists(file.path(out, "tuning_grid.csv"))) {
    utils::write.csv(tuning_grid(cfg), file.path(out, "tuning_grid.csv"), row.names = FALSE)
}

grid <- tuning_grid(cfg)
selected <- sub("^--tasks=", "", grep("^--tasks=", args, value = TRUE))
if (length(selected) > 0L) {
    grid <- grid[grid$task %in% as.integer(strsplit(selected[[1L]], ",", fixed = TRUE)[[1L]]), ]
}
# The longest runs first: the last ones to finish are short, so the cores stay busy
grid <- grid[order(-grid$cost, grid$task), ]
message(sprintf(
    "%d runs, %s chain steps in all, %d at a time",
    nrow(grid), format(sum(grid$cost), big.mark = ","), jobs
))
started <- Sys.time()
# Recorded with each run: the time of a run depends on the number of runs at the same time
Sys.setenv(TUNING_JOBS = jobs)
run_one <- function(task) {
    log <- file.path(out, "logs", sprintf("tuning_%s.log", task_label(task)))
    status <- system2(rscript, c(script("60_tuning_task.R"), task, paste0("--out=", out)), stdout = log, stderr = log)
    ok <- identical(as.integer(status), 0L)
    message(sprintf(
        "Run %d %s (%.0f min since the start)",
        task, if (ok) "done" else paste("failed: see", log), as.numeric(difftime(Sys.time(), started, units = "mins"))
    ))
    ok
}
# Forked workers only start Rscript processes: no package, no HDF5 file is open in the parent
done <- unlist(parallel::mclapply(grid$task, run_one, mc.cores = jobs, mc.preschedule = FALSE))
failed <- grid$task[!vapply(done, isTRUE, logical(1))]
message(sprintf("Runs over in %.1f h", as.numeric(difftime(Sys.time(), started, units = "hours"))))
system2(rscript, c(script("61_tuning_collect.R"), paste0("--out=", out)))
if (length(failed) > 0L) {
    message("Failed runs: ", paste(sort(failed), collapse = ", "))
}
cat(out, "\n", sep = "")
