#!/usr/bin/env Rscript
# Runs the whole masking experiment on this machine (README.md): the preparation, every
# task in its own R process (a failed task does not stop the others) and the collection.
# A finished task is not run again, so the same command resumes an interrupted folder.
# Run from reproducibility/:
#   Rscript validation/R/run_local.R                  # new dated folder
#   Rscript validation/R/run_local.R --out=<folder>   # resume
#   Rscript validation/R/run_local.R --tasks=1,3,10   # only these tasks (pilot)
#   Rscript validation/R/run_local.R --config=<file>  # another configuration (e.g. a patient)
script_dir <- local({
    file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
    if (length(file_arg) > 0L) dirname(sub("^--file=", "", file_arg[1L])) else "validation/R"
})
source(file.path(script_dir, "00_common.R"))
# The scripts started below read the same configuration (--config=<file>, README.md)
Sys.setenv(VALIDATION_CONFIG = config_path())

args <- commandArgs(trailingOnly = TRUE)
cfg <- read_validation_config()
rscript <- file.path(R.home("bin"), "Rscript")
script <- function(name) file.path(script_dir, name)

out <- output_dir_arg(args)
if (is.null(out)) {
    printed <- system2(rscript, script("10_prepare.R"), stdout = TRUE)
    status <- attr(printed, "status")
    if (!is.null(status) && status != 0L) {
        stop("The preparation failed.", call. = FALSE)
    }
    out <- trimws(utils::tail(printed, 1L))
} else if (!file.exists(file.path(out, "inputs.rds"))) {
    stop("This folder has not been prepared: ", out, call. = FALSE)
}

grid <- task_grid(cfg)
tasks <- grid$task
selected <- sub("^--tasks=", "", grep("^--tasks=", args, value = TRUE))
if (length(selected) > 0L) {
    tasks <- intersect(tasks, as.integer(strsplit(selected[[1L]], ",", fixed = TRUE)[[1L]]))
}
dir.create(file.path(out, "logs"), showWarnings = FALSE)
failed <- integer(0)
for (task in tasks) {
    log <- file.path(out, "logs", sprintf("task_%s.log", task_label(task)))
    status <- system2(rscript, c(script("20_task.R"), task, paste0("--out=", out)), stdout = log, stderr = log)
    if (!identical(as.integer(status), 0L)) {
        failed <- c(failed, task)
        message("Task ", task, " failed: see ", log)
    } else {
        message("Task ", task, " of ", nrow(grid), " done")
    }
}
system2(rscript, c(script("30_collect.R"), paste0("--out=", out)))
if (length(failed) > 0L) {
    message("Failed tasks: ", paste(failed, collapse = ", "))
}
cat(out, "\n", sep = "")
