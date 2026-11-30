#!/usr/bin/env Rscript
# One COMPASS run in an R process of its own, so that its time and memory are measured apart from
# the rest of a task (run_compass_process() of 00_common.R starts it under the time utility).
#   Rscript validation/genotypes/R/compass_process.R <job.rds> <result.rds>
# The job holds the inputs, the seed, the chains, the chain length, the sex and the output prefix.
# The result holds the posteriors, the time of COMPASS (elapsed; CPU = user + system over all the
# threads of the process) and the memory of the process just before COMPASS (resident set size).
script_dir <- local({
    file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
    if (length(file_arg) > 0L) dirname(sub("^--file=", "", file_arg[1L])) else "validation/genotypes/R"
})
source(file.path(script_dir, "..", "..", "common", "00_common.R"))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) {
    stop("Give the job file and the result file.", call. = FALSE)
}
load_scigma()
job <- readRDS(args[[1L]])
invisible(gc(full = TRUE))
baseline <- ps::ps_memory_info()[["rss"]]
started <- proc.time()
posteriors <- v("validation_run_compass")(
    job$inputs, job$seed, job$chains, job$chain_length, job$patient_sex,
    prefix = job$prefix
)
used <- proc.time() - started
saveRDS(
    list(
        posteriors = posteriors,
        compass_elapsed_s = unname(used[["elapsed"]]),
        compass_cpu_s = unname(used[["user.self"]] + used[["sys.self"]]),
        baseline_rss_mb = baseline / 2^20
    ),
    args[[2L]]
)
