#!/usr/bin/env Rscript
# Runs the evaluation of the copy number of the clones on this machine (README.md, "Copy
# number"): preparation (one COMPASS run), masking, published reference (internet access) and
# collection, in a new dated folder under results/validation/cnv/. Run from reproducibility/:
#   Rscript validation/R/run_cnv_local.R
script_dir <- local({
    file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
    if (length(file_arg) > 0L) dirname(sub("^--file=", "", file_arg[1L])) else "validation/R"
})
source(file.path(script_dir, "00_common.R"))

rscript <- file.path(R.home("bin"), "Rscript")
run <- function(name, ...) {
    printed <- system2(rscript, c(file.path(script_dir, name), ...), stdout = TRUE)
    status <- attr(printed, "status")
    if (!is.null(status) && status != 0L) {
        stop(name, " failed.", call. = FALSE)
    }
    printed
}
out <- trimws(utils::tail(run("40_cnv_prepare.R"), 1L))
for (name in c("41_cnv_masking.R", "42_cnv_reference.R", "43_cnv_collect.R")) {
    message("Running ", name)
    run(name, paste0("--out=", out))
}
cat(out, "\n", sep = "")
