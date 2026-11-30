#!/usr/bin/env Rscript
# Every step for a patient file (README.md, "Patient"), on this machine: preparation (sex,
# variants of the bulk, pseudobulk), single-cell analysis with the steps of the application,
# masking of the genotypes and copy number of the clones. Stops after the preparation while the
# configuration has no sex: check sex_evidence.csv, set compass.patient_sex, run again.
# Run from reproducibility/:
#   Rscript validation/patient/R/run_patient_local.R --config=data/patient_<id>.yml
script_dir <- local({
    file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
    if (length(file_arg) > 0L) dirname(sub("^--file=", "", file_arg[1L])) else "validation/patient/R"
})
source(file.path(script_dir, "..", "..", "common", "00_common.R"))
Sys.setenv(VALIDATION_CONFIG = config_path())
cfg <- read_validation_config()

rscript <- file.path(R.home("bin"), "Rscript")
# A script of the validation, by its path from validation/ (validation_dir())
run <- function(name, ...) {
    message("Running ", name)
    printed <- system2(rscript, c(file.path(validation_dir(), name), ...), stdout = TRUE)
    status <- attr(printed, "status")
    if (!is.null(status) && status != 0L) {
        stop(name, " failed.", call. = FALSE)
    }
    trimws(utils::tail(printed, 1L))
}
folders <- c(pseudobulk = run("patient/R/50_patient_prepare.R"))
if (is.null(cfg$compass$patient_sex)) {
    message("Sex inferred in ", folders[["pseudobulk"]], "/sex_evidence.csv: set compass.patient_sex in the configuration and run again.")
    quit(save = "no", status = 0L)
}
folders[["singlecell"]] <- run("patient/R/51_patient_singlecell.R")
folders[["masking"]] <- run("genotypes/R/run_local.R")
folders[["cnv"]] <- run("cnv/R/run_cnv_local.R")
writeLines(sprintf("%s: %s", names(folders), folders))
