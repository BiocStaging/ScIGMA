#!/usr/bin/env Rscript
# Measures added after a tuning grid was run (README.md, "Tuning"), computed again from the saved
# genotypes of each run without running COMPASS: the hidden genotypes are drawn again with the same
# mask (fraction and seed of `tuning.masking`) and judged with the metrics of the package. Writes
# tuning_extra_<task>.csv (F1 of WT, HET and HOM, F1 averaged over WT and HET, balanced accuracy over
# WT and HET) beside each run; 61_tuning_collect.R and 62_tuning_merge.R read them. The accuracy and
# the balanced accuracy computed again must equal the stored ones (same mask, same calls), or the
# script stops. Run from reproducibility/, on a folder prepared by 10_prepare.R:
#   Rscript validation/genotypes/R/63_tuning_rescore.R --out=<folder> [--config=<file>]
script_dir <- local({
    file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
    if (length(file_arg) > 0L) dirname(sub("^--file=", "", file_arg[1L])) else "validation/genotypes/R"
})
source(file.path(script_dir, "..", "..", "common", "00_common.R"))

args <- commandArgs(trailingOnly = TRUE)
cfg <- read_validation_config()
out <- output_dir_arg(args)
if (is.null(out) || !file.exists(file.path(out, "inputs.rds"))) {
    stop("Give the folder of the runs (prepared by 10_prepare.R) with --out=.", call. = FALSE)
}
load_scigma()
prepared <- readRDS(file.path(out, "inputs.rds"))
cells <- prepared$populations[[cfg$tuning$population]]
metrics_files <- list.files(out, "^tuning_metrics_[0-9]+\\.csv$", full.names = TRUE)
for (file in metrics_files) {
    stored <- utils::read.csv(file, stringsAsFactors = FALSE)
    stored <- stored[stored$method == "COMPASS", ]
    task <- stored$task[1L]
    genotypes <- readRDS(file.path(out, sprintf("tuning_genotypes_%s.rds", task_label(task))))
    # The saved genotypes replay the run: a doublet has no genotype
    replay <- function(inputs, seed, chains, chain_length, patient_sex) {
        list(genotype = genotypes, doublet = stats::setNames(colSums(is.na(genotypes)) == nrow(genotypes), colnames(genotypes)))
    }
    result <- v("validation_masking_task")(
        inputs = prepared$inputs,
        native = prepared$native,
        known = prepared$known,
        confident = prepared$confident,
        cells = cells,
        fraction = cfg$tuning$masking$fraction,
        mask_seed = as.integer(cfg$tuning$masking$seed),
        mcmc_seed = stored$seed[1L],
        compass = list(chains = stored$chains[1L], chain_length = stored$chain_length[1L], patient_sex = cfg$compass$patient_sex),
        runner = replay,
        with_baselines = FALSE
    )
    again <- result$metrics[result$metrics$method == "COMPASS", ]
    if (abs(again$accuracy - stored$accuracy) > 1e-9 || abs(again$balanced_accuracy - stored$balanced_accuracy) > 1e-9 ||
        again$n_judged != stored$n_judged) {
        stop("Run ", task, ": the metrics computed again differ from the stored ones (not the same mask or calls).", call. = FALSE)
    }
    extra <- data.frame(
        task = task,
        f1_wt = again$f1_wt, f1_het = again$f1_het, f1_hom = again$f1_hom, f1_wt_het = again$f1_wt_het,
        balanced_accuracy_wt_het = again$balanced_accuracy_wt_het
    )
    utils::write.csv(extra, file.path(out, sprintf("tuning_extra_%s.csv", task_label(task))), row.names = FALSE)
}
message(sprintf("%d runs scored again in %s", length(metrics_files), out))
