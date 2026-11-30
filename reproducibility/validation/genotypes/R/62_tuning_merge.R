#!/usr/bin/env Rscript
# Merges tuning grids run on the same input (README.md, "Tuning"), e.g. a sub-grid of one more chain
# length, into a new folder, then collects it with 61_tuning_collect.R. The runs keep their files;
# the runs of the k-th folder are numbered from 1000 x (k - 1) + 1. The folders must share the
# prepared input (same counts of cells and calls), the mask and the population; a configuration
# (chains, length, seed) found in two folders is taken from the first. Run from reproducibility/:
#   Rscript validation/genotypes/R/62_tuning_merge.R <folder> <folder> [...] [--config=<file>]
# The merged configuration (union of the chains, lengths and seeds; the choice rule from the current
# configuration; the rest from the first folder) is written to the new folder, under results/validation/[<output_kind>/]tuning_merged/<date_time>/.
script_dir <- local({
    file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
    if (length(file_arg) > 0L) dirname(sub("^--file=", "", file_arg[1L])) else "validation/genotypes/R"
})
source(file.path(script_dir, "..", "..", "common", "00_common.R"))

args <- commandArgs(trailingOnly = TRUE)
folders <- normalizePath(args[!startsWith(args, "--")], mustWork = TRUE)
if (length(folders) < 2L) {
    stop("Give at least two folders of tuning runs.", call. = FALSE)
}
config_of <- function(folder) {
    file <- list.files(folder, "\\.yml$", full.names = TRUE)
    if (length(file) != 1L) {
        stop("Expected one configuration file in ", folder, call. = FALSE)
    }
    config::get(file = file)
}
configs <- lapply(folders, config_of)
same <- function(get) all(vapply(configs[-1L], function(x) identical(get(x), get(configs[[1L]])), logical(1)))
if (!same(function(x) x$tuning$masking) || !same(function(x) x$tuning$population) || !same(function(x) x$dataset$file)) {
    stop("The folders differ in their file, mask or population.", call. = FALSE)
}
counts <- lapply(folders, function(f) {
    list(cells = utils::read.csv(file.path(f, "counts_cells.csv")), calls = utils::read.csv(file.path(f, "counts_calls.csv")))
})
if (!all(vapply(counts[-1L], function(x) identical(x, counts[[1L]]), logical(1)))) {
    stop("The prepared inputs differ (counts_cells.csv or counts_calls.csv).", call. = FALSE)
}

cfg <- configs[[1L]]
# The choice rule is the one of the current configuration (--config=, else validation.yml): it may have
# been set after the runs
cfg$tuning$plateau <- read_validation_config()$tuning$plateau
union_of <- function(name) sort(unique(unlist(lapply(configs, function(x) x$tuning[[name]]))))
cfg$tuning$chains <- as.integer(union_of("chains"))
cfg$tuning$chain_lengths <- as.integer(union_of("chain_lengths"))
cfg$tuning$seeds <- as.integer(union_of("seeds"))
out <- new_output_dir("genotypes/tuning_merged", cfg)
merged_config <- file.path(out, "tuning_merged.yml")
yaml::write_yaml(list(default = cfg), merged_config)
for (f in seq_along(counts[[1L]])) {
    utils::write.csv(counts[[1L]][[f]], file.path(out, sprintf("counts_%s.csv", names(counts[[1L]])[f])), row.names = FALSE)
}

seen <- character(0)
sources <- list()
for (k in seq_along(folders)) {
    offset <- 1000L * (k - 1L)
    metrics <- list.files(folders[k], "^tuning_metrics_[0-9]+\\.csv$", full.names = TRUE)
    for (file in metrics) {
        run <- utils::read.csv(file, stringsAsFactors = FALSE)
        key <- paste(run$chains[1L], run$chain_length[1L], run$seed[1L])
        if (key %in% seen) {
            warning("Run ", key, " of ", folders[k], " is in an earlier folder: left out.", call. = FALSE)
            next
        }
        seen <- c(seen, key)
        old <- run$task[1L]
        new <- old + offset
        run$task <- new
        utils::write.csv(run, file.path(out, sprintf("tuning_metrics_%s.csv", task_label(new))), row.names = FALSE)
        scores_file <- file.path(folders[k], sprintf("tuning_scores_%s.csv", task_label(old)))
        if (file.exists(scores_file)) {
            scores <- utils::read.csv(scores_file, stringsAsFactors = FALSE)
            scores$task <- new
            utils::write.csv(scores, file.path(out, sprintf("tuning_scores_%s.csv", task_label(new))), row.names = FALSE)
        }
        extra_file <- file.path(folders[k], sprintf("tuning_extra_%s.csv", task_label(old)))
        if (file.exists(extra_file)) {
            extra <- utils::read.csv(extra_file, stringsAsFactors = FALSE)
            extra$task <- new
            utils::write.csv(extra, file.path(out, sprintf("tuning_extra_%s.csv", task_label(new))), row.names = FALSE)
        }
        file.copy(
            file.path(folders[k], sprintf("tuning_genotypes_%s.rds", task_label(old))),
            file.path(out, sprintf("tuning_genotypes_%s.rds", task_label(new)))
        )
        sources[[length(sources) + 1L]] <- data.frame(task = new, source_folder = folders[k], source_task = old)
    }
}
utils::write.csv(do.call(rbind, sources), file.path(out, "tuning_merged_sources.csv"), row.names = FALSE)
message(sprintf("%d runs from %d folders merged into %s", length(seen), length(folders), out))
status <- system2(
    file.path(R.home("bin"), "Rscript"),
    c(file.path(script_dir, "61_tuning_collect.R"), paste0("--out=", out), paste0("--config=", merged_config))
)
if (!identical(as.integer(status), 0L)) {
    stop("The collection of the merged folder failed.", call. = FALSE)
}
cat(out, "\n", sep = "")
