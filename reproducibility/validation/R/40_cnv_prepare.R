#!/usr/bin/env Rscript
# Prepares the evaluation of the copy number of the clones (README.md, "Copy number"): the
# 4-cell-lines file filtered as the pipeline does, the amplicon counts kept by the CNV filters
# of the pipeline, and the line of each cell: from the labels file (`cnv.identity: labels`) or
# from the nodes of one COMPASS run named after their TP53 genotypes (`compass`). The COMPASS run
# is made in both cases, to compare the two identities. The profile of the full data is the
# reference of the masking. Run from reproducibility/; the last line printed is the folder:
#   Rscript validation/R/40_cnv_prepare.R [--out=<empty folder>]
script_dir <- local({
    file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
    if (length(file_arg) > 0L) dirname(sub("^--file=", "", file_arg[1L])) else "validation/R"
})
source(file.path(script_dir, "00_common.R"))

args <- commandArgs(trailingOnly = TRUE)
cfg <- read_validation_config()
out <- output_dir_arg(args)
if (is.null(out)) {
    out <- new_output_dir("cnv")
} else {
    dir.create(out, recursive = TRUE, showWarnings = FALSE)
    if (file.exists(file.path(out, "cnv_inputs.rds"))) {
        stop("This folder has been prepared already: ", out, call. = FALSE)
    }
}
load_scigma()
write_session_info(out)
invisible(file.copy(file.path(validation_dir(), "validation.yml"), file.path(out, "validation.yml"), overwrite = FALSE))
cnv <- cfg$cnv

# ---- Amplicon counts of the CNV analysis
obj <- load_filtered_object(cfg)
filtered <- v("filter_cnv_matrix_by_completeness")(
    obj,
    amp_completeness = cnv$filters$completeness,
    amp_readDepth = cnv$filters$read_depth,
    amp_meanCellRead = cnv$filters$mean_read_depth
)
counts <- as.matrix(filtered$filtered_cnv_mtx)
storage.mode(counts) <- "double"
amplicons <- v("amplicon_gene_table")(obj$mae)
genes <- stats::setNames(as.character(amplicons$symbol), amplicons$dna_id)[rownames(counts)]
if (anyNA(genes)) {
    warning(sum(is.na(genes)), " amplicons without gene are left out of the profiles by gene.", call. = FALSE)
}

# ---- Lines of the COMPASS nodes, named after their TP53 genotypes
variants <- unlist(cfg$variants)
inputs <- suppressMessages(v("prepare_compass_inputs")(obj, variants))
posteriors <- v("validation_run_compass")(
    inputs,
    seed = as.integer(cnv$compass_seed),
    chains = as.integer(cfg$compass$chains),
    chain_length = as.integer(cfg$compass$chain_length),
    patient_sex = cfg$compass$patient_sex,
    prefix = file.path(out, "compass", "run")
)
signature_of <- function(genotypes) apply(genotypes, 2L, paste, collapse = ",")
line_signatures <- vapply(cnv$lines, function(g) paste(as.integer(g), collapse = ","), character(1L))
cell_signatures <- signature_of(posteriors$genotype)
compass_lines <- stats::setNames(names(line_signatures)[match(cell_signatures, line_signatures)], names(cell_signatures))
compass_lines[posteriors$doublet[names(compass_lines)]] <- NA_character_
unmatched <- setdiff(unique(cell_signatures[!posteriors$doublet[names(cell_signatures)]]), line_signatures)
if (length(unmatched) > 0L) {
    warning("Nodes whose genotypes match no line: ", paste(unmatched, collapse = "; "), call. = FALSE)
}

# ---- Identity of the cells used by the evaluation
labels <- read_cell_labels(cfg)
identity <- cnv$identity
if (identical(identity, "labels")) {
    if (is.null(labels)) {
        stop("`cnv.identity` is labels but the labels file is absent.", call. = FALSE)
    }
    kept_labels <- read_cell_labels(cfg, drop_excluded = TRUE)
    clones <- kept_labels[!is.na(kept_labels) & kept_labels %in% names(cnv$lines)]
} else {
    clones <- compass_lines[!is.na(compass_lines)]
}
clones <- clones[names(clones) %in% colnames(counts)]
# Both identities side by side (all the cells of the CNV filters)
if (!is.null(labels)) {
    cells <- colnames(counts)
    crossing <- as.data.frame(table(
        labels = ifelse(is.na(labels[cells]), "absent", labels[cells]),
        compass = ifelse(posteriors$doublet[cells] %in% TRUE, "doublet", ifelse(is.na(compass_lines[cells]), "unmatched", compass_lines[cells]))
    ))
    utils::write.csv(crossing[crossing$Freq > 0L, ], file.path(out, "cnv_identity_crossing.csv"), row.names = FALSE)
}
ref_line <- cnv$reference_line
if (!ref_line %in% clones) {
    stop("The reference line ", ref_line, " has no cell.", call. = FALSE)
}
counts <- counts[, names(clones), drop = FALSE]

# ---- Profile of the full data
full <- v("validation_cnv_profile")(counts, clones, ref_line, genes)
saveRDS(
    list(counts = counts, clones = clones, genes = genes, ref_line = ref_line, full = full, identity = identity),
    file.path(out, "cnv_inputs.rds")
)
long <- function(profile, level) {
    data.frame(
        level = level,
        feature = rep(rownames(profile), ncol(profile)),
        line = rep(colnames(profile), each = nrow(profile)),
        ploidy = as.vector(profile),
        stringsAsFactors = FALSE
    )
}
utils::write.csv(
    rbind(long(full$amplicon, "amplicon"), long(full$gene, "gene")),
    file.path(out, "cnv_profile_full.csv"),
    row.names = FALSE
)
cell_counts <- data.frame(
    line = names(table(clones)),
    n_cells = as.integer(table(clones)),
    stringsAsFactors = FALSE
)
cell_counts$identity <- identity
cell_counts <- rbind(
    cell_counts,
    data.frame(
        line = "cells of the CNV filters without a line",
        n_cells = ncol(filtered$filtered_cnv_mtx) - length(clones),
        identity = identity
    )
)
utils::write.csv(cell_counts, file.path(out, "cnv_counts.csv"), row.names = FALSE)
message(sprintf(
    "%d amplicons (%d genes), %d cells: %s",
    nrow(counts), length(unique(stats::na.omit(genes))), ncol(counts),
    paste(sprintf("%s %d", names(table(clones)), as.integer(table(clones))), collapse = ", ")
))
cat(out, "\n", sep = "")
