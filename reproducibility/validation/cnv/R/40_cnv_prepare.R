#!/usr/bin/env Rscript
# Prepares the evaluation of the copy number of the clones (README.md, "Copy number"): the
# 4-cell-lines file filtered as the pipeline does, the amplicon counts kept by the CNV filters
# of the pipeline, and the line of each cell: from the labels file (`cnv.identity: labels`) or
# from the nodes of one COMPASS run named after their TP53 genotypes (`compass`). The COMPASS run
# is made in both cases, to compare the two identities. The profile of the full data is the
# reference of the masking. Run from reproducibility/; the last line printed is the folder:
#   Rscript validation/cnv/R/40_cnv_prepare.R [--out=<empty folder>]
script_dir <- local({
    file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
    if (length(file_arg) > 0L) dirname(sub("^--file=", "", file_arg[1L])) else "validation/cnv/R"
})
source(file.path(script_dir, "..", "..", "common", "00_common.R"))

args <- commandArgs(trailingOnly = TRUE)
cfg <- read_validation_config()
out <- output_dir_arg(args)
if (is.null(out)) {
    out <- new_output_dir("cnv", cfg)
} else {
    dir.create(out, recursive = TRUE, showWarnings = FALSE)
    if (file.exists(file.path(out, "cnv_inputs.rds"))) {
        stop("This folder has been prepared already: ", out, call. = FALSE)
    }
}
load_scigma()
write_session_info(out)
copy_config(out)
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

# ---- Identity of the cells used by the evaluation
#   labels:  the labels file of the configuration (doublets and undetermined cells left out)
#   compass: the nodes of one COMPASS run, named after their genotypes (`cnv.lines`)
#   native:  the clones of the native calls (cells with every selected call known), the clone
#            wild type at every variant named after `cnv.reference_line`; clones of fewer than
#            `cnv.min_clone_cells` cells are left out
labels <- read_cell_labels(cfg)
identity <- cnv$identity
variants <- unlist(cfg$variants)
compass_lines <- NULL
posteriors <- NULL
if (identical(identity, "compass") || (!is.null(labels) && !is.null(cnv$lines))) {
    inputs <- suppressMessages(v("prepare_compass_inputs")(obj, variants))
    posteriors <- v("validation_run_compass")(
        inputs,
        seed = as.integer(cnv$compass_seed),
        chains = as.integer(cfg$compass$chains),
        chain_length = as.integer(cfg$compass$chain_length),
        patient_sex = cfg$compass$patient_sex,
        prefix = file.path(out, "compass", "run")
    )
    line_signatures <- vapply(cnv$lines, function(g) paste(as.integer(g), collapse = ","), character(1L))
    cell_signatures <- apply(posteriors$genotype, 2L, paste, collapse = ",")
    compass_lines <- stats::setNames(names(line_signatures)[match(cell_signatures, line_signatures)], names(cell_signatures))
    compass_lines[posteriors$doublet[names(compass_lines)]] <- NA_character_
    unmatched <- setdiff(unique(cell_signatures[!posteriors$doublet[names(cell_signatures)]]), line_signatures)
    if (length(unmatched) > 0L) {
        warning("Nodes whose genotypes match no line: ", paste(unmatched, collapse = "; "), call. = FALSE)
    }
}
if (identical(identity, "labels")) {
    if (is.null(labels)) {
        stop("`cnv.identity` is labels but the labels file is absent.", call. = FALSE)
    }
    kept_labels <- read_cell_labels(cfg, drop_excluded = TRUE)
    clones <- kept_labels[!is.na(kept_labels) & kept_labels %in% names(cnv$lines)]
} else if (identical(identity, "native")) {
    selected <- as.data.frame(SummarizedExperiment::rowData(obj$mae[["dna_variants"]]))[variants, , drop = FALSE]
    if (is.null(selected$variant_id) || anyNA(selected$variant_id)) {
        selected$variant_id <- variants
    }
    native <- v("build_native_clones")(obj, selected)
    if (is.null(native)) {
        stop("No cell has every selected call known: no native clone.", call. = FALSE)
    }
    table_names <- obj$dna_clone_names
    all_wt <- vapply(strsplit(table_names$Signature_Key, " & ", fixed = TRUE), function(t) all(endsWith(t, ":WT")), logical(1L))
    clones <- stats::setNames(as.character(native), names(native))
    clones[clones %in% table_names$Clone[all_wt]] <- cnv$reference_line
    min_cells <- if (is.null(cnv$min_clone_cells)) 20L else as.integer(cnv$min_clone_cells)
    sizes <- table(clones)
    clones <- clones[clones %in% names(sizes)[sizes >= min_cells]]
    # Genotype of each clone: its mutated variants (the terms of its signature that are not wild type)
    mutated_terms <- vapply(strsplit(table_names$Signature_Key, " & ", fixed = TRUE), function(t) {
        t <- t[!endsWith(t, ":WT")]
        if (length(t) == 0L) "wild type" else paste(t, collapse = " & ")
    }, character(1L))
    genotype_of <- stats::setNames(mutated_terms, table_names$Clone)
    genotype_of[[cnv$reference_line]] <- "wild type"
    utils::write.csv(
        data.frame(
            clone = names(sizes),
            n_cells = as.integer(sizes),
            kept = as.integer(sizes) >= min_cells,
            genotype = unname(genotype_of[names(sizes)])
        ),
        file.path(out, "cnv_native_clones.csv"),
        row.names = FALSE
    )
} else {
    clones <- compass_lines[!is.na(compass_lines)]
}
clones <- clones[names(clones) %in% colnames(counts)]
# Both identities side by side (all the cells of the CNV filters)
if (!is.null(labels) && !is.null(compass_lines)) {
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
