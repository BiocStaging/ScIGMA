#!/usr/bin/env Rscript
# Redoes a ScIGMA analysis outside the application, from the .h5 file and the files of this archive
# (README.txt). Each step recorded in parameters.yml is run again with its parameters and seeds, in the
# order in which it was last run in the application; the gates are rebuilt from gate_cells.csv; the
# clones, clusters and UMAP coordinates are then compared with cell_results.csv.
#
# Usage: Rscript reproduce.R <file.h5> [output folder]
# Needs the version of ScIGMA given in parameters.yml (the script warns when another one is installed)
# and, for the variant annotation, access to the Ensembl VEP REST API, as in the application.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1L) {
    stop("Give the .h5 file of the analysis: Rscript reproduce.R <file.h5> [output folder]", call. = FALSE)
}
here <- local({
    file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
    if (length(file_arg) > 0L) dirname(normalizePath(sub("^--file=", "", file_arg[1L]))) else getwd()
})
out <- if (length(args) >= 2L) args[[2L]] else file.path(here, "reproduction")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
suppressPackageStartupMessages(library(ScIGMA))

p <- yaml::read_yaml(file.path(here, "parameters.yml"))
s <- p$steps
read_table <- function(name) {
    path <- file.path(here, name)
    if (file.exists(path)) utils::read.csv(path, stringsAsFactors = FALSE) else NULL
}
history <- read_table("history.csv")

# ---- Checks: the file, the version, the stale steps
h5 <- normalizePath(args[[1L]], mustWork = TRUE)
md5 <- unname(tools::md5sum(h5))
if (!is.null(p$dataset$file_md5) && !identical(md5, p$dataset$file_md5)) {
    warning("The MD5 of the file (", md5, ") differs from the one of the analysis (", p$dataset$file_md5, ").", call. = FALSE)
}
if (!identical(as.character(utils::packageVersion("ScIGMA")), p$scigma_version)) {
    warning("ScIGMA ", as.character(utils::packageVersion("ScIGMA")), " is installed; the analysis was made with ",
            p$scigma_version, ": results may differ.", call. = FALSE)
}
stale <- names(s)[vapply(s, function(x) isTRUE(x$stale), logical(1))]
if (length(stale) > 0L) {
    warning("Steps recorded before a step they depend on was run again (README.txt): ", paste(stale, collapse = ", "), call. = FALSE)
}
if (!is.null(p$options$ScIGMA.seed)) {
    options(ScIGMA.seed = p$options$ScIGMA.seed)
}

# ---- The steps of the application, each with its recorded parameters
obj <- ScIGMA:::loadH5_HDF5_biocond(filepath = h5, sample_name = p$dataset$sample_name, omic_type = p$dataset$omic_type)
message("Loaded ", basename(h5), ": ", ncol(obj$mae[["dna_variants"]]), " cells, ", nrow(obj$mae[["dna_variants"]]), " variants")

run_step <- list(
    variant_filtering = function(f) {
        obj <<- ScIGMA:::filter_and_annotate_variants(
            obj,
            min_dp = f$min_dp, min_gq = f$min_gq, vaf_ref = f$vaf_ref, vaf_hom = f$vaf_hom, vaf_het = f$vaf_het,
            min_cell_pt = f$min_cell_pt, min_mut_cell_pt = f$min_mut_cell_pt,
            variants = unlist(f$preselected_variants), keep_selected = isTRUE(f$keep_selected)
        )
        obj$mae <<- ScIGMA:::sanitize_mae_strings(obj$mae)
    },
    variant_selection = function(v) {
        annotation <- as.data.frame(SummarizedExperiment::rowData(obj$mae[["dna_variants"]]))
        selected <- annotation[match(unlist(v$variant_ids), annotation$variant_id), , drop = FALSE]
        if (anyNA(selected$variant_id)) {
            stop("Selected variants absent after the filters: ", paste(unlist(v$variant_ids)[is.na(selected$variant_id)], collapse = ", "), call. = FALSE)
        }
        selected$label <- paste(selected$protein, selected$cdna, sep = " / ")
        obj$variants.filtered <- selected
        ScIGMA:::build_native_clones(obj, selected)
        # As the application, the clones of the native calls are then those of the DNA heatmap, drawn with
        # the selection: the clones of fewer than 1 % of the cells are grouped as "small"
        clones <- ScIGMA:::generate_dna_variant_heatmap(obj = obj, selected_variants_df = selected,
                                                        use_imputed = FALSE, show_origin = FALSE)$clones
        obj$dna.clones <- clones
        obj$dna.clones_pre_compass <- clones
        obj$dna_clone_colors <- ScIGMA:::generate_clone_palette(clones)
    },
    compass = function(cp) {
        obj <<- ScIGMA:::run_compass_inference(obj, chains = cp$chains, chain_length = cp$chain_length,
                                               patient_sex = cp$patient_sex, seed = cp$seed)
    },
    clone_rename = function(r) {
        # The renamings made since the last variant selection or reset, in their order (history.csv): a
        # selection names the clones again
        if (is.null(history)) {
            return(invisible(NULL))
        }
        since <- max(c(0L, which(history$step %in% c("variant_selection", "reset"))))
        for (i in which(history$step == "clone_rename" & seq_len(nrow(history)) > since)) {
            rename <- jsonlite::fromJSON(history$parameters[[i]])
            obj$update_dna_clone_names(rename$old_name, rename$new_name)
        }
    },
    cnv = function(cn) {
        clones <- if (isTRUE(cn$use_compass_clones)) {
            ScIGMA:::generate_dna_variant_heatmap(obj = obj, selected_variants_df = obj$variants.filtered,
                                                  heatmap_include_all_samples = FALSE, use_imputed = TRUE, show_origin = FALSE)$clones
        } else {
            ScIGMA:::select_dna_clones(obj, use_compass = FALSE)
        }
        obj$cnv.active.clones <- ScIGMA:::cnv_active_clones(obj, clones, ScIGMA:::native_pct_value(cn$min_native_pct),
                                                            use_compass = isTRUE(cn$use_compass_clones))
        obj$cnv_dp_filtered <- ScIGMA:::filter_cnv_matrix_by_completeness(
            obj, amp_completeness = cn$amp_completeness, amp_readDepth = cn$amp_read_depth, amp_meanCellRead = cn$mean_cell_read_depth
        )
        obj$is_cnv_filtered <- TRUE
    },
    cnv_profile = function(cp) {
        clones <- if (!is.null(obj$cnv.active.clones)) obj$cnv.active.clones else obj$dna.clones
        obj$ploidy.mtx <- ScIGMA:::process_cnv_to_clonal_profile(obj$cnv_dp_filtered, clones,
                                                                 diploid_ref = cp$diploid_reference_clone, exclude_clone = "small")
    },
    protein_normalization = function(pn) {
        rownames(obj$mae[["proteins"]]) <- ScIGMA:::sanitize_protein_markers(rownames(obj$mae[["proteins"]]))
        obj$seurat_object <- ScIGMA:::protein_run_pca(obj, norm_method = pn$method_requested,
                                                      asinh_cofactor = if (is.null(pn$asinh_cofactor)) 5 else pn$asinh_cofactor,
                                                      seed = pn$seed)
    },
    umap = function(um) {
        obj$seurat_object <- if (!is.null(um$features)) {
            Seurat::RunUMAP(obj$seurat_object, features = unlist(um$features), min.dist = um$min_dist,
                            n.neighbors = um$n_neighbors, seed.use = um$seed)
        } else {
            Seurat::RunUMAP(obj$seurat_object, dims = seq_len(um$dims), min.dist = um$min_dist,
                            n.neighbors = um$n_neighbors, seed.use = um$seed)
        }
    },
    clustering = function(cl) {
        obj <<- ScIGMA:::run_protein_clustering(obj, resolution = cl$resolution, seed = cl$seed)
    },
    gating = function(g) {
        cells <- read_table("gate_cells.csv")
        if (is.null(cells)) {
            return(invisible(NULL))
        }
        gates <- split(cells$barcode, factor(cells$gate, levels = unique(cells$gate)))
        obj$protein_gates <- gates[names(gates) != "All"]
    }
)

# The order of the last run of each step in the session
last_run <- vapply(names(s), function(step) {
    if (is.null(history)) {
        return(match(step, names(run_step)))
    }
    hits <- which(history$step == step)
    if (length(hits) == 0L) NA_integer_ else max(hits)
}, numeric(1))
for (step in names(sort(last_run))) {
    if (!step %in% names(run_step)) next
    message("Step ", step)
    run_step[[step]](s[[step]])
}

# ---- Comparison with the results of the application
expected <- read_table("cell_results.csv")
reproduced <- ScIGMA:::reproducibility_cell_results(obj)
if (!is.null(expected) && !is.null(reproduced)) {
    both <- merge(expected, reproduced, by = "barcode", suffixes = c("_application", "_reproduction"))
    columns <- intersect(setdiff(names(expected), "barcode"), setdiff(names(reproduced), "barcode"))
    comparison <- do.call(rbind, lapply(columns, function(column) {
        a <- both[[paste0(column, "_application")]]
        b <- both[[paste0(column, "_reproduction")]]
        numeric_column <- is.numeric(a) && is.numeric(b)
        data.frame(
            result = column,
            cells_compared = sum(!is.na(a) | !is.na(b)),
            identical_share = if (numeric_column) mean(abs(a - b) < 1e-6, na.rm = TRUE) else mean(a == b | (is.na(a) & is.na(b)), na.rm = TRUE),
            largest_difference = if (numeric_column) max(abs(a - b), na.rm = TRUE) else NA_real_
        )
    }))
    comparison <- rbind(comparison, data.frame(
        result = "cells", cells_compared = nrow(both),
        identical_share = nrow(both) / max(nrow(expected), nrow(reproduced)), largest_difference = NA_real_
    ))
    utils::write.csv(comparison, file.path(out, "comparison.csv"), row.names = FALSE)
    print(comparison, row.names = FALSE)
}
utils::write.csv(reproduced, file.path(out, "cell_results_reproduced.csv"), row.names = FALSE)
saveRDS(obj, file.path(out, "scigma_object.rds"))
message("Done: ", normalizePath(out))
