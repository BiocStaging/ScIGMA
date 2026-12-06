# Steps that `protein_run_pca()` reports to its `progress` function
protein_pca_steps <- 5L

#' Normalize the proteins and run their PCA
#'
#' Normalization (DSB, NSP, CLR or asinh), Seurat object, variable features,
#' scaling, exact PCA and neighbour graph. DSB falls back on CLR when the file
#' has no empty droplets; the method that was applied is stored in
#' `metadata(obj$mae)$protein_normalize_method`.
#'
#' @param ScIGMA_data A `ScIGMA_object` with a `proteins` experiment.
#' @param norm_method One of "DSB", "NSP", "CLR", "asinh".
#' @param asinh_cofactor Cofactor of the asinh normalization.
#' @param seed Integer or `NULL` (see `scigma_seed()`).
#' @param progress `NULL` or a function called as `progress(step, n_steps, label)`
#'   just before each of the `protein_pca_steps` steps; it does not change the
#'   results.
#' @return The Seurat object, invisibly.
#' @noRd
protein_run_pca <- function(
    ScIGMA_data,
    norm_method = "DSB",
    asinh_cofactor = 5,
    seed = NULL,
    progress = NULL
) {
    message("Running Protein PCA Pipeline...")
    message(norm_method)

    report <- function(step, label) {
        if (is.function(progress)) progress(step, protein_pca_steps, label)
    }

    seed <- scigma_seed(seed)

    if (norm_method == "DSB") {
        has_empty_drops <- !is.null(muffle_conditions(
            ScIGMA_data$get_empty_drops(),
            warnings = "No empty drops matrix found"
        ))
        if (has_empty_drops) {
            message("Empty drops detected. Running DSB normalization...")
            report(1L, "DSB normalization (empty droplets as background)")
            ScIGMA_data <- normalize_protein_dsb(
                ScIGMA_data,
                min_bg_counts = 10,
                max_bg_counts = 500
            )
            norm_mat <- SummarizedExperiment::assay(
                ScIGMA_data$mae[["proteins"]],
                "normalized"
            )
            normalization_method <- "dsb"
        } else {
            message(
                "No empty drops detected for DSB. Falling back to CLR normalization..."
            )
            report(1L, "No empty droplets for DSB: CLR normalization instead")
            ScIGMA_data <- normalize_protein_clr(ScIGMA_data)
            norm_mat <- SummarizedExperiment::assay(
                ScIGMA_data$mae[["proteins"]],
                "normalized"
            )
            normalization_method <- "clr"
        }
    } else if (norm_method == "NSP") {
        message("Running NSP normalization...")
        report(1L, "NSP normalization")
        ScIGMA_data <- normalize_protein_nsp(ScIGMA_data, seed = seed)
        norm_mat <- SummarizedExperiment::assay(
            ScIGMA_data$mae[["proteins"]],
            "normalized"
        )
        normalization_method <- "nsp"
    } else if (norm_method == "CLR") {
        message("Running CLR normalization...")
        report(1L, "CLR normalization")
        ScIGMA_data <- normalize_protein_clr(ScIGMA_data)
        norm_mat <- SummarizedExperiment::assay(
            ScIGMA_data$mae[["proteins"]],
            "normalized"
        )
        normalization_method <- "clr"
    } else if (norm_method == "asinh") {
        message(
            "Running asinh normalization with cofactor ",
            asinh_cofactor,
            "..."
        )
        report(1L, paste0("asinh normalization (cofactor ", asinh_cofactor, ")"))
        ScIGMA_data <- normalize_protein_asinh(
            ScIGMA_data,
            cofactor = asinh_cofactor
        )
        norm_mat <- SummarizedExperiment::assay(
            ScIGMA_data$mae[["proteins"]],
            "normalized"
        )
        normalization_method <- "asinh"
    } else {
        stop("Unknown normalization method selected.")
    }

    min_features_threshold <- floor(sqrt(nrow(norm_mat)))

    report(2L, "Creating the Seurat object")
    seurat_obj <- Seurat::CreateSeuratObject(
        counts = norm_mat,
        project = "ScIGMA_proteins",
        min.cells = 3,
        min.features = min_features_threshold
    )

    # Restore original cell barcodes (Seurat replaces '_' with '-')
    original_cells <- colnames(norm_mat)
    seurat_cells <- gsub("_", "-", original_cells)
    cell_mapping <- setNames(original_cells, seurat_cells)
    current_seurat_cells <- colnames(seurat_obj)
    seurat_obj <- Seurat::RenameCells(
        seurat_obj,
        new.names = unname(cell_mapping[current_seurat_cells])
    )

    seurat_obj <- Seurat::SetAssayData(
        seurat_obj,
        layer = "data",
        new.data = norm_mat
    )

    # 5. Dimensional Pipeline
    report(3L, "Variable features and scaling")
    seurat_obj <- Seurat::FindVariableFeatures(
        seurat_obj,
        selection.method = "vst",
        nfeatures = nrow(seurat_obj)
    )

    if (normalization_method == "dsb") {
        # DSB values are already centered and scaled relative to background noise.
        # Applying 'do.scale = TRUE' generates NaNs on zero-variance proteins and destroys the meaning of the normalization.
        seurat_obj <- Seurat::ScaleData(
            seurat_obj,
            features = rownames(seurat_obj),
            do.scale = FALSE,
            do.center = FALSE
        )
    } else {
        seurat_obj <- Seurat::ScaleData(
            seurat_obj,
            features = rownames(seurat_obj)
        )
    }

    max_npcs <- min(nrow(seurat_obj) - 1, ncol(seurat_obj) - 1, 50)

    report(4L, sprintf("PCA (%d components)", max_npcs))
    scigma_log_seed("Protein PCA", seed, ScIGMA_data)
    # There are only a handful of proteins (rows), nearly as many as the
    # components asked for: the approximate truncated SVD (irlba, the default)
    # then does not converge and its components can be invalid. The exact SVD is
    # cheap here. `center = FALSE` keeps what the approximate SVD computed, the
    # decomposition of the scaled matrix as it is (DSB is deliberately not
    # centered; the other methods are centered by ScaleData already).
    seurat_obj <- Seurat::RunPCA(
        seurat_obj,
        features = Seurat::VariableFeatures(object = seurat_obj),
        npcs = max_npcs,
        verbose = FALSE,
        seed.use = seed,
        approx = FALSE,
        center = FALSE
    )

    report(5L, "Neighbour graph")
    seurat_obj <- Seurat::FindNeighbors(
        seurat_obj,
        dims = seq_len(max_npcs),
        verbose = FALSE
    )

    invisible(seurat_obj)
}


#' Sanitize manual gating names to ensure strictly valid R strings
#' @param gate_name Character vector of raw gate names
#' @return Character vector of sanitized names
sanitize_gate_name <- function(gate_name) {
    clean_name <- trimws(gate_name)
    clean_name <- gsub("[^A-Za-z0-9]", "_", clean_name)
    clean_name <- gsub("_+", "_", clean_name)
    clean_name <- gsub("^_|_$", "", clean_name)
    return(clean_name)
}
