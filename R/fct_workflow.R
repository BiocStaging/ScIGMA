# Exported steps of the analysis that the application runs interactively, for use in a script or a vignette.
# Each one runs the code of the corresponding steps of the application; `inst/reproducibility/reproduce.R`
# replays an analysis of the application with them.

#' Select the variants that define the clones
#'
#' @description
#' Chooses the variants on which the cells are grouped into clones, and builds
#' the clones from the genotype calls that the cells have natively (before
#' COMPASS): the cells that carry the same combination of genotypes form a
#' clone, and the clones of fewer than 1 percent of the cells are grouped as
#' "small". The clone names and colours are stored in the object.
#'
#' @details
#' The selection gives `obj$variants.filtered` (the annotation of the selected
#' variants, with a `label` made of the protein and coding change),
#' `obj$dna.clones` and `obj$dna.clones_pre_compass` (the clones of each cell,
#' a named factor) and `obj$dna_clone_colors`. [run_compass_inference()] then
#' imputes the missing genotypes of these variants.
#'
#' @param obj A `ScIGMA_object` whose variants were filtered and annotated with
#'   [filter_annotate_variants()]. It is modified in place (R6 reference
#'   semantics) and returned invisibly.
#' @param variant_ids Character vector of the variants to select: their
#'   annotated identifiers (the column `variant_id` of the annotation, such as
#'   `"TP53:chr17:7577581:A/G"`) or their row names (`"chr17:7577581:A/G"`).
#' @return The `ScIGMA_object`, invisibly.
#' @examples
#' example_file <- system.file("extdata", "ScIGMA_example.h5", package = "ScIGMA")
#' vep_file <- system.file("extdata", "ScIGMA_example_vep.rds", package = "ScIGMA")
#' obj <- read_tapestri_h5(example_file, sample_name = "example")
#' obj <- filter_annotate_variants(
#'     obj,
#'     min_cell_pt = 50, min_mut_cell_pt = 1,
#'     annotation = readRDS(vep_file)
#' )
#' obj <- select_variants(obj, c(
#'     "TP53:chr17:7577581:A/G", "TP53:chr17:7578176:C/T",
#'     "TP53:chr17:7578211:C/T", "TP53:chr17:7578523:T/TG"
#' ))
#' table(obj$dna.clones)
#' @export
select_variants <- function(obj, variant_ids) {
    if (!is.character(variant_ids) || length(variant_ids) == 0L || anyNA(variant_ids)) {
        stop("`variant_ids` must be a character vector of variant identifiers.", call. = FALSE)
    }
    if (is.null(obj$mae[["dna_variants"]])) {
        stop("The object has no `dna_variants` experiment.", call. = FALSE)
    }
    annotation <- as.data.frame(SummarizedExperiment::rowData(obj$mae[["dna_variants"]]))
    position <- match(variant_ids, annotation$variant_id)
    by_row_name <- is.na(position)
    position[by_row_name] <- match(variant_ids[by_row_name], rownames(annotation))
    if (anyNA(position)) {
        stop(
            "Variants absent after the filters: ",
            paste(variant_ids[is.na(position)], collapse = ", "),
            call. = FALSE
        )
    }
    selected <- annotation[position, , drop = FALSE]
    selected$label <- paste(selected$protein, selected$cdna, sep = " / ")
    obj$variants.filtered <- selected
    build_native_clones(obj, selected)
    # The clones of the native calls are those of the DNA heatmap, drawn with the selection
    clones <- generate_dna_variant_heatmap(
        obj = obj,
        selected_variants_df = selected,
        use_imputed = FALSE,
        show_origin = FALSE
    )$clones
    obj$dna.clones <- clones
    obj$dna.clones_pre_compass <- clones
    obj$dna_clone_colors <- generate_clone_palette(clones)
    invisible(obj)
}

#' Copy-number analysis of the clones
#'
#' @description
#' Keeps the amplicons and the cells with enough reads, then gives for each clone
#' the ploidy of every amplicon relative to a reference clone that is diploid
#' (median of the ratios to that clone, times two). By default, as in the
#' application, the clones are those of the native genotype calls
#' ([select_variants()]), also after [run_compass_inference()]; with
#' `use_compass_clones = TRUE`, after [run_compass_inference()], they are the
#' COMPASS clones.
#'
#' @details
#' The result is stored in `obj$cnv_dp_filtered` (the filtered read counts, a list
#' of the matrix, the cells and the amplicons kept), `obj$cnv.active.clones` (the
#' clones of the cells that were kept) and `obj$ploidy.mtx` (amplicons x clones),
#' which [generate_cnv_heatmap_filtered()] and [generate_cnv_lineplot_filtered()]
#' draw.
#'
#' @param obj A `ScIGMA_object` with clones, see [select_variants()]. It is
#'   modified in place and returned invisibly.
#' @param diploid_reference Name of the clone used as the diploid reference (see
#'   `levels(obj$dna.clones)`). The method assumes that this clone is diploid on
#'   most amplicons; the ploidies of the other clones are relative to it.
#' @param amp_completeness Numeric. A cell is kept when this percentage of the
#'   amplicons have more than `amp_read_depth` reads in it.
#' @param amp_read_depth Numeric. Reads that an amplicon must exceed in a cell to
#'   count as complete.
#' @param mean_cell_read_depth Numeric. An amplicon stays when its mean read count
#'   over the kept cells is at least this value.
#' @param use_compass_clones Logical. Use the COMPASS clones (`TRUE`) or the clones
#'   of the native calls (`FALSE`, the default).
#' @param min_native_pct Numeric. With the COMPASS clones, cells whose share of
#'   native genotype calls is below this percentage are left out (0 keeps all).
#' @param exclude_clone Name of a clone left out of the profile (`"small"`, the
#'   group of the rare clones, by default).
#' @return The `ScIGMA_object`, invisibly.
#' @examples
#' example_file <- system.file("extdata", "ScIGMA_example.h5", package = "ScIGMA")
#' vep_file <- system.file("extdata", "ScIGMA_example_vep.rds", package = "ScIGMA")
#' obj <- read_tapestri_h5(example_file, sample_name = "example")
#' obj <- filter_annotate_variants(
#'     obj,
#'     min_cell_pt = 50, min_mut_cell_pt = 1,
#'     annotation = readRDS(vep_file)
#' )
#' obj <- select_variants(obj, c(
#'     "TP53:chr17:7577581:A/G", "TP53:chr17:7578176:C/T",
#'     "TP53:chr17:7578211:C/T", "TP53:chr17:7578523:T/TG"
#' ))
#' levels(obj$dna.clones)
#' # clone_03 (no variant at the four TP53 sites) is the TOM-1 cell line, taken as
#' # the diploid reference (see the vignette for the evidence)
#' obj <- run_cnv_analysis(obj, diploid_reference = "clone_03")
#' dim(obj$ploidy.mtx)
#' @export
run_cnv_analysis <- function(
    obj,
    diploid_reference,
    amp_completeness = 50,
    amp_read_depth = 10,
    mean_cell_read_depth = 10,
    use_compass_clones = FALSE,
    min_native_pct = 0,
    exclude_clone = "small"
) {
    if (is.null(obj$variants.filtered) || is.null(obj$dna.clones)) {
        stop("Select the variants first, see `select_variants()`.", call. = FALSE)
    }
    if (is.null(obj$mae[["amplicons"]])) {
        stop("The object has no `amplicons` experiment.", call. = FALSE)
    }
    clones <- if (isTRUE(use_compass_clones)) {
        generate_dna_variant_heatmap(
            obj = obj,
            selected_variants_df = obj$variants.filtered,
            heatmap_include_all_samples = FALSE,
            use_imputed = TRUE,
            show_origin = FALSE
        )$clones
    } else {
        select_dna_clones(obj, use_compass = FALSE)
    }
    obj$cnv.active.clones <- cnv_active_clones(
        obj,
        clones,
        native_pct_value(min_native_pct),
        use_compass = isTRUE(use_compass_clones)
    )
    obj$cnv_dp_filtered <- filter_cnv_matrix_by_completeness(
        obj,
        amp_completeness = amp_completeness,
        amp_readDepth = amp_read_depth,
        amp_meanCellRead = mean_cell_read_depth
    )
    obj$is_cnv_filtered <- TRUE
    obj$ploidy.mtx <- process_cnv_to_clonal_profile(
        obj$cnv_dp_filtered,
        obj$cnv.active.clones,
        diploid_ref = diploid_reference,
        exclude_clone = exclude_clone
    )
    invisible(obj)
}

# Warnings that Seurat gives for the protein experiment and that say nothing about the data: the loess fit
# of its variable-feature step has too few points when there are only a handful of markers, and the counts
# are given as a dense matrix. Only these messages are dropped; every other warning is passed on.
seurat_fit_warnings <- c(
    "span too small",
    "pseudoinverse used",
    "neighborhood radius",
    "reciprocal condition number",
    "There are other near singularities",
    "Data is of class matrix"
)
# The same loess fit can also give "NaNs produced" (R 4.7) from the square root of its residual
# variance. That message is generic, so it is dropped only when it comes from this call.
is_loess_nan_warning <- function(w) {
    call <- conditionCall(w)
    !is.null(call) &&
        identical(paste(deparse(call), collapse = ""), "sqrt(sum.squares/one.delta)") &&
        any(vapply(translated_pattern("NaNs produced", "R"), grepl, logical(1L), x = conditionMessage(w)))
}
muffle_seurat_fit_warnings <- function(expr) {
    withCallingHandlers(
        expr,
        warning = function(w) {
            if (any(vapply(seurat_fit_warnings, grepl, logical(1L), x = conditionMessage(w), fixed = TRUE)) ||
                is_loess_nan_warning(w)) {
                invokeRestart("muffleWarning")
            }
        }
    )
}

#' Normalize the proteins and run their PCA
#'
#' @description
#' Normalizes the protein read counts, builds a Seurat object from them and runs
#' the principal component analysis and the neighbour graph on which the
#' clustering and the UMAP rest. The marker names are first made safe for R (for
#' example "Mouse IgG1k" becomes "Mouse-IgG1k"). The normalization is DSB, NSP,
#' CLR or the arcsinh transformation; DSB uses the empty droplets of the file as
#' background and falls back on CLR when the file has none (the method that was
#' applied is in `S4Vectors::metadata(obj$mae)$protein_normalize_method`).
#'
#' @details
#' The Seurat object is stored in `obj$seurat_object` and the normalized counts in
#' the assay `normalized` of the `proteins` experiment. The seed of the random
#' steps is recorded in `obj$seed_log` (see the option `ScIGMA.seed`). With only a
#' handful of markers the loess fit of the variable-feature step of Seurat warns
#' that it has few points; those warnings, and the one about the counts being given
#' as a dense matrix, are not passed on. Any other warning is.
#'
#' @param obj A `ScIGMA_object` with a `proteins` experiment, see
#'   [read_tapestri_h5()]. It is modified in place and returned invisibly.
#' @param norm_method One of `"DSB"` (default), `"NSP"`, `"CLR"` and `"asinh"`.
#' @param asinh_cofactor Cofactor of the arcsinh normalization (5 by default).
#' @param seed Integer seed of the random steps, or `NULL` for the seed of the
#'   package (option `ScIGMA.seed`, 42 by default).
#' @return The `ScIGMA_object`, invisibly.
#' @examples
#' example_file <- system.file("extdata", "ScIGMA_example.h5", package = "ScIGMA")
#' obj <- read_tapestri_h5(example_file, sample_name = "example")
#' obj <- run_protein_pca(obj, norm_method = "CLR", seed = 42)
#' dim(obj$seurat_object)
#' @export
run_protein_pca <- function(
    obj,
    norm_method = c("DSB", "NSP", "CLR", "asinh"),
    asinh_cofactor = 5,
    seed = NULL
) {
    norm_method <- match.arg(norm_method)
    if (is.null(obj$mae[["proteins"]])) {
        stop("The object has no `proteins` experiment.", call. = FALSE)
    }
    rownames(obj$mae[["proteins"]]) <- sanitize_protein_markers(rownames(obj$mae[["proteins"]]))
    # protein_run_pca() returns the Seurat object; the application also gives it a progress function
    obj$seurat_object <- muffle_seurat_fit_warnings(protein_run_pca(
        obj,
        norm_method = norm_method,
        asinh_cofactor = asinh_cofactor,
        seed = seed
    ))
    invisible(obj)
}

#' UMAP of the proteins
#'
#' @description
#' Computes the UMAP of the cells from the normalized protein abundances (the
#' principal components, or a chosen set of markers) with `Seurat::RunUMAP()`.
#'
#' @param obj A `ScIGMA_object` after [run_protein_pca()]. It is modified in place
#'   and returned invisibly.
#' @param features Character vector of the markers to build the UMAP on, or `NULL`
#'   to use the first `dims` principal components.
#' @param dims Number of principal components used when `features` is `NULL`
#'   (all but two of the markers by default).
#' @param n_neighbors Integer. Size of the neighbourhood.
#' @param min_dist Numeric. Minimum distance between points in the embedding.
#' @param seed Integer seed, or `NULL` for the seed of the package (option
#'   `ScIGMA.seed`, 42 by default).
#' @return The `ScIGMA_object`, invisibly. The embedding is the `umap` reduction of
#'   `obj$seurat_object`, see `Seurat::Embeddings()`.
#' @examples
#' example_file <- system.file("extdata", "ScIGMA_example.h5", package = "ScIGMA")
#' obj <- read_tapestri_h5(example_file, sample_name = "example")
#' obj <- run_protein_pca(obj, norm_method = "CLR", seed = 42)
#' obj <- run_protein_umap(obj, n_neighbors = 15, min_dist = 0.2, seed = 42)
#' head(Seurat::Embeddings(obj$seurat_object, reduction = "umap"), 3)
#' @export
run_protein_umap <- function(
    obj,
    features = NULL,
    dims = NULL,
    n_neighbors = 15,
    min_dist = 0.2,
    seed = NULL
) {
    if (is.null(obj$seurat_object)) {
        stop("The proteins have no PCA yet, see `run_protein_pca()`.", call. = FALSE)
    }
    seed <- scigma_seed(seed)
    scigma_log_seed("UMAP", seed, obj)
    if (!is.null(features)) {
        obj$seurat_object <- Seurat::RunUMAP(
            obj$seurat_object,
            features = features,
            min.dist = min_dist,
            n.neighbors = n_neighbors,
            seed.use = seed,
            verbose = FALSE
        )
    } else {
        if (is.null(dims)) {
            dims <- nrow(obj$seurat_object) - 2L
        }
        obj$seurat_object <- Seurat::RunUMAP(
            obj$seurat_object,
            dims = seq_len(dims),
            min.dist = min_dist,
            n.neighbors = n_neighbors,
            seed.use = seed,
            verbose = FALSE
        )
    }
    invisible(obj)
}

#' Set the manual gates of the proteins
#'
#' @description
#' Stores gates, named sets of cells (for example populations drawn on the
#' biaxial plots of two markers), for the figures that colour the cells by gate,
#' such as [generate_protein_umap_gating()].
#'
#' @param obj A `ScIGMA_object` with a `proteins` experiment. It is modified in
#'   place and returned invisibly.
#' @param gates Named list of character vectors of cell barcodes, one element per
#'   gate. A cell that is in several gates is shown in the last one.
#' @return The `ScIGMA_object`, invisibly.
#' @examples
#' example_file <- system.file("extdata", "ScIGMA_example.h5", package = "ScIGMA")
#' obj <- read_tapestri_h5(example_file, sample_name = "example")
#' cells <- colnames(obj$mae[["proteins"]])
#' obj <- set_protein_gates(obj, list(first_half = cells[1:200], second_half = cells[201:400]))
#' lengths(obj$protein_gates)
#' @export
set_protein_gates <- function(obj, gates) {
    if (!is.list(gates) || is.null(names(gates)) || any(!nzchar(names(gates)))) {
        stop("`gates` must be a named list of character vectors of barcodes.", call. = FALSE)
    }
    if (is.null(obj$mae[["proteins"]])) {
        stop("The object has no `proteins` experiment.", call. = FALSE)
    }
    known <- colnames(obj$mae[["proteins"]])
    for (gate in names(gates)) {
        unknown <- setdiff(gates[[gate]], known)
        if (length(unknown) > 0L) {
            stop(
                "Gate `", gate, "` has ", length(unknown), " barcode(s) that are not cells of the object.",
                call. = FALSE
            )
        }
    }
    obj$protein_gates <- lapply(gates, as.character)
    invisible(obj)
}
