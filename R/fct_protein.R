#' Protein matrix normalization
#'
#' Normalizes the protein matrix within a `ScIGMA_object` using the
#' centered log-ratio (CLR) transform of the counts of each cell plus one.
#' Adapted from `normalizeProtein()` of the optima package (Pei, Griffard et
#' al., Bioinformatics 2023, doi:10.1093/bioinformatics/btad611; MIT licence,
#' see the file COPYRIGHTS): the same CLR call; ScIGMA then shifts each marker
#' to non-negative values.
#'
#' @param obj A `ScIGMA_object` (R6).
#' @import compositions
#' @return The `ScIGMA_object`, with the normalized counts in the assay
#'   `normalized` of the `proteins` experiment and the method,
#'   `"CLR normalized"`, in
#'   `S4Vectors::metadata(obj$mae)$protein_normalize_method`.
#' @keywords ScIGMA protein normalization
#' @noRd
#' @examples
#' \dontrun{
#' scigma <- normalize_protein_clr(scigma)
#' }
normalize_protein_clr <- function(obj) {
    inputMatrix <- SummarizedExperiment::assay(obj$mae[["proteins"]], "counts") |> as.matrix()

    tmp_clr <- compositions::clr(t(inputMatrix) + 1)

    tmp_mat <- as.matrix(unclass(tmp_clr))
    tmp_mat <- apply(tmp_mat, 2, \(x) x + abs(min(x))) # Translate to non-negative values

    ret <- t(tmp_mat)

    SummarizedExperiment::assay(obj$mae[["proteins"]], "normalized") <- ret

    S4Vectors::metadata(obj$mae)$protein_normalize_method <- "CLR normalized"

    return(obj)
}

#' Normalize Protein Data using NSP
#'
#' @description
#' Normalizes protein expression data using the NSP method.
#'
#' @param obj A `ScIGMA_object` (R6).
#' @param seed Integer or `NULL`. Seed of the NSP model (jitter, subsampling and
#'   mixture-model initialisation). `NULL` uses `getOption("ScIGMA.seed")` and
#'   otherwise the default seed, 42. The seed is recorded in `obj$seed_log`.
#'
#' @return The `ScIGMA_object`, with the normalized counts in the assay
#'   `normalized` of the `proteins` experiment and the method,
#'   `"NSP normalized"`, in
#'   `S4Vectors::metadata(obj$mae)$protein_normalize_method`.
#' @examples
#' example_file <- system.file("extdata", "ScIGMA_example.h5", package = "ScIGMA")
#' obj <- read_tapestri_h5(example_file, sample_name = "example")
#' obj <- normalize_protein_nsp(obj, seed = 42)
#' SummarizedExperiment::assayNames(obj$mae[["proteins"]])
#' @export
normalize_protein_nsp <- function(obj, seed = NULL) {
    seed <- scigma_seed(seed)
    scigma_log_seed("NSP normalization", seed, obj)

    counts <- SummarizedExperiment::assay(obj$mae[["proteins"]], "counts")
    counts_ram <- as.matrix(counts)
    
    # Transpose so that cells are in rows for NSP$transform
    counts_ram_t <- t(counts_ram)
    
    nsp <- NSP$new(random_state = seed)
    norm_prot_t <- nsp$transform(counts_ram_t)
    
    # We retranspose to have proteins in rows
    norm_prot <- t(norm_prot_t)
    
    # Name restoration
    rownames(norm_prot) <- rownames(counts_ram)
    colnames(norm_prot) <- colnames(counts_ram)
    
    SummarizedExperiment::assay(obj$mae[["proteins"]], "normalized") <- norm_prot
    S4Vectors::metadata(obj$mae)$protein_normalize_method <- "NSP normalized"
    
    return(obj)
}

#' Normalize Protein Data using asinh
#'
#' @description
#' Normalizes protein expression data using asinh transformation.
#'
#' @param obj A `ScIGMA_object` (R6).
#' @param cofactor Numeric. The cofactor for asinh transformation.
#'
#' @return The `ScIGMA_object`, with the normalized counts in the assay
#'   `normalized` of the `proteins` experiment and the method,
#'   `"asinh normalized"`, in
#'   `S4Vectors::metadata(obj$mae)$protein_normalize_method`.
#' @examples
#' example_file <- system.file("extdata", "ScIGMA_example.h5", package = "ScIGMA")
#' obj <- read_tapestri_h5(example_file, sample_name = "example")
#' obj <- normalize_protein_asinh(obj, cofactor = 5)
#' SummarizedExperiment::assayNames(obj$mae[["proteins"]])
#' @export
normalize_protein_asinh <- function(obj, cofactor = 5) {
    counts <- SummarizedExperiment::assay(obj$mae[["proteins"]], "counts")
    counts_ram <- as.matrix(counts)
    
    norm_prot <- asinh(counts_ram / cofactor)
    
    SummarizedExperiment::assay(obj$mae[["proteins"]], "normalized") <- norm_prot
    S4Vectors::metadata(obj$mae)$protein_normalize_method <- "asinh normalized"
    
    return(obj)
}

#' Render ridge plot with ggplot2 and plotly
#' @noRd
render_protein_ridge_plot <- function(obj, markers = NULL) {
    # The normalized abundance when a normalization has run, the read counts otherwise
    assay_to_use <- ifelse("normalized" %in% SummarizedExperiment::assayNames(obj$mae[["proteins"]]),
        "normalized", "counts"
    )
    abundance <- SummarizedExperiment::assay(obj$mae[["proteins"]], assay_to_use)
    markers <- ridge_plot_markers(rownames(abundance), markers)

    tmp_data <- t(as.matrix(abundance[markers, , drop = FALSE])) |>
        dplyr::as_tibble() |>
        tidyr::pivot_longer(dplyr::everything()) |>
        # The first marker of the selection at the top
        dplyr::mutate(name = factor(name, levels = rev(markers)))

    tmp_plot <- tmp_data |>
        ggplot2::ggplot(ggplot2::aes(x = value, y = name, fill = name)) +
        ggridges::geom_density_ridges() +
        ggridges::theme_ridges() +
        ggplot2::theme(legend.position = "none")

    plotly::ggplotly(tmp_plot, height = ridge_plot_height(length(markers)))
}

#' Markers of the ridge plot
#'
#' With many antibodies (45 in some panels) one ridge per marker is hard to read:
#' the plot shows a selection, by default the first `max_markers` of the panel.
#'
#' @param available Names of the markers of the object, in their order.
#' @param markers Markers asked for, or `NULL` for the default.
#' @param max_markers Number of markers of the default selection.
#' @return The markers to draw, in the order asked for.
#' @noRd
ridge_plot_markers <- function(available, markers = NULL, max_markers = 20L) {
    if (is.null(markers) || length(markers) == 0L) {
        return(utils::head(available, max_markers))
    }
    unknown <- setdiff(markers, available)
    if (length(unknown) > 0L) {
        stop("Unknown protein markers: ", paste(unknown, collapse = ", "), call. = FALSE)
    }
    unique(markers)
}

#' Height of the ridge plot, in pixels, for a number of markers
#'
#' @param n_markers Number of markers drawn.
#' @return An integer: 30 pixels per marker plus the margins, at least 400.
#' @noRd
ridge_plot_height <- function(n_markers) {
    as.integer(max(400L, 30L * n_markers + 120L))
}

#' @noRd
plot_protein_barplot <- function(obj, title = "Protein Percentage Distribution") {
    ptn_mtx <- SummarizedExperiment::assay(obj$mae[["proteins"]], "counts")
    if (is.null(ptn_mtx)) {
        stop("Object does not have a protein count matrix.")
    }

    protein_barplot_df <- data.frame(
        protein = rownames(ptn_mtx),
        percent = round(DelayedMatrixStats::rowSums2(ptn_mtx) / sum(ptn_mtx), 5) * 100
    )

    protein_barplot <- protein_barplot_df |>
        ggplot2::ggplot(ggplot2::aes(x = protein, y = percent)) +
        ggplot2::geom_bar(stat = "identity", fill = "steelblue") +
        ggplot2::xlab("Antibody") +
        ggplot2::ylab("Percentage") +
        ggplot2::ggtitle(title) +
        ggplot2::theme_minimal() +
        ggplot2::theme(
            axis.text.x = ggplot2::element_text(angle = 45, vjust = 1, hjust = 1),
            plot.title = ggplot2::element_text(hjust = 0.5)
        )

    plotly::ggplotly(protein_barplot)
}

#' Normalize Protein Data using DSB (Denoised Scaled by Background)
#'
#' @description
#' Normalizes protein expression data using the DSB method, which corrects for background
#' noise using empty droplets.
#'
#' @param obj A `ScIGMA_object` (R6).
#' @param min_bg_counts Minimum number of background counts to include an empty droplet.
#' @param max_bg_counts Maximum number of background counts to include an empty droplet.
#'
#' @return The `ScIGMA_object`, with the normalized counts in the assay
#'   `normalized` of the `proteins` experiment and the method,
#'   `"DSB normalized"`, in
#'   `S4Vectors::metadata(obj$mae)$protein_normalize_method`.
#' @examples
#' example_file <- system.file("extdata", "ScIGMA_example.h5", package = "ScIGMA")
#' obj <- read_tapestri_h5(example_file, sample_name = "example")
#' # The empty droplets of the file are the background
#' obj <- normalize_protein_dsb(obj, min_bg_counts = 10, max_bg_counts = 500)
#' SummarizedExperiment::assayNames(obj$mae[["proteins"]])
#' @export
normalize_protein_dsb <- function(obj, min_bg_counts = 10, max_bg_counts = 500) {
    cells_mtx <- SummarizedExperiment::assay(obj$mae[["proteins"]], "counts")
    empty_mtx_delayed <- obj$get_empty_drops()
    
    if (is.null(empty_mtx_delayed)) {
        stop("Empty drops matrix is not available for DSB normalization.")
    }
    
    drop_sums <- DelayedMatrixStats::colSums2(empty_mtx_delayed)
    valid_empty_barcodes <- colnames(empty_mtx_delayed)[drop_sums > min_bg_counts & drop_sums < max_bg_counts]
    
    if (length(valid_empty_barcodes) == 0) {
        stop("No valid empty droplets found after filtering with the given background counts thresholds.")
    }
    
    empty_mtx_ram <- as.matrix(empty_mtx_delayed[, valid_empty_barcodes, drop = FALSE])
    cells_mtx_ram <- as.matrix(cells_mtx)
    
    # Absolute security: we force alignment of row names.
    # Both matrices share the same layout (same panel), but the main MAE object
    # may have undergone typographical cleaning (e.g. sanitize_protein_markers) that the empty drops did not.
    rownames(empty_mtx_ram) <- rownames(cells_mtx_ram)
    
    norm_prot <- dsb::DSBNormalizeProtein(
        cell_protein_matrix = cells_mtx_ram,
        empty_drop_matrix = empty_mtx_ram,
        denoise.counts = TRUE,
        use.isotype.control = FALSE
    )
    
    SummarizedExperiment::assay(obj$mae[["proteins"]], "normalized") <- norm_prot
    S4Vectors::metadata(obj$mae)$protein_normalize_method <- "DSB normalized"
    
    return(obj)
}

#' Comprehensive UMAP Evaluation Suite (True Ground Truth)
#' Computes Exact Trustworthiness, Continuity (Venna & Kaski) and Spearman topology
#' via stochastic sampling to ensure O(M^2) speed instead of O(N^2).
#' Fully vectorized to avoid R for-loops.
#' @param high_dim_mat Original normalized matrix (Cells x Proteins)
#' @param low_dim_mat UMAP coordinates matrix (Cells x 2)
#' @param k Number of neighbors for local structure evaluation
#' @param sample_size Number of cells to sample for exact calculation
#' @param seed Integer or `NULL`. Seed of the cell subsampling (see `scigma_seed()`).
#' @return A list of metric scores
#' @noRd
compute_umap_metrics <- function(high_dim_mat, low_dim_mat, k = 15, sample_size = 1000, seed = NULL) {
    common_cells <- intersect(rownames(high_dim_mat), rownames(low_dim_mat))

    if (length(common_cells) < 3) {
        warning("Not enough common cells to compute UMAP metrics.")
        return(list(trustworthiness = 0, continuity = 0, global_spearman = 0))
    }

    high_dim_mat <- high_dim_mat[common_cells, , drop = FALSE]
    low_dim_mat <- low_dim_mat[common_cells, , drop = FALSE]
    N <- nrow(high_dim_mat)

    sample_n <- min(sample_size, N)
    k_safe <- min(k, sample_n - 2)

    scigma_local_seed(seed)
    idx <- sample(seq_len(N), sample_n)
    high_sub <- high_dim_mat[idx, , drop = FALSE]
    low_sub <- low_dim_mat[idx, , drop = FALSE]

    d_high <- as.matrix(dist(high_sub))
    d_low <- as.matrix(dist(low_sub))

    if (sd(d_high, na.rm = TRUE) == 0 || sd(d_low, na.rm = TRUE) == 0) {
        spearman_score <- 0
    } else {
        spearman_score <- cor(
            d_high[lower.tri(d_high)],
            d_low[lower.tri(d_low)],
            method = "spearman"
        )
    }

    diag(d_high) <- Inf
    diag(d_low) <- Inf

    r_high <- t(apply(d_high, 1, rank, ties.method = "first"))
    r_low <- t(apply(d_low, 1, rank, ties.method = "first"))

    denom <- ifelse(k_safe < sample_n / 2,
        sample_n * k_safe * (2 * sample_n - 3 * k_safe - 1) / 2,
        sample_n * (sample_n - k_safe) * (sample_n - k_safe - 1) / 2
    )
    norm_factor <- 1 / denom

    # trust_penalty : On prend les rangs d'origine des K-voisins de l'UMAP
    trust_penalty <- sum(pmax(0, r_high[r_low <= k_safe] - k_safe))

    # cont_penalty : On prend les rangs UMAP des K-voisins d'origine
    cont_penalty <- sum(pmax(0, r_low[r_high <= k_safe] - k_safe))

    trustworthiness <- max(0, 1 - (trust_penalty * norm_factor))
    continuity <- max(0, 1 - (cont_penalty * norm_factor))

    return(list(
        trustworthiness = trustworthiness,
        continuity = continuity,
        global_spearman = spearman_score
    ))
}

#' Run Unsupervised Clustering on Protein Markers
#' @description Headless wrapper for Seurat-based unsupervised clustering on protein data.
#' @param obj A ScIGMA_object (R6) containing a valid seurat_object with PCA computed.
#' @param resolution Numeric. Resolution parameter for FindClusters (modularity optimization). Default is 0.8.
#' @param seed Integer or `NULL`. Seed of the Louvain optimisation. `NULL` uses
#'   `getOption("ScIGMA.seed")` and otherwise the default seed, 42. The seed is
#'   recorded in `obj$seed_log`.
#' @return The mutated ScIGMA_object with assigned seurat_clusters.
#' @examples
#' example_file <- system.file("extdata", "ScIGMA_example.h5", package = "ScIGMA")
#' obj <- read_tapestri_h5(example_file, sample_name = "example")
#' obj <- run_protein_pca(obj, norm_method = "CLR", seed = 42)
#' obj <- run_protein_clustering(obj, resolution = 0.2, seed = 42)
#' table(obj$seurat_object$seurat_clusters)
#' @export
run_protein_clustering <- function(obj, resolution = 0.8, seed = NULL) {
    if (is.null(obj$seurat_object)) {
        stop("seurat_object is missing. Run PCA/UMAP steps first.")
    }

    seed <- scigma_seed(seed)
    scigma_log_seed("Protein clustering", seed, obj)
    
    message("1/2 - Computing nearest neighbor graph...")
    obj$seurat_object <- Seurat::FindNeighbors(
        object = obj$seurat_object,
        features = rownames(obj$seurat_object),
        dims = seq_len(ncol(obj$seurat_object@reductions$pca@cell.embeddings))
    )
    
    message("2/2 - Optimizing modularity (Louvain)...")
    obj$seurat_object <- Seurat::FindClusters(
        object = obj$seurat_object,
        resolution = resolution,
        random.seed = seed
    )
    
    return(obj)
}

#' Generate Protein Abundance Ridge Plot
#'
#' @description
#' The distribution over the cells of the abundance of each marker (normalized
#' once a normalization has run, read counts before), one ridge per marker. With
#' many antibodies, choose the markers to draw: by default the first 20 of the
#' panel are drawn, and the height of the figure grows with their number.
#'
#' @param obj A `ScIGMA_object` with a `proteins` experiment.
#' @param markers Character vector of markers to draw, in the order wanted (the
#'   first at the top), or `NULL` for the first 20 markers of the panel.
#' @return An interactive Plotly object.
#' @examples
#' obj <- example_scigma_object()
#' generate_protein_ridgeplot(obj)
#' generate_protein_ridgeplot(obj, markers = c("CD34", "CD19", "CD33"))
#' @export
generate_protein_ridgeplot <- function(obj, markers = NULL) {
    render_protein_ridge_plot(obj, markers = markers)
}

#' Name of the protein assay shown in the heatmap
#'
#' @param obj A `ScIGMA_object` (R6) with a `proteins` experiment.
#' @param assay Character or `NULL`. `NULL` selects "normalized" when it exists
#'   and "counts" otherwise.
#' @return The name of the assay.
#' @noRd
protein_assay_name <- function(obj, assay = NULL) {
    if (is.null(obj$mae) || !"proteins" %in% names(obj$mae)) {
        stop("The object has no protein data.", call. = FALSE)
    }
    available <- SummarizedExperiment::assayNames(obj$mae[["proteins"]])
    if (is.null(assay)) {
        assay <- if ("normalized" %in% available) "normalized" else "counts"
    }
    if (length(assay) != 1L || !assay %in% available) {
        stop(
            sprintf(
                "The protein experiment has no assay '%s' (available: %s).",
                paste(assay, collapse = ", "),
                paste(available, collapse = ", ")
            ),
            call. = FALSE
        )
    }
    assay
}

#' Z-score of the protein abundance
#'
#' Each protein is centred on its mean and divided by its standard deviation,
#' both computed over every cell of the protein experiment (not only over the
#' cells that a plot shows), so that the scale does not depend on which clones
#' are displayed. A protein with no variation gets a z-score of 0. Missing
#' values stay missing.
#'
#' @param obj A `ScIGMA_object` (R6) with a `proteins` experiment.
#' @param assay Character or `NULL`, see [protein_assay_name()].
#' @param clip Numeric. The z-scores are bounded to `[-clip, clip]`; `Inf`
#'   keeps them unbounded.
#' @return A numeric matrix, proteins in rows and cells in columns.
#' @noRd
protein_zscore_matrix <- function(obj, assay = NULL, clip = Inf) {
    assay <- protein_assay_name(obj, assay)
    abundance <- as.matrix(
        SummarizedExperiment::assay(obj$mae[["proteins"]], assay)
    )
    center <- rowMeans(abundance, na.rm = TRUE)
    spread <- apply(abundance, 1L, stats::sd, na.rm = TRUE)
    flat <- is.na(spread) | spread <= 1e-12 * pmax(1, abs(center))
    zscores <- (abundance - center) / ifelse(flat, 1, spread)
    # No variation: exactly 0 (missing values stay missing)
    zscores[flat & !is.na(abundance)] <- 0
    if (is.finite(clip)) {
        zscores <- pmax(pmin(zscores, clip), -clip)
    }
    zscores
}

#' Ticks of the colour legend of the protein heatmap
#'
#' Evenly spaced values, symmetric about 0, none beyond the limit (the default
#' ticks of ComplexHeatmap can lie outside the range of the colour scale).
#'
#' @param limit Positive number. The colour scale spans `[-limit, limit]`.
#' @return A numeric vector.
#' @noRd
protein_heatmap_legend_ticks <- function(limit) {
    step <- if (limit > 6) 2 else if (limit > 2.5) 1 else if (limit > 1) 0.5 else 0.25
    ticks <- seq(0, limit, by = step)
    c(-rev(ticks[-1L]), ticks)
}

#' Generate a heatmap of the z-scored protein abundance per DNA clone
#'
#' @description
#' Alternative to the ridge plot: the abundance of every protein, as a z-score
#' over all the cells, split by the DNA clones (variant clusters) that
#' `obj$dna.clones` assigns the cells to. The cells are linked to the clones by
#' barcode; a cell without clone is not shown.
#'
#' Two modes:
#' \itemize{
#'   \item `"cells"`: one column per cell, grouped by clone (the largest clone
#'     first). The cells are clustered inside each clone and the proteins over
#'     the cells shown. A clone with more than `max_cells_per_clone` cells is
#'     subsampled at random (`seed`) and the title of its group says so.
#'   \item `"clones"`: pseudo-bulk, one column per clone with the mean z-score of
#'     its cells, a bar with its number of cells, and the clones and the
#'     proteins clustered (the clones only when there are at least 3 of them).
#'     The colour scale is symmetric and spans the observed means. Missing
#'     values are ignored in the mean of a clone.
#' }
#' The clustering is hierarchical, Euclidean distance and Ward's method
#' (`ward.D2`).
#'
#' @param obj A `ScIGMA_object` (R6) with a `proteins` experiment and
#'   `dna.clones`. The "normalized" assay is used when it exists, "counts"
#'   otherwise.
#' @param mode Character. `"cells"` or `"clones"`.
#' @param cluster_proteins Logical. Cluster the proteins (rows).
#' @param cluster_within_clones Logical. Mode `"cells"`: cluster the cells inside
#'   each clone.
#' @param cluster_clones Logical. Mode `"clones"`: cluster the clones.
#' @param include_unassigned Logical. Show the cells that no clone claims
#'   ("unassigned"), as the last group.
#' @param exclude Character vector. Clones that are not shown ("small" by
#'   default); `NULL` shows them all.
#' @param max_cells_per_clone Number of cells above which a clone is subsampled
#'   (mode `"cells"`); `Inf` disables it.
#' @param clip Numeric. The z-scores are bounded to `[-clip, clip]`.
#' @param seed Integer or `NULL`. Seed of the subsampling; `NULL` uses
#'   `getOption("ScIGMA.seed")` and otherwise the default seed, 42. It is
#'   recorded in `obj$seed_log` when a subsampling happens. The random state of
#'   the session is left untouched.
#' @param show_origin Logical. After COMPASS the clones come from the genotypes
#'   that it inferred: add a strip of the share of native genotype calls of each
#'   cell (mode `"cells"`) or of each clone (mode `"clones"`). `FALSE` draws the
#'   clones alone. The clones are named by their name and, in mode `"cells"`,
#'   their number of cells, never by a share of native calls.
#'
#' @return A `ComplexHeatmap::Heatmap`; draw it with `ComplexHeatmap::draw()`.
#' @examples
#' obj <- example_scigma_object()
#' ht <- generate_protein_heatmap(obj, mode = "clones")
#' ComplexHeatmap::draw(ht)
#' @export
generate_protein_heatmap <- function(
    obj,
    mode = c("cells", "clones"),
    cluster_proteins = TRUE,
    cluster_within_clones = TRUE,
    cluster_clones = TRUE,
    include_unassigned = FALSE,
    exclude = "small",
    max_cells_per_clone = 2000,
    clip = 3,
    seed = NULL,
    show_origin = TRUE
) {
    mode <- match.arg(mode)
    if (is.null(obj$dna.clones)) {
        stop(
            "Missing clonal assignment (obj$dna.clones): infer the clones in the DNA analysis first.",
            call. = FALSE
        )
    }
    if (!is.numeric(clip) || length(clip) != 1L || is.na(clip) || clip <= 0) {
        stop("`clip` must be a single positive number.", call. = FALSE)
    }
    if (
        !is.numeric(max_cells_per_clone) ||
            length(max_cells_per_clone) != 1L ||
            is.na(max_cells_per_clone) ||
            max_cells_per_clone < 1
    ) {
        stop("`max_cells_per_clone` must be a single number, at least 1.", call. = FALSE)
    }
    seed <- scigma_local_seed(seed)

    zscores <- protein_zscore_matrix(obj, clip = clip)
    if (is.null(colnames(zscores))) {
        stop("The protein matrix has no cell barcodes.", call. = FALSE)
    }

    legend_title <- "z-score"

    # Link the cells to their clone by barcode and order the clones by size
    clone_of_cell <- as.character(obj$dna.clones[colnames(zscores)])
    omitted <- c(exclude, if (!isTRUE(include_unassigned)) "unassigned")
    shown_cells <- which(!is.na(clone_of_cell) & !clone_of_cell %in% omitted)
    if (length(shown_cells) == 0L) {
        stop(
            "No cell with protein data belongs to a variant cluster that can be shown.",
            call. = FALSE
        )
    }
    sizes <- table(clone_of_cell[shown_cells])
    clone_levels <- names(sizes)[order(-as.integer(sizes), names(sizes))]
    clone_levels <- c(
        setdiff(clone_levels, "unassigned"),
        intersect(clone_levels, "unassigned")
    )
    cells_by_clone <- split(
        shown_cells,
        factor(clone_of_cell[shown_cells], levels = clone_levels)
    )
    n_cells <- lengths(cells_by_clone)
    colors <- clone_colors_of(obj, clone_levels)

    # The share of native genotype calls behind each clone and each cell
    support <- NULL
    if (isTRUE(show_origin) && has_compass(obj)) {
        support <- list(
            clone = summarise_genotype_origin(obj, by = "clone", clones = obj$dna.clones),
            cell = summarise_genotype_origin(obj, by = "cell")
        )
    }
    native_ramp <- circlize::colorRamp2(c(0, 100), c("#F7F7F7", "#252525"))
    palette <- function(limit) {
        circlize::colorRamp2(
            c(-limit, 0, limit),
            c("#2166AC", "#F7F7F7", "#B2182B")
        )
    }
    cluster_rows <- isTRUE(cluster_proteins) && nrow(zscores) >= 2L

    if (mode == "cells") {
        # At most `max_cells_per_clone` cells per clone, kept in their original order
        subsampled <- n_cells > max_cells_per_clone
        if (any(subsampled)) {
            scigma_log_seed("Protein heatmap subsampling", seed, obj, verbose = FALSE)
        }
        cells_by_clone <- lapply(cells_by_clone, function(cells) {
            if (length(cells) > max_cells_per_clone) {
                sort(sample(cells, max_cells_per_clone))
            } else {
                cells
            }
        })
        shown <- lengths(cells_by_clone)
        zscores <- zscores[, unlist(cells_by_clone, use.names = FALSE), drop = FALSE]
        if (anyNA(zscores)) {
            stop("The protein matrix has missing values: it cannot be clustered.", call. = FALSE)
        }
        groups <- factor(rep(clone_levels, shown), levels = clone_levels)
        titles <- sprintf(
            "%s\nn = %s",
            clone_levels,
            ifelse(shown < n_cells, paste0(shown, " of ", n_cells), n_cells)
        )
        annotations <- list(Clone = as.character(groups))
        if (!is.null(support)) {
            annotations[["Native (%)"]] <- ComplexHeatmap::anno_simple(
                support$cell$Pct_Native[match(colnames(zscores), support$cell$Barcode)],
                col = native_ramp,
                na_col = "white"
            )
        }
        ComplexHeatmap::Heatmap(
            zscores,
            name = "z-score",
            col = palette(clip),
            heatmap_legend_param = list(title = legend_title, at = protein_heatmap_legend_ticks(clip)),
            column_split = groups,
            column_title = titles,
            column_title_gp = grid::gpar(fontsize = 9),
            column_title_rot = if (length(clone_levels) > 6L) 90 else 0,
            top_annotation = do.call(
                ComplexHeatmap::HeatmapAnnotation,
                c(
                    annotations,
                    list(
                        col = list(Clone = colors),
                        annotation_name_side = "left",
                        show_legend = TRUE
                    )
                )
            ),
            cluster_rows = cluster_rows,
            clustering_method_rows = "ward.D2",
            cluster_columns = isTRUE(cluster_within_clones),
            clustering_method_columns = "ward.D2",
            cluster_column_slices = FALSE,
            show_column_dend = FALSE,
            show_column_names = FALSE,
            row_names_gp = grid::gpar(fontsize = 9),
            column_gap = grid::unit(1.5, "mm"),
            use_raster = ncol(zscores) > 1000L
        )
    } else {
        pseudo_bulk <- vapply(
            cells_by_clone,
            function(cells) rowMeans(zscores[, cells, drop = FALSE], na.rm = TRUE),
            numeric(nrow(zscores))
        )
        pseudo_bulk <- matrix(
            pseudo_bulk,
            nrow = nrow(zscores),
            dimnames = list(rownames(zscores), clone_levels)
        )
        if (anyNA(pseudo_bulk)) {
            stop("The protein matrix has missing values: it cannot be clustered.", call. = FALSE)
        }
        limit <- ceiling(max(abs(pseudo_bulk)) * 10) / 10
        if (!is.finite(limit) || limit == 0) {
            limit <- 1
        }
        annotations <- list(
            Clone = clone_levels,
            Cells = ComplexHeatmap::anno_barplot(
                as.integer(n_cells),
                gp = grid::gpar(fill = unname(colors), col = NA),
                height = grid::unit(2, "cm")
            )
        )
        if (!is.null(support)) {
            annotations[["Native (%)"]] <- ComplexHeatmap::anno_simple(
                support$clone$Pct_Native[match(clone_levels, support$clone$Clone)],
                col = native_ramp,
                na_col = "white"
            )
        }
        ComplexHeatmap::Heatmap(
            pseudo_bulk,
            name = "z-score",
            col = palette(limit),
            heatmap_legend_param = list(title = legend_title, at = protein_heatmap_legend_ticks(limit)),
            top_annotation = do.call(
                ComplexHeatmap::HeatmapAnnotation,
                c(
                    annotations,
                    list(
                        col = list(Clone = colors),
                        annotation_name_side = "left",
                        show_legend = TRUE
                    )
                )
            ),
            cluster_rows = cluster_rows,
            clustering_method_rows = "ward.D2",
            cluster_columns = isTRUE(cluster_clones) && ncol(pseudo_bulk) >= 3L,
            clustering_method_columns = "ward.D2",
            row_names_gp = grid::gpar(fontsize = 9),
            column_names_gp = grid::gpar(fontsize = 10),
            column_names_rot = 45
        )
    }
}

#' Generate Protein Barplot
#'
#' @description
#' The share of each antibody in all the antibody reads of the cells, in percent:
#' the read count of the antibody summed over the cells, divided by the read
#' counts of all the antibodies summed over the cells. It uses the raw read counts
#' (assay `counts`), whatever the normalization, and every cell of the object. The
#' shares are rounded to 0.001 percent, so a rare antibody can show 0 while some
#' cells have a normalized abundance above 0 (see
#' [generate_protein_ridgeplot()]).
#'
#' @param obj A `ScIGMA_object` with a `proteins` experiment.
#' @param title The plot title.
#' @return An interactive Plotly object.
#' @examples
#' obj <- example_scigma_object()
#' generate_protein_barplot(obj)
#' @export
generate_protein_barplot <- function(obj, title = "Protein Percentage Distribution") {
    plot_protein_barplot(obj, title = title)
}

#' Generate Protein Biplot (e.g. CD19 vs CD33)
#'
#' @description
#' API function to generate an interactive biplot (scatter plot) between 
#' two protein markers outside the Shiny context, with the possibility to color 
#' by a specific genotype/clone.
#'
#' @param obj A ScIGMA_data object.
#' @param xvar The marker name for the X axis (e.g., "CD19").
#' @param yvar The marker name for the Y axis (e.g., "CD33").
#' @param logx Boolean. Apply log1p on the X axis. Default FALSE.
#' @param logy Boolean. Apply log1p on the Y axis. Default FALSE.
#' @param color_genotype Character vector indicating the clones to color (e.g., "1", "2"). If NULL or "None", uniform coloring.
#' @param title The plot title.
#' @param show_origin Logical. With clones, name each one with its size and the
#'   share of the genotype calls of its cells that are native (after COMPASS the
#'   clones come from genotypes that it inferred) and give the source of the clones
#'   under the title. `FALSE` names the clones only.
#' @param min_native_pct Numeric, 0 to 100. With clones, the cells whose share of
#'   native genotype calls is below it are drawn in grey (or left out, see
#'   `below_threshold`) and counted under the title; 0 keeps every cell.
#' @param below_threshold `"grey"` draws the cells below `min_native_pct` in grey,
#'   with their number in the legend; `"remove"` leaves them out.
#' @return An interactive Plotly object.
#' @examples
#' obj <- example_scigma_object()
#' generate_protein_biplot(obj, "CD19", "CD33", color_genotype = c("clone_01", "clone_02"))
#' @export
generate_protein_biplot <- function(
    obj, 
    xvar, 
    yvar, 
    logx = FALSE, 
    logy = FALSE, 
    color_genotype = NULL,
    title = "Protein Biplot",
    show_origin = TRUE,
    min_native_pct = 0,
    below_threshold = c("grey", "remove")
) {
    below_threshold <- match.arg(below_threshold)
    if (!"proteins" %in% names(obj$mae)) {
        stop("The 'proteins' matrix is missing from the MAE object.")
    }

    # Prism style copied from the Shiny module
    prism_axis_style <- list(
        titlefont = list(size = 16, color = "black", family = "Arial"),
        tickfont = list(size = 14, color = "black", family = "Arial"),
        showline = TRUE,
        linewidth = 2,
        linecolor = "black",
        mirror = FALSE,
        ticks = "outside",
        tickwidth = 2,
        ticklen = 6,
        tickcolor = "black",
        showgrid = FALSE,
        zeroline = FALSE
    )

    assay_to_use <- ifelse(
        "normalized" %in% SummarizedExperiment::assayNames(obj$mae[["proteins"]]),
        "normalized",
        "counts"
    )

    ptn_matrix <- SummarizedExperiment::assay(obj$mae[["proteins"]], assay_to_use)

    if (!xvar %in% rownames(ptn_matrix)) stop("The marker ", xvar, " is not present.")
    if (!yvar %in% rownames(ptn_matrix)) stop("The marker ", yvar, " is not present.")

    plot_df <- data.frame(
        x = ptn_matrix[xvar, ],
        y = ptn_matrix[yvar, ],
        custom_id = colnames(ptn_matrix)
    )

    if (logx) plot_df$x <- log1p(plot_df$x)
    if (logy) plot_df$y <- log1p(plot_df$y)

    color_formula <- NULL
    color_palette <- NULL
    marker_config <- list(size = 5, opacity = 0.8, color = "#2c3e50")
    source_caption <- NULL

    if (!is.null(color_genotype) && !identical(color_genotype, "None")) {
        if (is.null(obj$dna.clones)) stop("Missing clonal assignment (obj$dna.clones).")

        restriction <- restrict_clones_by_native_support(
            obj, obj$dna.clones, use_compass = TRUE, min_native_pct, below_threshold
        )
        if (!is.null(native_support_message(restriction))) {
            stop(native_support_message(restriction))
        }
        if (restriction$active && identical(below_threshold, "remove")) {
            plot_df <- plot_df[!rownames(plot_df) %in% restriction$below, , drop = FALSE]
        }

        # Extraction of clones associated with cells
        plot_df$Genotype <- as.character(restriction$kept[rownames(plot_df)])

        # Grouping of non-targets
        plot_df$Genotype <- ifelse(
            plot_df$Genotype %in% color_genotype,
            plot_df$Genotype,
            "Other"
        )

        # The clones with their size and their share of native genotype calls
        clone_labels <- clone_support_labels(
            obj,
            restriction$kept,
            use_compass = TRUE,
            show_origin = show_origin
        )
        shown_labels <- ifelse(
            color_genotype %in% names(clone_labels),
            clone_labels[color_genotype],
            color_genotype
        )
        plot_df$Genotype <- ifelse(
            plot_df$Genotype %in% color_genotype,
            shown_labels[match(plot_df$Genotype, color_genotype)],
            plot_df$Genotype
        )
        # The cells below the threshold of native support, in grey
        grey_label <- native_threshold_label(restriction)
        greyed <- restriction$active &
            identical(below_threshold, "grey") &
            rownames(plot_df) %in% restriction$below
        plot_df$Genotype[greyed] <- grey_label
        source_caption <- clone_figure_caption(
            obj, TRUE, rownames(plot_df), show_origin, restriction
        )

        # Locking Z-Indexing ("Other" at the bottom)
        plot_df$Genotype <- factor(
            plot_df$Genotype,
            levels = c("Other", unname(shown_labels), if (any(greyed)) grey_label)
        )
        plot_df <- plot_df[order(plot_df$Genotype), ]

        color_formula <- ~Genotype

        # Merging palettes
        if (!is.null(obj$dna_clone_colors)) {
            color_palette <- c(
                relabel_clone_colors(obj$dna_clone_colors, clone_labels),
                "Other" = "#e0e0e033"
            )
        } else {
            warning("obj$dna_clone_colors not found, using the default palette.")
            color_palette <- "Set1" 
            if (any(greyed)) {
                # A named palette, to give the grey to the cells below the threshold
                set1 <- scales::brewer_pal(palette = "Set1")(max(3L, length(shown_labels)))
                color_palette <- c(
                    stats::setNames(set1[seq_along(shown_labels)], unname(shown_labels)),
                    "Other" = "#e0e0e033"
                )
            }
        }
        if (any(greyed)) {
            color_palette <- c(color_palette, stats::setNames(below_native_colour, grey_label))
        }

        marker_config <- list(size = 5)
    }

    p <- plotly::plot_ly(
        data = plot_df,
        x = ~x,
        y = ~y,
        key = ~custom_id,
        color = color_formula,
        colors = color_palette,
        type = "scattergl",
        mode = "markers",
        marker = marker_config
    ) %>%
        plotly::layout(
            title = list(
                text = paste0(
                    "<b>", title, "</b>",
                    if (!is.null(source_caption)) {
                        paste0("<br><sup>", gsub("\n", "<br>", source_caption, fixed = TRUE), "</sup>")
                    }
                ),
                font = list(family = "Arial", size = 18)
            ),
            plot_bgcolor = "white",
            paper_bgcolor = "white",
            xaxis = c(
                list(
                    title = paste("<b>", xvar, "</b>"),
                    range = list(0, max(plot_df$x, na.rm = TRUE) + 1)
                ),
                prism_axis_style
            ),
            yaxis = c(
                list(
                    title = paste("<b>", yvar, "</b>"),
                    range = list(0, max(plot_df$y, na.rm = TRUE) + 1)
                ),
                prism_axis_style
            ),
            legend = list(title = list(text = "<b>Clones</b>")),
            margin = list(
                l = 60, r = 30, b = 60,
                t = if (is.null(source_caption)) 50 else 70 + 14 * lengths(regmatches(source_caption, gregexpr("\n", source_caption, fixed = TRUE)))
            )
        ) %>%
        plotly::config(displaylogo = FALSE)

    return(p)
}
#' Generate Global Protein UMAP
#'
#' @description
#' The UMAP of the protein experiment, one point per cell, in one colour.
#'
#' @param obj A `ScIGMA_object` (R6) with a protein UMAP (`obj$seurat_object`).
#' @return A ggplot. An error is raised when the UMAP was not computed.
#' @examples
#' obj <- example_scigma_object()
#' generate_protein_umap(obj)
#' @export
generate_protein_umap <- function(obj) {
    if (is.null(obj$seurat_object) || is.null(obj$seurat_object@reductions$umap)) {
        stop("UMAP not computed.")
    }
    umap_df <- as.data.frame(obj$seurat_object@reductions$umap@cell.embeddings)
    p <- ggplot2::ggplot(umap_df, ggplot2::aes(x = umap_1, y = umap_2)) +
        ggplot2::geom_point(size = umap_point_size(1.5), color = "#2c3e50", alpha = 0.8) +
        ggplot2::xlab("UMAP 1") +
        ggplot2::ylab("UMAP 2") +
        ggprism::theme_prism(base_size = 14, base_fontface = "bold")
    return(p)
}

#' Generate Protein UMAP with Markers
#'
#' @description
#' The UMAP of the proteins, one panel per marker, coloured by the z-score of the
#' marker: its abundance centred on its mean and divided by its standard
#' deviation over every cell of the protein experiment, so that the markers share
#' one scale and a marker with large values does not flatten the others. The
#' colour scale is bounded to `[-clip, clip]`: a cell beyond saturates instead of
#' stretching the scale. The "normalized" assay is used when it exists, "counts"
#' otherwise.
#'
#' @param obj A `ScIGMA_object` (R6) with a protein UMAP.
#' @param markers Character vector of the proteins to show.
#' @param clip Numeric. The colours are bounded to `[-clip, clip]` (3 by default,
#'   as the protein heatmap); `Inf` keeps the whole range of the z-scores.
#' @return A ggplot.
#' @examples
#' obj <- example_scigma_object()
#' generate_protein_umap_markers(obj, c("CD19", "CD33"))
#' @export
generate_protein_umap_markers <- function(obj, markers, clip = 3) {
    if (is.null(obj$seurat_object) || is.null(obj$seurat_object@reductions$umap)) stop("UMAP not computed.")
    if (!is.numeric(clip) || length(clip) != 1L || is.na(clip) || clip <= 0) {
        stop("`clip` must be a single positive number.", call. = FALSE)
    }
    umap_df <- as.data.frame(obj$seurat_object@reductions$umap@cell.embeddings)
    umap_df$barcode <- rownames(umap_df)

    zscores <- protein_zscore_matrix(obj, clip = clip)
    unknown <- setdiff(markers, rownames(zscores))
    if (length(unknown) > 0L) {
        stop("Unknown markers: ", paste(unknown, collapse = ", "), ".", call. = FALSE)
    }
    expr_df <- as.data.frame(t(zscores[markers, , drop = FALSE]))
    expr_df$barcode <- rownames(expr_df)

    umap_df <- merge(umap_df, expr_df, by = "barcode")
    umap_df <- tidyr::pivot_longer(umap_df, cols = tidyr::all_of(markers), values_to = "ptn_expression", names_to = "marker")

    p <- ggplot2::ggplot(umap_df, ggplot2::aes(x = umap_1, y = umap_2, color = ptn_expression)) +
        ggplot2::geom_point(size = umap_point_size(1.2), alpha = 0.9) +
        ggplot2::facet_wrap(~marker) +
        ggplot2::scale_color_viridis_c(
            option = "inferno",
            name = "z-score",
            limits = if (is.finite(clip)) c(-clip, clip),
            oob = scales::squish
        ) +
        ggplot2::xlab("UMAP 1") +
        ggplot2::ylab("UMAP 2") +
        ggprism::theme_prism(base_size = 14, base_fontface = "bold")
    return(p)
}

#' Generate Protein UMAP with Gating
#'
#' @description
#' The UMAP of the protein experiment, coloured by the manual gate of each cell;
#' a cell that is in no gate is "Ungated" and, when gates overlap, the last gate wins.
#'
#' @param obj A `ScIGMA_object` (R6) with a protein UMAP and gates
#'   (`obj$seurat_object` and `obj$protein_gates`, a named list of barcodes).
#' @return A ggplot. An error is raised when the UMAP was not computed or when
#'   the object has no gate.
#' @examples
#' obj <- example_scigma_object()
#' generate_protein_umap_gating(obj)
#' @export
generate_protein_umap_gating <- function(obj) {
    if (is.null(obj$seurat_object) || is.null(obj$seurat_object@reductions$umap)) stop("UMAP not computed.")
    umap_df <- as.data.frame(obj$seurat_object@reductions$umap@cell.embeddings)
    umap_df$barcode <- rownames(umap_df)
    
    if (is.null(obj$protein_gates)) stop("No gates found.")
    
    # Assign gate to each cell (last gate wins if overlapping)
    umap_df$Gate <- "Ungated"
    for (gate_name in names(obj$protein_gates)) {
        cells <- obj$protein_gates[[gate_name]]
        umap_df$Gate[umap_df$barcode %in% cells] <- gate_name
    }
    
    p <- ggplot2::ggplot(umap_df, ggplot2::aes(x = umap_1, y = umap_2, color = Gate)) +
        ggplot2::geom_point(size = umap_point_size(1.5), alpha = 0.8) +
        ggplot2::xlab("UMAP 1") +
        ggplot2::ylab("UMAP 2") +
        ggprism::theme_prism(base_size = 14, base_fontface = "bold") +
        ggplot2::theme(legend.title = ggplot2::element_text(face = "bold"))
    return(p)
}

#' Generate Protein UMAP with Unsupervised Clustering
#'
#' @description
#' The UMAP of the protein experiment, coloured by the cluster of each cell
#' (`seurat_clusters`, see [run_protein_clustering()]).
#'
#' @param obj A `ScIGMA_object` (R6) with a protein UMAP and a clustering of its
#'   Seurat object.
#' @return A ggplot. An error is raised when the UMAP or the clustering was not
#'   computed.
#' @examples
#' obj <- example_scigma_object()
#' generate_protein_umap_clustering(obj)
#' @export
generate_protein_umap_clustering <- function(obj) {
    if (is.null(obj$seurat_object) || is.null(obj$seurat_object@reductions$umap)) stop("UMAP not computed.")
    if (!"seurat_clusters" %in% colnames(obj$seurat_object@meta.data)) stop("Clustering not computed.")
    
    umap_df <- as.data.frame(obj$seurat_object@reductions$umap@cell.embeddings)
    umap_df$Cluster <- obj$seurat_object@meta.data$seurat_clusters
    
    p <- ggplot2::ggplot(umap_df, ggplot2::aes(x = umap_1, y = umap_2, color = Cluster)) +
        ggplot2::geom_point(size = umap_point_size(1.5), alpha = 0.8) +
        ggplot2::xlab("UMAP 1") +
        ggplot2::ylab("UMAP 2") +
        ggprism::theme_prism(base_size = 14, base_fontface = "bold")
    return(p)
}

#' Summary of a protein normalization, for the user
#'
#' @param obj The `ScIGMA_object` that `protein_run_pca()` normalized (the applied
#'   method is read from its metadata).
#' @param requested_method The method the user asked for ("DSB", "NSP", ...).
#' @param seurat The Seurat object that `protein_run_pca()` returned.
#' @param seconds Duration of the run.
#'
#' @return A list: `text` (one message) and `fallback` (`TRUE` when DSB was asked
#'   for and CLR was applied because the file has no empty droplets).
#' @noRd
protein_run_summary <- function(obj, requested_method, seurat, seconds) {
    applied <- S4Vectors::metadata(obj$mae)$protein_normalize_method
    if (is.null(applied)) applied <- requested_method
    normalized <- SummarizedExperiment::assay(obj$mae[["proteins"]], "normalized")

    fallback <- identical(toupper(requested_method), "DSB") &&
        grepl("^CLR", applied)
    left_out_cells <- ncol(normalized) - ncol(seurat)
    left_out_proteins <- nrow(normalized) - nrow(seurat)

    text <- sprintf(
        "Protein normalization done (%s): %d proteins x %s cells, %d principal components, %.1f s.",
        applied,
        nrow(seurat),
        format(ncol(seurat), big.mark = ","),
        ncol(Seurat::Embeddings(seurat, "pca")),
        seconds
    )
    if (left_out_cells > 0L || left_out_proteins > 0L) {
        text <- paste0(
            text,
            sprintf(
                " Seurat left out %d cell(s) and %d protein(s) (detection thresholds).",
                left_out_cells,
                left_out_proteins
            )
        )
    }
    if (fallback) {
        text <- paste0(
            text,
            " DSB needs empty droplets and this file has none: CLR was applied."
        )
    }
    list(text = text, fallback = fallback)
}
