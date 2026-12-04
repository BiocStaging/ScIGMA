#' Apply the call-quality filters to a block of genotypes
#'
#' @description
#' The filtering is element-wise: a genotype is set to 3 (missing) when the depth
#' or the genotype quality is too low, or when the allele frequency contradicts
#' the genotype; the frequency of a missing genotype is set to -1. Missing
#' values in the subscript are ignored, as for the delayed matrices this code
#' used to run on.
#'
#' The rule (thresholds, their defaults and the masking to 3) is adapted from
#' `filterVariant()` of the optima package (Pei, Griffard et al., Bioinformatics
#' 2023, doi:10.1093/bioinformatics/btad611; MIT licence, see the file
#' COPYRIGHTS).
#'
#' @param dp,gq,vaf,gt Matrices of the same dimensions (depth, genotype quality,
#'   variant allele frequency in percent, genotype 0/1/2/3).
#' @param min.dp,min.gq,vaf.ref,vaf.hom,vaf.het Thresholds.
#' @return A list with the matrices `gt` (integer) and `vaf`.
#' @noRd
mask_variant_calls <- function(
    dp,
    gq,
    vaf,
    gt,
    min.dp,
    min.gq,
    vaf.ref,
    vaf.hom,
    vaf.het
) {
    storage.mode(gt) <- "integer"
    keep_mask <- !((dp < min.dp) |
        (gq < min.gq) |
        ((vaf > vaf.ref) & (gt == 0L)) |
        ((vaf < vaf.hom) & (gt == 2L)) |
        ((vaf < vaf.het) & (gt == 1L)))
    gt[!keep_mask] <- 3L
    vaf[gt == 3L] <- -1
    list(gt = gt, vaf = vaf)
}

#' Default thresholds of the variant filters
#'
#' The one place where the defaults of the filters are set: the filter panel of
#' the application and the defaults of `filter_annotate_variants()` and
#' `filter_variant_ScIGMA_mae()` are these values (a test checks it). They are
#' the thresholds of the reproducibility pipeline of the manuscript, with which
#' the published figures and the validations were made.
#'
#' @return A named list: `min_dp`, `min_gq`, `vaf_ref`, `vaf_hom`, `vaf_het`
#'   (percent), `min_cell_pt` and `min_mut_cell_pt` (percent).
#' @noRd
scigma_filter_defaults <- function() {
    list(
        min_dp = 10,
        min_gq = 30,
        vaf_ref = 5,
        vaf_hom = 95,
        vaf_het = 30,
        min_cell_pt = 10,
        min_mut_cell_pt = 10
    )
}

#' Number of cells read per block when filtering
#'
#' About 150 bytes per genotype are in memory at a time (measured: a block of
#' 64 cells x 55,438 variants takes 0.6 GB; the depth, quality, frequency and
#' genotype matrices and the logical masks derived from them), so a block of
#' cells costs `150 * variants * cells` bytes. The default budget is 1000 MB
#' (`options(ScIGMA.filter_block_mb)`). Blocks are multiples of 64 cells, the
#' chunk size of the HDF5 files of the Tapestri pipeline, and never fewer than
#' 128 cells: smaller blocks cost time (33 s instead of 25 s at 6,000 cells x
#' 55,438 variants) for little memory.
#'
#' @param block_cells Integer or `NULL` (use the memory budget).
#' @param num_variants Integer. Rows read in each block.
#' @return A positive integer.
#' @noRd
resolve_filter_block_cells <- function(block_cells, num_variants) {
    if (!is.null(block_cells)) {
        if (length(block_cells) != 1L || !is.finite(block_cells) || block_cells < 1) {
            stop("block_cells must be a single positive number.")
        }
        return(as.integer(block_cells))
    }
    budget_mb <- getOption("ScIGMA.filter_block_mb", 1000)
    cells <- floor(budget_mb * 1e6 / (max(num_variants, 1) * 150))
    max(128L, as.integer(cells %/% 64L) * 64L)
}

# Adapted from `filterVariant()` of the optima package (Pei, Griffard et al., Bioinformatics 2023,
# doi:10.1093/bioinformatics/btad611; MIT licence, see the file COPYRIGHTS): the arguments, their defaults,
# the call masking (mask_variant_calls()) and the prevalence filters of the variants and of the cells. ScIGMA
# reads the HDF5-backed matrices by blocks of cells and adds the pre-selection of variants.
#' @importFrom SummarizedExperiment assay assay<-
#' @importFrom DelayedMatrixStats rowSums2 colSums2
#' @importFrom DelayedArray realize
filter_variant_ScIGMA_mae <- function(
    obj,
    min.dp = 10,
    min.gq = 30,
    vaf.ref = 5,
    vaf.hom = 95,
    vaf.het = 30,
    min.cell.pt = 10,
    min.mut.cell.pt = 10,
    block_cells = NULL,
    variants = NULL,
    keep_selected = FALSE
) {
    message("Filtering variants and cells (Matrix: Features x Cells)...")
    if (!inherits(obj, "ScIGMA_object")) {
        stop("obj must be a ScIGMA_object.")
    }

    # ---- 1. Extraction (Variants x Cells): HDF5-backed, nothing is read yet ----
    vaf_mtx <- SummarizedExperiment::assay(obj$mae[["dna_variants"]], "vaf")
    gt_mtx <- SummarizedExperiment::assay(obj$mae[["dna_variants"]], "gt")
    dp_mtx <- SummarizedExperiment::assay(obj$mae[["dna_variants"]], "dp")
    gq_mtx <- SummarizedExperiment::assay(obj$mae[["dna_variants"]], "gq")

    num_cells <- ncol(gt_mtx)

    # ---- Optional pre-selection: only these rows are read and filtered ----
    # `variants` (identifiers, as in the row names) restricts the filtering to the
    # variants chosen by the user: the coverage of each cell is then measured on
    # them, and with `keep_selected` they are kept whatever their prevalence.
    selected_rows <- NULL
    if (!is.null(variants)) {
        variants <- unique(as.character(variants))
        if (length(variants) == 0L) {
            stop("The variant selection is empty.", call. = FALSE)
        }
        unknown <- setdiff(variants, rownames(gt_mtx))
        if (length(unknown) > 0L) {
            stop(
                "Unknown variants in the selection (",
                length(unknown),
                "): ",
                paste(utils::head(unknown, 5L), collapse = ", "),
                if (length(unknown) > 5L) ", ..." else "",
                call. = FALSE
            )
        }
        selected_rows <- sort(match(variants, rownames(gt_mtx)))
    }
    num_variants <- if (is.null(selected_rows)) {
        nrow(gt_mtx)
    } else {
        length(selected_rows)
    }

    # Calls of `variants` x `cells` (NULL = all variants), filtered, in memory
    filtered_calls <- function(variants, cells) {
        read <- function(x) {
            as.matrix(
                if (is.null(variants)) {
                    x[, cells, drop = FALSE]
                } else {
                    x[variants, cells, drop = FALSE]
                }
            )
        }
        mask_variant_calls(
            dp = read(dp_mtx),
            gq = read(gq_mtx),
            vaf = read(vaf_mtx),
            gt = read(gt_mtx),
            min.dp = min.dp,
            min.gq = min.gq,
            vaf.ref = vaf.ref,
            vaf.hom = vaf.hom,
            vaf.het = vaf.het
        )
    }

    # ---- 2. Coverage of each variant and each cell, block of cells by block ----
    # The whole matrix used to be realized (about 39 bytes per genotype: 13 GB at
    # 6,000 cells x 55,000 variants); only one block of cells is in memory here.
    cells_per_block <- resolve_filter_block_cells(block_cells, num_variants)
    cell_blocks <- split(
        seq_len(num_cells),
        ceiling(seq_len(num_cells) / cells_per_block)
    )
    if (length(cell_blocks) > 1L) {
        message(sprintf(
            "Reading %d cells in %d blocks of up to %d cells...",
            num_cells,
            length(cell_blocks),
            cells_per_block
        ))
    }

    cell_cover_per_variant <- numeric(num_variants)
    mut_cells_per_variant <- numeric(num_variants)
    variant_cover_per_cell <- numeric(num_cells)
    for (cells in cell_blocks) {
        calls <- filtered_calls(selected_rows, cells)
        genotyped <- calls$gt != 3L
        cell_cover_per_variant <- cell_cover_per_variant + rowSums(genotyped)
        mut_cells_per_variant <- mut_cells_per_variant +
            rowSums((calls$gt == 1L) | (calls$gt == 2L))
        variant_cover_per_cell[cells] <- colSums(genotyped)
    }

    variant_keep_tf <- (cell_cover_per_variant >
        num_cells * (min.cell.pt / 100)) &
        (mut_cells_per_variant > num_cells * (min.mut.cell.pt / 100))
    if (!is.null(selected_rows) && isTRUE(keep_selected)) {
        variant_keep_tf <- variant_keep_tf | TRUE
    }

    cell_keep_tf <- variant_cover_per_cell > num_variants * (min.cell.pt / 100)

    # Back to the rows of the raw table, in their order
    if (!is.null(selected_rows)) {
        variant_keep_rows <- rep(FALSE, nrow(gt_mtx))
        variant_keep_rows[selected_rows] <- variant_keep_tf
    } else {
        variant_keep_rows <- variant_keep_tf
    }

    # ---- 3. MAE Subsetting ----
    mae_filtered <- obj$mae[, cell_keep_tf, drop = FALSE]

    mae_filtered[["dna_variants"]] <- mae_filtered[["dna_variants"]][
        variant_keep_rows,
        ,
        drop = FALSE
    ]

    # The filtered genotypes and frequencies are only built for the variants and
    # cells that are kept: the other layers (depth, quality, mask) stay on disk.
    kept_variants <- which(variant_keep_rows)
    kept_cells <- which(cell_keep_tf)
    kept_dimnames <- list(
        rownames(gt_mtx)[kept_variants],
        colnames(gt_mtx)[kept_cells]
    )
    gt_kept <- matrix(
        NA_integer_,
        nrow = length(kept_variants),
        ncol = length(kept_cells),
        dimnames = kept_dimnames
    )
    vaf_kept <- matrix(
        NA_real_,
        nrow = length(kept_variants),
        ncol = length(kept_cells),
        dimnames = kept_dimnames
    )
    kept_block_size <- resolve_filter_block_cells(
        block_cells,
        length(kept_variants)
    )
    for (block in split(
        seq_along(kept_cells),
        ceiling(seq_along(kept_cells) / kept_block_size)
    )) {
        calls <- filtered_calls(kept_variants, kept_cells[block])
        gt_kept[, block] <- calls$gt
        vaf_kept[, block] <- calls$vaf
    }

    SummarizedExperiment::assay(
        mae_filtered[["dna_variants"]],
        "vaf"
    ) <- DelayedArray::DelayedArray(vaf_kept)
    SummarizedExperiment::assay(
        mae_filtered[["dna_variants"]],
        "gt"
    ) <- DelayedArray::DelayedArray(gt_kept)

    # ---- 4. R6 Instantiation ----
    filtered_obj <- ScIGMA_object$new(
        mae = mae_filtered,
        mae_raw = obj$mae_raw,
        backing_files = obj$backing_files,
        filetype = obj$filetype,
        seurat_object = obj$seurat_object
    )

    removed_cells <- num_cells - sum(cell_keep_tf)
    removed_variants <- num_variants - sum(variant_keep_tf)
    if (!is.null(selected_rows)) {
        S4Vectors::metadata(filtered_obj$mae)$variant_preselection <- list(
            n_selected = num_variants,
            n_kept = sum(variant_keep_tf),
            keep_selected = isTRUE(keep_selected),
            ids = rownames(gt_mtx)[selected_rows]
        )
        message(sprintf(
            "Pre-selection: %d of %d variants (cells are filtered on these variants only).",
            num_variants,
            nrow(gt_mtx)
        ))
    }
    message(sprintf(
        "Filtered out: %d cells and %d variants.",
        removed_cells,
        removed_variants
    ))

    invisible(filtered_obj)
}

#' Generate Clonal Labels from Single-Cell Genotype Matrix
#'
#' Infers clonal cluster assignments for single cells based on their mutational
#' signatures. Maps short variant IDs from the genotype matrix to full
#' nomenclature, decodes integer states (WT, HET, HOM, MISS), and aggregates
#' cells into unique clonal populations.
#'
#' @param ngt_matrix Integer matrix. Single-cell genotypes (rows = cells,
#'   columns = short variant IDs). Expected values: 0 (WT), 1 (HET), 2 (HOM),
#'   or 3/NA (MISS).
#' @param target_variants_df Data.frame. Must contain a `variant_id` column
#'   with full variant nomenclatures (e.g., used as ground truth for labels).
#' @param ignore_missing Logical. Cells with a missing genotype
#'   (`MISS`) for any target variant are flagged as 'unassigned'. Default FALSE.
#' @param clone_names Named character vector of clone names by signature key
#'   (see `clone_name_lookup()`), or `NULL`. A signature with a known name keeps
#'   it; the others are numbered after the largest number in use. `NULL`:
#'   `clone_01`, `clone_02`, ... from the largest clone, ties broken by the
#'   signature key.
#'
#' @return A named list containing two elements:
#'   \item{cell_metadata}{Tibble mapping `cell_barcode` to `clonal_cluster_id`}
#'   \item{cluster_definitions}{Tibble mapping `clonal_cluster_id` to
#'   `genotype_signature`}
#'
#' @importFrom dplyr select mutate across all_of case_when filter distinct
#' @importFrom dplyr arrange left_join row_number
#' @importFrom tidyr unite
#' @importFrom stringr str_detect
#' @importFrom tibble as_tibble
#' @noRd
generate_clonal_labels <- function(
    ngt_matrix,
    target_variants_df,
    ignore_missing = FALSE,
    clone_names = NULL
) {
    # 1. Data preparation and variant mapping
    # Extract full nomenclature (ground truth for biological labels)
    full_variant_ids <- target_variants_df$variant_id
    # full_variant_ids <- rownames(target_variants_df)

    # Extract short IDs to match matrix column names
    short_variant_ids <- sub(x = full_variant_ids, pattern = "^([^:]+:)|^:", "")

    # Define mapping dictionary: short_id -> full_id
    variant_map <- setNames(full_variant_ids, short_variant_ids)

    # 2. Integrity check
    missing_variants <- setdiff(short_variant_ids, colnames(ngt_matrix))
    if (length(missing_variants) > 0) {
        stop(
            "Missing variants in the genotype matrix: ",
            paste(missing_variants, collapse = ", ")
        )
    }

    # 3. State decoding function
    decode_genotype <- function(x) {
        case_when(
            x == 0 ~ "WT",
            x == 1 ~ "HET",
            x == 2 ~ "HOM",
            x == 3 | is.na(x) ~ "MISS",
            TRUE ~ "ERR"
        )
    }

    # 4. Vectorized processing
    processed_cells <- as_tibble(ngt_matrix, rownames = "cell_barcode") %>%
        select(cell_barcode, all_of(short_variant_ids)) %>%
        # Step A: Decode integers to character states
        mutate(across(all_of(short_variant_ids), decode_genotype)) %>%
        # Step B: Prefix states with full variant nomenclature via lookup map
        mutate(across(
            all_of(short_variant_ids),
            ~ paste0(variant_map[dplyr::cur_column()], ":", .)
        )) %>%
        # Step C: Concatenate into a strict clonal signature string
        unite(
            col = "signature_string",
            all_of(short_variant_ids),
            sep = " & ",
            remove = FALSE
        )

    # 5. Missing data filtering
    if (ignore_missing) {
        processed_cells <- processed_cells %>%
            mutate(is_valid = !str_detect(signature_string, ":MISS"))
    } else {
        processed_cells <- processed_cells %>% mutate(is_valid = TRUE)
    }

    # 6. Build cluster lookup table (Definitions): largest clone first, ties broken
    # by the signature key (independent of the order of the variants); the names
    # already known for a signature are kept (see utils_clone_names.R)
    cluster_definitions <- processed_cells %>%
        filter(is_valid) %>%
        group_by(signature_string) %>%
        mutate(n_cells = n()) %>%
        ungroup() %>%
        distinct(signature_string, n_cells)
    cluster_definitions$signature_key <- clone_signature_key(cluster_definitions$signature_string)
    cluster_definitions <- cluster_definitions %>%
        arrange(desc(n_cells), signature_key)
    cluster_definitions$clonal_cluster_id <- name_clone_signatures(
        cluster_definitions$signature_key,
        clone_names
    )
    cluster_definitions <- cluster_definitions %>%
        select(clonal_cluster_id, genotype_signature = signature_string)

    # 7. Final assignment via relational join
    final_metadata <- processed_cells %>%
        left_join(
            cluster_definitions,
            by = c("signature_string" = "genotype_signature")
        ) %>%
        select(cell_barcode, clonal_cluster_id)

    # Handle unassigned cells (e.g., filtered due to missing data)
    final_metadata$clonal_cluster_id[is.na(final_metadata$clonal_cluster_id)] <-
        "unassigned"

    return(list(
        cell_metadata = final_metadata,
        cluster_definitions = cluster_definitions
    ))
}


#' Generate Heatmap of DNA Variant Genotypes
#'
#' This function processes genotype data for a set of selected DNA variants,
#' performs clonal clustering on samples without missing genotype information,
#' and generates a complex heatmap visualizing the genotypes across all samples,
#' organized by the inferred clonal clusters.
#'
#' @param obj A list or S4 object (e.g., a SingleCellExperiment or similar custom object)
#'   containing the necessary genotype information. It must contain:
#'   \itemize{
#'     \item `$gt.mtx`: A matrix of genotypes (e.g., 0, 1, 2 for WT, HET, HOM)
#'       where rows are samples (cells) and columns are variant IDs.
#'     \item `$dna.variant.filter.mask.filtered`: A boolean/integer matrix (same dimensions as `$gt.mtx`)
#'       indicating which genotypes should be considered as masked/filtered (e.g., unreliable).
#'   }
#' @param selected_variants_df A data frame containing information about the variants
#'   to be included in the heatmap. It must have a column named `variant_id`
#'   containing the full variant identifiers.
#' @param min_prop_cluster A numeric value (default: 0.01). The minimum proportion
#'   of total samples required for a cluster to be considered a major cluster.
#'   Clusters smaller than this proportion are grouped into a single "small" cluster.
#' @param heatmap_include_all_samples A logical value (default: TRUE). If TRUE,
#'   samples with missing/filtered variant data are included in the heatmap
#'   under a separate "missing" split. If FALSE, only samples with complete,
#'   unfiltered genotype data for the selected variants are included, and the
#'   "small" cluster is also excluded from the final heatmap.
#' @param use_imputed A logical value (default: FALSE). Draw the genotypes that
#'   COMPASS inferred (every singlet gets the genotype of its node in the tree)
#'   instead of the native calls.
#' @param show_origin A logical value (default: TRUE). With `use_imputed`, show
#'   where each genotype comes from (see `summarise_genotype_origin()`): the colour
#'   is the genotype, lighter when imputed; the share of native calls of each
#'   variant is written above its column and, with `show_clone_native`, the one
#'   of each clone at the right of its rows; inside a clone the cells run from
#'   the most native to the least native. `FALSE` draws the genotypes alone, with
#'   no share.
#' @param show_clone_native A logical value (default: TRUE). With the origin, write
#'   the share of native calls of each clone at the right of its rows. Without the
#'   origin it has no effect.
#'
#' @return A list with two elements:
#'   \itemize{
#'     \item `heatmap`: A `Heatmap` object generated by the `ComplexHeatmap` package.
#'     \item `clones`: A factor vector of clonal cluster assignments for the
#'       samples that had complete genotype information (used for clustering).
#'   }
#' @importFrom magrittr "%>%"
#' @importFrom forcats fct_c fct_infreq
#' @importFrom ComplexHeatmap Heatmap rowAnnotation
#' @importFrom colorBlindness paletteMartin
#' @importFrom stringr str_detect
#' @noRd
#'
#' @examples
#' # The example below is illustrative and will not run without the necessary
#' # input objects and the `generate_clonal_labels` function.
#' #
#' # obj <- list(
#' #   gt.mtx = matrix(sample(0:2, 100*5, replace = TRUE), nrow = 100,
#' #                   dimnames = list(paste0("Sample", 1:100), paste0("V", 1:5))),
#' #   dna.variant.filter.mask.filtered = matrix(sample(0:1, 100*5, replace = TRUE, prob=c(0.9, 0.1)), nrow = 100,
#' #                   dimnames = list(paste0("Sample", 1:100), paste0("V", 1:5)))
#' # )
#' # selected_variants_df <- data.frame(variant_id = paste0("ChrX:", paste0("V", 1:5)))
#' #
#' # # Assuming 'generate_clonal_labels' is defined elsewhere:
#' # # heatmap_result <- generate_dna_variant_heatmap(obj, selected_variants_df)
#' # # draw(heatmap_result$heatmap)
generate_dna_variant_heatmap <- function(
    obj,
    selected_variants_df,
    min_prop_cluster = 0.01,
    heatmap_include_all_samples = TRUE,
    use_imputed = FALSE,
    show_origin = TRUE,
    show_clone_native = TRUE
) {
    target_variants <- selected_variants_df$variant_id

    short_variants <- sub(x = target_variants, pattern = "^([^:]+:)|^:", "")

    if (isTRUE(use_imputed)) {
        if (!has_compass(obj)) {
            stop(
                "Error : 'compass_imputed' Assay not found. Please rerun COMPASS inference."
            )
        }
        gt_full <- SummarizedExperiment::assay(
            obj$mae[["dna_variants"]],
            "compass_imputed"
        )

        if (!all(short_variants %in% rownames(gt_full))) {
            stop("Error : Some selected variants do not exist in the matrix.")
        }

        msk_full <- matrix(
            0L,
            nrow = nrow(gt_full),
            ncol = ncol(gt_full),
            dimnames = dimnames(gt_full)
        )
    } else {
        # Extraction Out-of-Core native (Raw data)
        gt_full <- SummarizedExperiment::assay(obj$mae[["dna_variants"]], "gt")
        msk_full <- SummarizedExperiment::assay(
            obj$mae[["dna_variants"]],
            "variant_filter_mask"
        )
    }

    gt <- t(as.matrix(gt_full[short_variants, , drop = FALSE]))
    msk <- t(as.matrix(msk_full[short_variants, , drop = FALSE])) != 0

    # Where each COMPASS genotype comes from, cells x variants (looked up by name)
    origin_mtx <- NULL
    if (isTRUE(use_imputed) && isTRUE(show_origin)) {
        origin_mtx <- t(get_genotype_origin(obj, variants = short_variants))
    }

    colnames(gt) <- short_variants
    colnames(msk) <- short_variants
    selected_variants <- short_variants

    common_rows <- intersect(rownames(gt), rownames(msk))
    common_cols <- intersect(colnames(gt), colnames(msk))

    if (length(common_rows) == 0L || length(common_cols) == 0L) {
        stop("Fatal: No overlap between gt matrix and mask.")
    }

    # 5. Application of NGT_MASK
    gt_filtered <- gt[common_rows, common_cols, drop = FALSE]

    # Set value 3 for filtered genotypes
    gt_filtered[cbind(row(msk)[msk], col(msk)[msk])] <- 3

    tmp_heamtap_matrix_filtered_noMissing <- gt_filtered[
        rowSums(gt_filtered == 3) == 0,
        ,
        drop = FALSE
    ]
    tmp_heamtap_matrix_filtered_withMissing <- gt_filtered[
        rowSums(gt_filtered == 3) > 0,
        ,
        drop = FALSE
    ]

    if (nrow(tmp_heamtap_matrix_filtered_withMissing) > 0) {
        tmp_heamtap_matrix_filtered_withMissing[
            tmp_heamtap_matrix_filtered_withMissing == 3
        ] <- NA
    }
    # The names of the clones are those of the table of the object (one name per
    # genotype, in the native and the COMPASS views, renaming included)
    clone_names <- clone_name_lookup(obj)
    results_clustering <- generate_clonal_labels(
        ngt_matrix = tmp_heamtap_matrix_filtered_noMissing,
        target_variants_df = selected_variants_df,
        ignore_missing = TRUE,
        clone_names = clone_names
    )

    clustered_samples <- setNames(
        results_clustering$cell_metadata$clonal_cluster_id,
        nm = results_clustering$cell_metadata$cell_barcode
    )

    ### Reassign too small sample clusters
    res_table_clusters <- table(clustered_samples)
    too_small_clusters <- names(res_table_clusters)[
        res_table_clusters / nrow(gt) < min_prop_cluster
    ]
    clustered_samples[clustered_samples %in% too_small_clusters] <- "small"

    small_cluster <- clustered_samples[clustered_samples == "small"] |>
        as.factor()
    nonSmall_cluster <- clustered_samples[clustered_samples != "small"] |>
        sort() |>
        as.factor()
    # Largest clone first; the names are those of generate_clonal_labels(), not
    # renumbered here (without a table of the names they already follow the sizes)
    nonSmall_cluster <- forcats::fct_infreq(nonSmall_cluster)
    clustered_samples <- forcats::fct_c(nonSmall_cluster, small_cluster)
    names(clustered_samples) <- c(names(nonSmall_cluster), names(small_cluster))

    clustered_samples <- forcats::fct_infreq(clustered_samples)

    # Objects without a table of the names keep the clones renamed by the user
    if (is.null(clone_names) && !is.null(obj$dna_clones_renamed)) {
        valid_cells <- intersect(
            names(obj$dna_clones_renamed),
            rownames(tmp_heamtap_matrix_filtered_noMissing)
        )
        clustered_samples <- obj$dna_clones_renamed[valid_cells]
    }
    ### Reorder
    if (is.null(origin_mtx)) {
        sorted_clusters <- sort(clustered_samples)
    } else {
        # Inside a clone the cells run from the most native to the least native
        pct_native <- origin_pct_native(origin_mtx[names(clustered_samples), , drop = FALSE])
        pct_native[is.na(pct_native)] <- -1
        sorted_clusters <- clustered_samples[order(
            as.integer(clustered_samples),
            -pct_native,
            names(clustered_samples)
        )]
    }
    tmp_heamtap_matrix_filtered_noMissing_ordered <- tmp_heamtap_matrix_filtered_noMissing[
        names(sorted_clusters),
        ,
        drop = FALSE
    ]
    desired_levels <- levels(sorted_clusters)

    # rbind with samples with missing info
    if (heatmap_include_all_samples) {
        tmp_heamtap_matrix_filtered_complete_ordered <- rbind(
            tmp_heamtap_matrix_filtered_noMissing_ordered,
            tmp_heamtap_matrix_filtered_withMissing
        )

        heatmap_split_vector <- c(
            as.character(sorted_clusters),
            rep("missing", nrow(tmp_heamtap_matrix_filtered_withMissing))
        )

        heatmap_split_vector <- factor(
            heatmap_split_vector,
            levels = c(desired_levels, "missing")
        )
    } else {
        tmp_heamtap_matrix_filtered_complete_ordered <- tmp_heamtap_matrix_filtered_noMissing_ordered

        heatmap_split_char <- as.character(sorted_clusters)
        keep_idx <- heatmap_split_char != "small"

        tmp_heamtap_matrix_filtered_complete_ordered <- tmp_heamtap_matrix_filtered_complete_ordered[
            keep_idx,
            ,
            drop = FALSE
        ]
        heatmap_split_char <- heatmap_split_char[keep_idx]

        final_levels <- desired_levels[desired_levels != "small"]
        heatmap_split_vector <- factor(
            heatmap_split_char,
            levels = final_levels
        )
    }
    # What is drawn: the genotypes, with their origin after COMPASS (the hue is the
    # genotype, the lightness the origin)
    origin_final <- NULL
    if (!is.null(origin_mtx)) {
        origin_final <- origin_mtx[
            rownames(tmp_heamtap_matrix_filtered_complete_ordered),
            colnames(tmp_heamtap_matrix_filtered_complete_ordered),
            drop = FALSE
        ]
    }
    legend_title <- if (!isTRUE(use_imputed)) {
        "Genotype\nnative calls"
    } else if (is.null(origin_final)) {
        "Genotype"
    } else {
        sprintf(
            "Genotype\nCOMPASS: %.0f%% native",
            100 * sum(origin_final == genotype_origin_levels[["native"]]) /
                max(1L, sum(origin_final > genotype_origin_levels[["not inferred"]]))
        )
    }
    encoding <- heatmap_genotype_encoding(
        tmp_heamtap_matrix_filtered_complete_ordered,
        origin_final,
        title = legend_title
    )

    heatmap_true_levels <- levels(clustered_samples)[
        levels(clustered_samples) != "small"
    ]
    # The colour of a clone is the one it has in the other figures of the clones
    cluster_palette <- clone_colors_of(obj, levels(clustered_samples))
    annotationColor <- list(
        Cluster = c(
            cluster_palette[heatmap_true_levels],
            "missing" = "grey",
            "small" = "#333333"
        )
    )
    dna_variant_annotation <- ComplexHeatmap::rowAnnotation(
        Cluster = heatmap_split_vector,
        col = annotationColor,
        show_annotation_name = FALSE,
        show_legend = FALSE
    )

    # Verify colnames before plotting
    idx_colnames <- lapply(
        colnames(tmp_heamtap_matrix_filtered_complete_ordered),
        function(x) {
            which(grepl(x, selected_variants_df$variant_id))
        }
    ) |>
        unlist(use.names = FALSE)

    new_colnames <- paste0(
        selected_variants_df$gene[idx_colnames],
        "   \n",
        selected_variants_df$cdna[idx_colnames]
    )
    ## The share of native calls: of each variant above its column, of each clone at the
    ## right of its rows (the name of the clone stays at the left)
    row_titles <- NULL
    variant_titles <- NULL
    clone_native_annotation <- NULL
    if (!is.null(origin_final)) {
        row_titles <- levels(droplevels(heatmap_split_vector))
        variant_titles <- unname(heatmap_variant_native_labels(origin_final, selected_variants))
        if (isTRUE(show_clone_native)) {
            clone_native_annotation <- heatmap_clone_native_annotation(
                heatmap_clone_native_labels(origin_final, heatmap_split_vector)
            )
        }
    }
    ## Heatmap
    heatmap <- ComplexHeatmap::Heatmap(
        encoding$matrix,
        row_order = rownames(tmp_heamtap_matrix_filtered_complete_ordered),
        row_title = if (is.null(row_titles)) character(0) else row_titles,
        row_title_rot = 0,
        column_names_rot = 45,
        row_split = heatmap_split_vector,
        show_column_dend = FALSE,
        column_split = selected_variants,
        column_title = variant_titles,
        column_title_side = "top",
        column_title_rot = if (length(variant_titles) > 6L) 90 else 0,
        column_title_gp = grid::gpar(fontsize = 9),
        column_labels = new_colnames,
        cluster_rows = FALSE,
        show_row_names = FALSE,
        na_col = "black",
        col = encoding$col,
        show_heatmap_legend = TRUE,
        left_annotation = dna_variant_annotation,
        right_annotation = clone_native_annotation,
        heatmap_legend_param = encoding$legend
    )
    return(list(
        "heatmap" = heatmap,
        "clones" = clustered_samples
    ))
}


#'
#' @description
#' Extracts and formats data from a ScIGMA_object MAE to feed the COMPASS MCMC backend.
#' Computes M_ref and M_alt from Depth and VAF. Aggregates amplicon depths by Gene to form
#' the region count matrix (C). Computes the 0-based topological mapping vector (locus_regions).
#'
#' @param obj A ScIGMA_object (R6) containing the MAE.
#' @param selected_variants Character vector. The exact variant IDs to include in the phylogeny.
#'
#' @return A list containing:
#'   - M_ref: Matrix (Cells x Variants) of Reference allele counts.
#'   - M_alt: Matrix (Cells x Variants) of Alternate allele counts.
#'   - C: Matrix (Cells x Genes) of total region depth.
#'   - locus_regions: Integer vector (0-based) mapping each variant to its column in C.
#'   - regions: Character vector of the region names (`<chromosome>_<gene>`), in
#'     the order of the columns of C (genomic order).
#'   - region_chromosomes: Chromosome of each region, in the same order.
#'
#' @noRd
build_compass_matrices <- function(obj, selected_variants) {
    message("Building COMPASS topological and count matrices...")

    # Extraction from MAE (Variants x Cells)
    dp_full <- SummarizedExperiment::assay(obj$mae[["dna_variants"]], "dp")
    vaf_full <- SummarizedExperiment::assay(obj$mae[["dna_variants"]], "vaf")

    dp_sub <- as.matrix(dp_full[selected_variants, , drop = FALSE])
    vaf_sub <- as.matrix(vaf_full[selected_variants, , drop = FALSE])

    dp_mat <- t(dp_sub)
    vaf_mat <- t(vaf_sub)

    M_alt <- round(dp_mat * (vaf_mat / 100))
    M_ref <- dp_mat - M_alt

    missing_mask <- vaf_mat < 0
    M_alt[missing_mask] <- NA
    M_ref[missing_mask] <- NA

    amp_full <- SummarizedExperiment::assay(obj$mae[["amplicons"]], "counts")

    # One region per gene, in genomic order (chromosome, then start): COMPASS
    # relies on this order to decide which regions are adjacent. An amplicon
    # without a gene forms its own region instead of being pooled with unrelated
    # loci of the chromosome.
    cnv_annotated <- amplicon_gene_table(obj$mae)
    cnv_annotated <- cnv_annotated[
        order(chrom_rank(cnv_annotated$chrom), cnv_annotated$start_pos),
        ,
        drop = FALSE
    ]
    unresolved <- is.na(cnv_annotated$symbol) | cnv_annotated$symbol == "Unknown"
    cnv_annotated$compass_region <- paste0(
        normalize_chrom(cnv_annotated$chrom),
        "_",
        ifelse(unresolved, cnv_annotated$dna_id, cnv_annotated$symbol)
    )
    region_levels <- unique(cnv_annotated$compass_region)
    region_chromosomes <- normalize_chrom(cnv_annotated$chrom)[match(
        region_levels,
        cnv_annotated$compass_region
    )]

    amp_mat <- t(as.matrix(amp_full))

    C_mat <- aggregate_matrix_by_mappingTable(
        numeric_matrix = amp_mat,
        mapping_table = cnv_annotated,
        feature_column_name = dna_id,
        group_column_name = compass_region,
        group_levels = region_levels
    )

    # ---- 3. Topological Mapping (locus_regions) ----
    dna_id_table <- as.data.frame(SummarizedExperiment::rowData(obj$mae[[
        "dna_variants"
    ]]))
    snv_info <- dna_id_table[selected_variants, , drop = FALSE]

    snv_to_gene <- data.frame(
        variant_id = rownames(snv_info),
        amplicon = snv_info$amplicon
    )
    snv_to_gene$compass_region <- cnv_annotated$compass_region[match(
        snv_to_gene$amplicon,
        cnv_annotated$dna_id
    )]

    snv_to_gene <- snv_to_gene[
        match(selected_variants, snv_to_gene$variant_id),
    ]
    snv_to_gene$compass_region[is.na(snv_to_gene$compass_region)] <- "0_Unknown"

    gene_cols <- colnames(C_mat)
    stopifnot(identical(gene_cols, region_levels))
    locus_regions <- match(snv_to_gene$compass_region, gene_cols) - 1L

    if (any(is.na(locus_regions))) {
        stop(
            "Fatal: Some selected variants could not be mapped to a valid region in matrix C."
        )
    }

    message("Matrices successfully built for COMPASS.")

    return(list(
        M_ref = M_ref,
        M_alt = M_alt,
        C = C_mat,
        locus_regions = locus_regions,
        variants = selected_variants,
        regions = gene_cols,
        region_chromosomes = region_chromosomes
    ))
}

#' Prepare all inputs of the COMPASS backend from a ScIGMA object
#'
#' @description
#' Single place where the matrices and annotation vectors expected by
#' `run_compass_mcmc()` are derived from the MultiAssayExperiment. It is shared
#' by the Shiny module and by `run_compass_inference()`.
#'
#' @param obj A ScIGMA_object (R6) holding the filtered MAE.
#' @param target_vars Character vector of variant IDs (rownames of
#'   `dna_variants`). Defaults to the selected variants (`obj$variants.filtered`)
#'   or, when none were selected, to all variants of the MAE.
#'
#' @return A list with `target_vars`, `variant_matrices` (`REF`, `ALT`, `GT`),
#'   `locus_regions` (0-based), `region_matrix` (regions x cells),
#'   `locus_names`, `locus_chromosomes`, `region_names`, `region_chromosomes`
#'   and `use_cna`.
#' @noRd
prepare_compass_inputs <- function(obj, target_vars = NULL) {
    if (is.null(target_vars)) {
        target_vars <- if (is.null(obj$variants.filtered)) {
            rownames(obj$mae[["dna_variants"]])
        } else {
            rownames(obj$variants.filtered)
        }
    }

    compass_inputs <- build_compass_matrices(
        obj = obj,
        selected_variants = target_vars
    )

    mat_ref <- t(as.matrix(compass_inputs$M_ref))
    mat_alt <- t(as.matrix(compass_inputs$M_alt))
    mat_cna <- t(as.matrix(compass_inputs$C))

    gt_assay <- SummarizedExperiment::assay(obj$mae[["dna_variants"]], "gt")
    mat_gt <- as.matrix(gt_assay[target_vars, , drop = FALSE])
    mat_gt[mat_gt == 3L] <- NA

    storage.mode(mat_ref) <- "integer"
    storage.mode(mat_alt) <- "integer"
    storage.mode(mat_cna) <- "integer"
    storage.mode(mat_gt) <- "integer"

    # Locus and chromosome mapping
    snv_sub <- as.data.frame(SummarizedExperiment::rowData(obj$mae[[
        "dna_variants"
    ]]))[target_vars, ]

    # The names and chromosomes given to COMPASS must describe the rows of the
    # region matrix, in the same order (its adjacency logic depends on it).
    region_names <- compass_inputs$regions
    region_chromosomes <- compass_inputs$region_chromosomes
    stopifnot(
        identical(region_names, rownames(mat_cna)),
        length(region_chromosomes) == length(region_names)
    )

    list(
        target_vars = target_vars,
        variant_matrices = list(REF = mat_ref, ALT = mat_alt, GT = mat_gt),
        locus_regions = as.integer(compass_inputs$locus_regions),
        region_matrix = mat_cna,
        locus_names = snv_sub$gene,
        locus_chromosomes = normalize_chrom(snv_sub$chrom),
        region_names = region_names,
        region_chromosomes = region_chromosomes,
        use_cna = ncol(mat_ref) == ncol(mat_cna)
    )
}

#' Apply COMPASS results to a ScIGMA object
#'
#' @description
#' Single place where the COMPASS output files are turned into the imputed
#' genotype assay, the clonal labels and the phylogeny stored in the object. It
#' is shared by the Shiny module and by `run_compass_inference()`. The object is
#' modified in place (R6 reference semantics): the MAE and the Seurat object are
#' restricted to the singlet cells, the `compass_imputed` assay is added, and
#' `dna.clones`, `dna_clone_colors` and `metadata(mae)$compass` are set.
#'
#' @param obj A ScIGMA_object (R6) holding the MAE that was given to COMPASS.
#' @param prefix Character. Output prefix of the COMPASS run.
#' @param target_vars Character vector of the variant IDs given to COMPASS.
#' @param tree_dot_path Character. Path of the phylogeny in Graphviz format.
#' @param seed,chains,chain_length Run parameters (seed and MCMC settings),
#'   recorded in `metadata(mae)$compass` and, for the seed, in `obj$seed_log`.
#'   Entries left `NULL` are not recorded.
#'
#' @return The modified object, invisibly.
#' @noRd
apply_compass_results <- function(
    obj,
    prefix,
    target_vars,
    tree_dot_path = paste0(prefix, "_tree.gv"),
    seed = NULL,
    chains = NULL,
    chain_length = NULL
) {
    mat_imputed <- get_imputed_genotypes(prefix_out = prefix)
    cells_to_keep <- rownames(mat_imputed)

    if (length(cells_to_keep) == 0) {
        stop("COMPASS filtered all cells (pure doublets).")
    }

    # Subsetting the MAE (and the Seurat object) to the surviving singlets
    obj$mae <- obj$mae[, cells_to_keep, ]

    if (!is.null(obj$seurat_object)) {
        valid_seurat_cells <- intersect(
            cells_to_keep,
            colnames(obj$seurat_object)
        )
        obj$seurat_object <- subset(
            obj$seurat_object,
            cells = valid_seurat_cells
        )
    }

    # Reconstructing the imputed genotype matrix over all variants (3 = missing)
    mat_imputed_t <- t(mat_imputed)
    full_imputed <- matrix(
        3L,
        nrow = nrow(obj$mae[["dna_variants"]]),
        ncol = length(cells_to_keep)
    )
    rownames(full_imputed) <- rownames(obj$mae[["dna_variants"]])
    colnames(full_imputed) <- cells_to_keep
    full_imputed[target_vars, ] <- mat_imputed_t

    SummarizedExperiment::assay(
        obj$mae[["dna_variants"]],
        "compass_imputed"
    ) <- full_imputed

    # Clonal assignment
    obj$dna_clones_renamed <- NULL

    mat_imputed_for_clones <- t(full_imputed[target_vars, , drop = FALSE])

    if (is.null(obj$variants.filtered)) {
        target_variants_df <- as.data.frame(
            SummarizedExperiment::rowData(obj$mae[["dna_variants"]])[
                target_vars,
            ]
        )
    } else {
        target_variants_df <- obj$variants.filtered
    }

    # A COMPASS clone takes the name of the native clone with the same genotype;
    # a genotype that only COMPASS sees takes the next free number
    clustering_res <- generate_clonal_labels(
        ngt_matrix = mat_imputed_for_clones,
        target_variants_df = target_variants_df,
        ignore_missing = FALSE,
        clone_names = clone_name_lookup(obj, "native")
    )

    obj$dna.clones <- setNames(
        as.factor(clustering_res$cell_metadata$clonal_cluster_id),
        clustering_res$cell_metadata$cell_barcode
    )
    record_clone_names(obj, clustering_res$cluster_definitions, "compass")

    # One colour per name, hence per genotype, in the native and the COMPASS figures
    obj$dna_clone_colors <- generate_clone_palette(clone_palette_names(
        obj$dna.clones,
        obj$dna.clones_pre_compass,
        n_cells = ncol(obj$mae[["dna_variants"]])
    ))

    tree_dot_content <- if (file.exists(tree_dot_path)) {
        paste(readLines(tree_dot_path, warn = FALSE), collapse = "\n")
    } else {
        NULL
    }

    # Which genotypes are native and which COMPASS inferred (see fct_genotype_origin.R)
    origin <- origin_from_experiment(
        obj$mae[["dna_variants"]],
        full_imputed,
        target_vars
    )

    S4Vectors::metadata(obj$mae)$compass <- Filter(
        Negate(is.null),
        list(
            singlet_barcodes = cells_to_keep,
            target_variants = target_vars,
            origin = origin,
            origin_levels = genotype_origin_levels,
            tree_dot = tree_dot_content,
            seed = seed,
            chains = chains,
            chain_length = chain_length
        )
    )

    if (!is.null(seed)) {
        scigma_log_seed("COMPASS", seed, obj, verbose = FALSE)
    }

    invisible(obj)
}

#' Remove the COMPASS results from an object
#'
#' @description
#' The imputed genotypes, the metadata of the run (and with them the origin of
#' the genotypes) and what follows from them: the clones, their renaming and the
#' clones that the CNV analysis uses. Called when the selection of the variants
#' changes, so that no stale COMPASS result is read afterwards (the assay used to
#' outlive the purge of the metadata).
#'
#' @param obj A `ScIGMA_object` (R6).
#' @return The object, invisibly.
#' @noRd
drop_compass_results <- function(obj) {
    if (!is.null(obj$mae)) {
        if ("dna_variants" %in% names(obj$mae)) {
            experiment <- obj$mae[["dna_variants"]]
            if ("compass_imputed" %in% SummarizedExperiment::assayNames(experiment)) {
                SummarizedExperiment::assay(experiment, "compass_imputed") <- NULL
                obj$mae[["dna_variants"]] <- experiment
            }
        }
        S4Vectors::metadata(obj$mae)$compass <- NULL
    }
    obj$dna.clones <- NULL
    obj$dna_clones_renamed <- NULL
    obj$cnv.active.clones <- NULL
    # The names of the native clones stay; those of the COMPASS genotypes go
    if (!is.null(obj$dna_clone_names)) {
        native <- obj$dna_clone_names[obj$dna_clone_names$Source == "native", , drop = FALSE]
        obj$dna_clone_names <- if (nrow(native) > 0L) native else NULL
    }
    invisible(obj)
}

#' Generate stable color palette for DNA clones
#' @param clone_levels Character vector or factor of clone names
#' @return Named character vector of hex colors
#' @importFrom viridisLite turbo
generate_clone_palette <- function(clone_levels) {
    unique_clones <- unique(as.character(clone_levels))
    unique_clones <- unique_clones[!is.na(unique_clones)]

    missing_tags <- c("Missing", "Missing/ADO", "NA", "Unknown", "missing")
    is_missing <- unique_clones %in% missing_tags

    base_clones <- sort(unique_clones[!is_missing])

    clone_colors <- c()
    if (length(base_clones) > 0) {
        clone_colors <- viridisLite::turbo(n = length(base_clones))
        names(clone_colors) <- base_clones
    }

    missing_colors <- c("Missing" = "#e0e0e0")
    clone_colors <- c(clone_colors, missing_colors)
    small_color <- c("small" = "#00000019")
    clone_colors <- c(clone_colors, small_color)

    return(clone_colors)
}
