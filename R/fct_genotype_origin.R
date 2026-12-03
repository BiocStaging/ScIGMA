# Origin of the genotypes shown after COMPASS: native call or inferred.
#
# COMPASS never keeps the native calls. It reads the REF/ALT counts only, and
# every singlet gets the genotype (0, 1 or 2) of its node in the tree at every
# target variant (`compass_imputed`). For each (variant, cell) the origin
# compares that genotype with the native call that the application would have
# shown:
#   1 native       a usable native call that COMPASS confirms
#   2 imputed      any other genotype that COMPASS gives: no usable native call
#                  (missing, removed by the ScIGMA quality filters, or flagged by
#                  the Tapestri FILTER_MASK), or a usable native call that the
#                  tree changes
#   0 not inferred COMPASS gives no genotype (a variant it was not given)
# The native calls and COMPASS read the same reads: a native call that the tree
# changes is a correction, not an independent confirmation.
# Until 0.99.7 a code 3 ("contradicted") held the native calls that the tree
# changes; an object saved then is read with these calls as imputed (see
# `fold_contradicted_origin()`).

#' Codes of the genotype origin
#'
#' @noRd
genotype_origin_levels <- c(
    "not inferred" = 0L,
    "native" = 1L,
    "imputed" = 2L
)

#' Origin codes of an object saved before the merge of "contradicted" into "imputed"
#'
#' The code 3 that the stored origin of such an object may hold is read as imputed.
#'
#' @param origin Integer matrix of origin codes.
#' @return The matrix, with the code 3 replaced by the code of "imputed".
#' @noRd
fold_contradicted_origin <- function(origin) {
    legacy_contradicted <- 3L
    origin[origin == legacy_contradicted] <- genotype_origin_levels[["imputed"]]
    origin
}

#' Origin of each genotype, from the native calls and the COMPASS genotypes
#'
#' @description
#' Pure function on matrices of the same dimensions (variants x cells). A native
#' call is usable when it is 0, 1 or 2 and the filter mask is absent or zero
#' (`NA` in the genotypes is not usable, `NA` in the mask is not flagged).
#'
#' @param native_gt Matrix of native genotypes (0, 1, 2; 3 or `NA` for missing).
#' @param native_mask Matrix of the Tapestri filter mask (nonzero or `TRUE`
#'   means flagged), or `NULL` when there is none.
#' @param compass_gt Matrix of the COMPASS genotypes (0, 1, 2). A genotype is
#'   native when a usable native call equals it, imputed when it is not (no
#'   usable native call, or one that differs).
#' @return Integer matrix with the dimnames of `compass_gt`, coded as in
#'   `genotype_origin_levels`.
#' @noRd
compute_genotype_origin <- function(native_gt, native_mask = NULL, compass_gt) {
    if (!identical(dim(native_gt), dim(compass_gt))) {
        stop("The native and COMPASS genotypes must have the same dimensions.", call. = FALSE)
    }
    if (!is.null(native_mask) && !identical(dim(native_mask), dim(compass_gt))) {
        stop("The filter mask and the COMPASS genotypes must have the same dimensions.", call. = FALSE)
    }
    native <- as.integer(native_gt)
    compass <- as.integer(compass_gt)

    usable <- !is.na(native) & native >= 0L & native <= 2L
    if (!is.null(native_mask)) {
        flagged <- as.integer(native_mask)
        usable <- usable & !(!is.na(flagged) & flagged != 0L)
    }
    inferred <- !is.na(compass) & compass >= 0L & compass <= 2L

    origin <- integer(length(compass))
    origin[inferred] <- genotype_origin_levels[["imputed"]]
    origin[which(inferred & usable & native == compass)] <- genotype_origin_levels[["native"]]

    dim(origin) <- dim(compass_gt)
    dimnames(origin) <- dimnames(compass_gt)
    origin
}

#' The MultiAssayExperiment of an object
#'
#' @param x A `ScIGMA_object` (R6) or a `MultiAssayExperiment`.
#' @noRd
origin_mae <- function(x) {
    if (inherits(x, "MultiAssayExperiment")) x else x$mae
}

#' Whether COMPASS results are available
#'
#' Both the metadata written by COMPASS and the `compass_imputed` assay must be
#' there. Testing the assay alone is not enough: it can outlive a purge of the
#' metadata.
#'
#' @param x A `ScIGMA_object` (R6) or a `MultiAssayExperiment`.
#' @return `TRUE` or `FALSE`.
#' @noRd
has_compass <- function(x) {
    mae <- origin_mae(x)
    if (is.null(mae) || !"dna_variants" %in% names(mae)) {
        return(FALSE)
    }
    !is.null(S4Vectors::metadata(mae)$compass) &&
        "compass_imputed" %in% SummarizedExperiment::assayNames(mae[["dna_variants"]])
}

#' Origin of the COMPASS genotypes of the target variants
#'
#' Reads only the rows of the target variants of `gt` and of the filter mask
#' (a small subset, also when they are HDF5-backed).
#'
#' @param experiment The `dna_variants` experiment, restricted to the singlets
#'   of `imputed`.
#' @param imputed Matrix of the COMPASS genotypes (variants x singlets, 3 for the
#'   variants that COMPASS was not given).
#' @param targets Ids of the target variants.
#' @return Integer matrix, target variants x singlets.
#' @noRd
origin_from_experiment <- function(experiment, imputed, targets) {
    targets <- intersect(targets, rownames(imputed))
    cells <- colnames(imputed)
    native <- as.matrix(SummarizedExperiment::assay(experiment, "gt")[targets, cells, drop = FALSE])
    mask <- NULL
    if ("variant_filter_mask" %in% SummarizedExperiment::assayNames(experiment)) {
        mask <- as.matrix(
            SummarizedExperiment::assay(experiment, "variant_filter_mask")[targets, cells, drop = FALSE]
        )
    }
    compute_genotype_origin(native, mask, imputed[targets, cells, drop = FALSE])
}

#' Origin of the genotypes of the target variants, computed from the MAE
#'
#' @param mae A `MultiAssayExperiment` after COMPASS.
#' @return Integer matrix, target variants x singlets.
#' @noRd
compute_compass_origin <- function(mae) {
    experiment <- mae[["dna_variants"]]
    imputed <- as.matrix(SummarizedExperiment::assay(experiment, "compass_imputed"))
    targets <- S4Vectors::metadata(mae)$compass$target_variants
    if (is.null(targets)) {
        # Objects saved before the targets were recorded: the rows that COMPASS filled
        targets <- rownames(imputed)[rowSums(imputed != 3L) > 0L]
    }
    origin_from_experiment(experiment, imputed, targets)
}

#' The stored origin of the COMPASS genotypes, or the one computed on the fly
#'
#' @param x A `ScIGMA_object` (R6) or a `MultiAssayExperiment`.
#' @return Integer matrix, target variants x singlets.
#' @noRd
compass_origin_matrix <- function(x) {
    mae <- origin_mae(x)
    if (!has_compass(mae)) {
        stop(
            "COMPASS has not been run on these data: there are no inferred genotypes to compare with the native calls.",
            call. = FALSE
        )
    }
    stored <- S4Vectors::metadata(mae)$compass$origin
    if (!is.null(stored)) {
        return(fold_contradicted_origin(stored))
    }
    compute_compass_origin(mae)
}

#' Origin of the genotypes, per variant and cell
#'
#' @param x A `ScIGMA_object` (R6) or a `MultiAssayExperiment`, after COMPASS.
#' @param variants Character vector of variant ids (the row names of the
#'   `dna_variants` assays), or `NULL` for the variants given to COMPASS. A
#'   variant that COMPASS was not given gets a row of 0 ("not inferred").
#' @param cells Character vector of barcodes, or `NULL` for all singlets. The
#'   barcodes that are not in the data are dropped.
#' @return Integer matrix, variants x cells, coded as in `genotype_origin_levels`.
#' @noRd
get_genotype_origin <- function(x, variants = NULL, cells = NULL) {
    origin <- compass_origin_matrix(x)
    if (!is.null(cells)) {
        origin <- origin[, intersect(cells, colnames(origin)), drop = FALSE]
    }
    if (is.null(variants)) {
        return(origin)
    }
    known <- rownames(SummarizedExperiment::assay(origin_mae(x)[["dna_variants"]], "compass_imputed"))
    unknown <- setdiff(variants, known)
    if (length(unknown) > 0L) {
        stop(
            sprintf("Unknown variants: %s.", paste(utils::head(unknown, 5L), collapse = ", ")),
            call. = FALSE
        )
    }
    result <- matrix(
        genotype_origin_levels[["not inferred"]],
        nrow = length(variants),
        ncol = ncol(origin),
        dimnames = list(variants, colnames(origin))
    )
    inferred <- intersect(variants, rownames(origin))
    result[inferred, ] <- origin[inferred, , drop = FALSE]
    result
}

#' Counts and percentages of the origin of a block of calls
#'
#' @param origin Integer matrix of origins (variants x cells).
#' @return One-row data frame (`N_Calls` counts the inferred calls).
#' @noRd
origin_counts <- function(origin) {
    native <- sum(origin == genotype_origin_levels[["native"]])
    imputed <- sum(origin == genotype_origin_levels[["imputed"]])
    calls <- native + imputed
    pct <- function(n) if (calls > 0L) 100 * n / calls else NA_real_
    data.frame(
        N_Calls = calls,
        N_Native = native,
        N_Imputed = imputed,
        Pct_Native = pct(native),
        Pct_Imputed = pct(imputed)
    )
}

#' Summarise where the COMPASS genotypes come from
#'
#' @description
#' After COMPASS every genotype is the one of the cell's node in the tree. Each
#' (variant, cell) call is classed as `native` (a usable native call that COMPASS
#' confirms) or `imputed` (any other genotype that COMPASS gives: no usable
#' native call, because it is missing, removed by the quality filters or flagged
#' by the Tapestri filter mask, or a usable native call that the tree changes).
#' Native calls and COMPASS use the same reads, so a native call that the tree
#' changes is a correction, not an independent confirmation. The percentages are
#' over the calls that COMPASS inferred.
#'
#' @param obj A `ScIGMA_object` (R6) or a `MultiAssayExperiment`, after COMPASS.
#' @param by Level of the summary: `"overall"` (one row), `"variant"`, `"cell"`,
#'   `"clone"` (calls pooled over the cells of each clone; the cells without a
#'   clone are left out) or `"clone_variant"`.
#' @param clones Named factor or vector of clones, by barcode; for `"clone"` and
#'   `"clone_variant"`. `NULL` uses `obj$dna.clones`.
#' @return A data frame with the counts `N_Calls`, `N_Native`, `N_Imputed` and
#'   the percentages `Pct_Native`, `Pct_Imputed`, preceded by the columns that
#'   identify the level
#'   (`Barcode`, `Variant_ID`, `Clone`, `N_Cells`). For `"clone"` it also gives
#'   `Pct_Cells_Fully_Native`, the percentage of the cells of the clone whose
#'   inferred genotypes are all native.
#' @examples
#' obj <- example_scigma_object()
#' summarise_genotype_origin(obj)
#' summarise_genotype_origin(obj, by = "clone")
#' @export
summarise_genotype_origin <- function(
    obj,
    by = c("overall", "variant", "cell", "clone", "clone_variant"),
    clones = NULL
) {
    by <- match.arg(by)
    origin <- compass_origin_matrix(obj)

    if (by == "overall") {
        return(origin_counts(origin))
    }
    if (by == "variant") {
        rows <- lapply(rownames(origin), function(v) origin_counts(origin[v, , drop = FALSE]))
        return(cbind(Variant_ID = rownames(origin), do.call(rbind, rows), row.names = NULL))
    }
    if (by == "cell") {
        rows <- lapply(colnames(origin), function(cell) origin_counts(origin[, cell, drop = FALSE]))
        return(cbind(Barcode = colnames(origin), do.call(rbind, rows), row.names = NULL))
    }

    if (is.null(clones)) {
        clones <- if (inherits(obj, "MultiAssayExperiment")) NULL else obj$dna.clones
    }
    if (is.null(clones)) {
        stop("No clones: give `clones` or assign the clones of the object first.", call. = FALSE)
    }
    clone_of_cell <- as.character(clones[colnames(origin)])
    clone_levels <- if (is.factor(clones)) levels(clones) else sort(unique(as.character(clones)))
    clone_levels <- clone_levels[clone_levels %in% clone_of_cell]
    cells_of <- lapply(clone_levels, function(clone) which(clone_of_cell == clone))
    names(cells_of) <- clone_levels

    if (by == "clone") {
        rows <- lapply(clone_levels, function(clone) {
            block <- origin[, cells_of[[clone]], drop = FALSE]
            counts <- origin_counts(block)
            fully_native <- colSums(block != genotype_origin_levels[["native"]] &
                block != genotype_origin_levels[["not inferred"]]) == 0L
            cbind(
                Clone = clone,
                N_Cells = ncol(block),
                counts,
                Pct_Cells_Fully_Native = 100 * mean(fully_native)
            )
        })
        return(do.call(rbind, c(rows, list(make.row.names = FALSE))))
    }

    rows <- lapply(clone_levels, function(clone) {
        block <- origin[, cells_of[[clone]], drop = FALSE]
        per_variant <- lapply(rownames(block), function(v) origin_counts(block[v, , drop = FALSE]))
        cbind(
            Clone = clone,
            Variant_ID = rownames(block),
            N_Cells = ncol(block),
            do.call(rbind, per_variant)
        )
    })
    do.call(rbind, c(rows, list(make.row.names = FALSE)))
}

#' Cells whose genotypes are native enough
#'
#' @param obj A `ScIGMA_object` (R6) or a `MultiAssayExperiment`, after COMPASS.
#' @param min_pct Number between 0 and 100: the minimum percentage of native
#'   calls among the calls that COMPASS inferred for the cell (inclusive). 0 keeps
#'   every cell.
#' @return Character vector of barcodes.
#' @noRd
native_supported_cells <- function(obj, min_pct) {
    cells <- colnames(compass_origin_matrix(obj))
    if (is.null(min_pct) || is.na(min_pct) || min_pct <= 0) {
        return(cells)
    }
    per_cell <- summarise_genotype_origin(obj, by = "cell")
    keep <- !is.na(per_cell$Pct_Native) & per_cell$Pct_Native >= min_pct - 1e-9
    per_cell$Barcode[keep]
}
