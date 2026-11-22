# The origin of the genotypes in what the user exports.

#' Per-cell counts of native, imputed and contradicted calls, for the cell metadata
#'
#' @param obj A `ScIGMA_object` (R6) or a `MultiAssayExperiment`, after COMPASS.
#' @param cells Barcodes of the table (default: the cells that COMPASS saw).
#' @return A data frame with `Cell_Barcode`, `Genotypes_Native`,
#'   `Genotypes_Imputed`, `Genotypes_Contradicted` (numbers of calls) and
#'   `Pct_Native` (native calls over the calls that COMPASS inferred; contradicted
#'   calls count as not native). A cell that COMPASS did not see (a doublet) has
#'   `NA`.
#' @noRd
genotype_origin_cell_table <- function(obj, cells = NULL) {
    origin <- compass_origin_matrix(obj)
    native <- colSums(origin == genotype_origin_levels[["native"]])
    imputed <- colSums(origin == genotype_origin_levels[["imputed"]])
    contradicted <- colSums(origin == genotype_origin_levels[["contradicted"]])
    calls <- native + imputed + contradicted
    by_cell <- data.frame(
        Genotypes_Native = as.integer(native),
        Genotypes_Imputed = as.integer(imputed),
        Genotypes_Contradicted = as.integer(contradicted),
        Pct_Native = ifelse(calls > 0L, 100 * native / calls, NA_real_),
        row.names = colnames(origin)
    )
    if (is.null(cells)) {
        cells <- colnames(origin)
    }
    table <- by_cell[match(cells, rownames(by_cell)), , drop = FALSE]
    cbind(Cell_Barcode = cells, table, row.names = NULL)
}

#' The origin of each genotype as words, for the CSV tables
#'
#' One row per variant that COMPASS was given and one column per cell, in the
#' order of the COMPASS genotypes matrix. The variants that COMPASS was not given
#' have no inferred genotype and are not listed.
#'
#' @param obj A `ScIGMA_object` (R6) or a `MultiAssayExperiment`, after COMPASS.
#' @return A character matrix of "native", "imputed", "contradicted" or "not
#'   inferred".
#' @noRd
genotype_origin_labelled_matrix <- function(obj) {
    origin <- compass_origin_matrix(obj)
    matrix(
        names(genotype_origin_levels)[match(origin, genotype_origin_levels)],
        nrow = nrow(origin),
        dimnames = dimnames(origin)
    )
}

#' The codes of the origin, aligned on the cells and variants of an export
#'
#' @param obj A `ScIGMA_object` (R6) or a `MultiAssayExperiment`, after COMPASS.
#' @param cells Barcodes of the columns.
#' @param variants Identifiers of the variants of the rows, as in the assay of
#'   genotypes (the variants that COMPASS was not given are 0).
#' @param row_names Names to give to the rows (default: `variants`).
#' @return An integer matrix coded as in `genotype_origin_levels`; a cell that
#'   COMPASS did not see is 0 ("not inferred").
#' @noRd
genotype_origin_export_matrix <- function(obj, cells, variants, row_names = variants) {
    origin <- get_genotype_origin(obj, variants = variants)
    aligned <- matrix(
        genotype_origin_levels[["not inferred"]],
        nrow = length(variants),
        ncol = length(cells),
        dimnames = list(row_names, cells)
    )
    common <- intersect(cells, colnames(origin))
    aligned[, common] <- origin[, common, drop = FALSE]
    aligned
}

#' Native support of each clone, for the CSV tables
#'
#' @param obj A `ScIGMA_object` (R6), after COMPASS.
#' @param clones Named factor of clones by barcode (default: `obj$dna.clones`).
#' @return The data frame of `summarise_genotype_origin(by = "clone")`.
#' @noRd
clone_native_support_table <- function(obj, clones = NULL) {
    summarise_genotype_origin(obj, by = "clone", clones = clones)
}

#' What the codes and words of the origin mean
#'
#' @return A named character vector, by origin ("native", "imputed", ...), with
#'   the definition of each.
#' @noRd
genotype_origin_definitions <- function() {
    c(
        "not inferred" = "the variant was not given to COMPASS: no genotype was inferred",
        native = "a usable native call that COMPASS confirms",
        imputed = paste(
            "no usable native call (missing, removed by the ScIGMA quality filters or flagged",
            "by the Tapestri FILTER_MASK); COMPASS had seen the read counts"
        ),
        contradicted = "a usable native call that COMPASS changes"
    )
}

#' The origin of the genotypes, for the run information of an export
#'
#' @param obj A `ScIGMA_object` (R6).
#' @return A list (`codes`, `definitions`, `overall`: the totals) or `NULL` without
#'   COMPASS results.
#' @noRd
genotype_origin_info <- function(obj) {
    if (!has_compass(obj)) {
        return(NULL)
    }
    list(
        codes = genotype_origin_levels,
        definitions = genotype_origin_definitions(),
        overall = summarise_genotype_origin(obj, by = "overall")
    )
}

#' The origin of the genotypes, as the lines of `run_info.txt`
#'
#' @param info Output of `genotype_origin_info()`.
#' @return A character vector, or `NULL` when `info` is `NULL`.
#' @noRd
genotype_origin_run_info_lines <- function(info) {
    if (is.null(info)) {
        return(NULL)
    }
    overall <- info$overall
    definitions <- info$definitions
    c(
        "Genotype origin (COMPASS genotypes):",
        paste0(
            "  COMPASS replaces every native call: each cell gets the genotype of its node of the",
            " tree at each variant it was given."
        ),
        paste0(
            "  Codes: ",
            paste0(info$codes, " = ", names(info$codes), collapse = ", "),
            "."
        ),
        paste0("  ", names(definitions), ": ", definitions, "."),
        paste0(
            "  Native calls and COMPASS use the same reads: a contradicted call is a correction",
            " made by the tree, not an independent confirmation."
        ),
        sprintf(
            "  Inferred calls: %d (native %.1f%%, imputed %.1f%%, contradicted %.1f%%).",
            overall$N_Calls,
            overall$Pct_Native,
            overall$Pct_Imputed,
            overall$Pct_Contradicted
        )
    )
}
