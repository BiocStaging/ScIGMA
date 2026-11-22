# The tables of the "Genotype provenance" card of the DNA tab, and their CSV.

#' Label of each variant for the tables
#'
#' @param obj A `ScIGMA_object` (R6).
#' @param variant_ids Variant ids (the row names of the `dna_variants` assays).
#' @return Character vector: the label of the selected variant (protein change /
#'   cDNA change) when there is one, otherwise the id.
#' @noRd
provenance_variant_labels <- function(obj, variant_ids) {
    selected <- obj$variants.filtered
    labels <- variant_ids
    if (!is.null(selected) && "label" %in% colnames(selected)) {
        known <- match(variant_ids, rownames(selected))
        found <- !is.na(known) & !is.na(selected$label[known])
        labels[found] <- as.character(selected$label[known][found])
    }
    labels
}

#' Where the genotypes come from, as tables
#'
#' @param obj A `ScIGMA_object` (R6) after COMPASS.
#' @return A list of data frames: `overall` (one row), `variant` (one row per
#'   variant given to COMPASS, with its label) and `clone` (one row per clone,
#'   `NULL` when the object has no clones). The columns are those of
#'   `summarise_genotype_origin()`.
#' @noRd
genotype_provenance_tables <- function(obj) {
    by_variant <- summarise_genotype_origin(obj, by = "variant")
    by_variant <- cbind(
        Variant = provenance_variant_labels(obj, by_variant$Variant_ID),
        by_variant
    )
    list(
        overall = summarise_genotype_origin(obj),
        variant = by_variant,
        clone = if (is.null(obj$dna.clones)) NULL else summarise_genotype_origin(obj, by = "clone")
    )
}

#' A table of counts and percentages for the screen
#'
#' "Native" and the next two columns read "count (percentage)".
#'
#' @param table A data frame of `summarise_genotype_origin()`.
#' @return A data frame of text, one row per row of `table`.
#' @noRd
provenance_display_table <- function(table) {
    pair <- function(n, pct) ifelse(is.na(pct), as.character(n), sprintf("%d (%.0f%%)", n, pct))
    shown <- table[, setdiff(colnames(table), c(
        "N_Calls", "N_Native", "N_Imputed", "N_Contradicted",
        "Pct_Native", "Pct_Imputed", "Pct_Contradicted", "Variant_ID", "Pct_Cells_Fully_Native"
    )), drop = FALSE]
    shown$Calls <- table$N_Calls
    shown$Native <- pair(table$N_Native, table$Pct_Native)
    shown$Imputed <- pair(table$N_Imputed, table$Pct_Imputed)
    shown$Contradicted <- pair(table$N_Contradicted, table$Pct_Contradicted)
    if ("Pct_Cells_Fully_Native" %in% colnames(table)) {
        shown$Cells_Fully_Native <- sprintf("%.0f%%", table$Pct_Cells_Fully_Native)
    }
    shown
}

#' The three tables in one CSV, with a column that names the table
#'
#' @param tables Output of `genotype_provenance_tables()`.
#' @return A data frame with the columns `Table`, `Level` (the variant label or
#'   the clone), the counts and the percentages.
#' @noRd
provenance_csv_table <- function(tables) {
    counts <- c(
        "N_Calls", "N_Native", "N_Imputed", "N_Contradicted",
        "Pct_Native", "Pct_Imputed", "Pct_Contradicted"
    )
    block <- function(table, name, level) {
        if (is.null(table)) {
            return(NULL)
        }
        data.frame(Table = name, Level = level, table[, counts, drop = FALSE], row.names = NULL)
    }
    rbind(
        block(tables$overall, "overall", "all calls"),
        block(tables$variant, "variant", tables$variant$Variant),
        block(tables$clone, "clone", tables$clone$Clone)
    )
}
