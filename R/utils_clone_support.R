# How much of each clone rests on native genotypes.
#
# After COMPASS the clones come from the imputed genotypes (the clones of a cell
# are the distinct genotype signatures over the target variants). A figure that
# shows clones says, for each clone, the share of the genotype calls of its cells
# that are native, and, in a caption, where the clones come from.

#' Shares of each origin in a block of origins
#'
#' @param origin Integer matrix of origins (variants x cells), coded as in
#'   `genotype_origin_levels`.
#' @return A list: `calls` (the inferred calls), `native`, `imputed`
#'   (percentages of the calls, `NA` without calls) and `variants` (the variants
#'   with at least one inferred call).
#' @noRd
origin_shares <- function(origin) {
    calls <- sum(origin > genotype_origin_levels[["not inferred"]])
    share <- function(label) {
        if (calls == 0L) {
            return(NA_real_)
        }
        100 * sum(origin == genotype_origin_levels[[label]]) / calls
    }
    list(
        calls = calls,
        native = share("native"),
        imputed = share("imputed"),
        variants = sum(rowSums(origin > genotype_origin_levels[["not inferred"]]) > 0L)
    )
}

#' Labels of the clones with their share of native calls
#'
#' @param obj A `ScIGMA_object` (R6).
#' @param clones Named factor of the clones that the figure shows, by barcode;
#'   `NULL` for the COMPASS clones of the object.
#' @param use_compass Whether the figure shows the COMPASS clones.
#' @param show_origin Whether to give the support. `FALSE`, no COMPASS results or
#'   clones that are not those of COMPASS give the names of the clones.
#' @return A named character vector, one label per level of `clones`:
#'   "clone_01 (n = 482; 65% native)". The clones with no genotype call (such as
#'   "Missing") keep their name.
#' @noRd
clone_support_labels <- function(obj, clones = NULL, use_compass = TRUE, show_origin = TRUE) {
    if (is.null(clones)) {
        clones <- obj$dna.clones
    }
    clone_names <- if (is.factor(clones)) levels(clones) else sort(unique(as.character(clones)))
    labels <- stats::setNames(clone_names, clone_names)
    if (!isTRUE(show_origin) || !isTRUE(use_compass) || !has_compass(obj)) {
        return(labels)
    }
    support <- summarise_genotype_origin(obj, by = "clone", clones = clones)
    for (i in seq_len(nrow(support))) {
        if (support$Clone[i] %in% names(labels) && !is.na(support$Pct_Native[i])) {
            labels[[support$Clone[i]]] <- sprintf(
                "%s (n = %d; %.0f%% native)",
                support$Clone[i],
                support$N_Cells[i],
                round(support$Pct_Native[i])
            )
        }
    }
    labels
}

#' Caption that says where the clones of a figure come from
#'
#' @param obj A `ScIGMA_object` (R6).
#' @param use_compass Whether the figure shows the COMPASS clones.
#' @param cells Barcodes of the cells shown (`NULL` for all).
#' @return A character string.
#' @noRd
clone_source_caption <- function(obj, use_compass = TRUE, cells = NULL) {
    if (!isTRUE(use_compass) || !has_compass(obj)) {
        return("Clones: from the native calls of the cells whose genotypes are all there (no imputation)")
    }
    shares <- origin_shares(get_genotype_origin(obj, cells = cells))
    if (shares$calls == 0L) {
        return("Clones: COMPASS (no inferred call)")
    }
    sprintf(
        "Clones: COMPASS, from genotypes that are native %.0f%%, imputed %.0f%% (%d calls)",
        round(shares$native),
        round(shares$imputed),
        shares$calls
    )
}

#' Colours of the clones of an object, for any figure
#'
#' The palette of the object (`obj$dna_clone_colors`, one colour per clone, kept
#' when a clone is renamed) wins; a clone that it does not cover gets the colour of
#' the default clone palette, and the unassigned cells a grey. The figures of the
#' DNA clones (multi-omics, protein, CNV) take their colours from here or from the
#' palette of the object, so that a clone has the same colour in all of them.
#'
#' @param obj A `ScIGMA_object` (R6).
#' @param clone_levels Character vector of the clones shown.
#' @return A named character vector, one colour per clone.
#' @noRd
clone_colors_of <- function(obj, clone_levels) {
    clone_levels <- as.character(clone_levels)
    colors <- generate_clone_palette(clone_levels)[clone_levels]
    names(colors) <- clone_levels
    colors[clone_levels == "unassigned"] <- "#bdbdbd"
    known <- intersect(clone_levels, names(obj$dna_clone_colors))
    colors[known] <- obj$dna_clone_colors[known]
    colors
}

#' Rename the clones of a factor by their labels
#'
#' @param clones Factor (or character vector) of clones.
#' @param labels Named vector of labels (see `clone_support_labels()`).
#' @return A factor with the labels as levels, in the order of the clones.
#' @noRd
relabel_clones <- function(clones, labels) {
    clones <- if (is.factor(clones)) clones else factor(clones)
    levels(clones) <- unname(labels[levels(clones)])
    clones
}

#' Colours of the clones, named by their labels
#'
#' @param colors Named vector of colours, by clone.
#' @param labels Named vector of labels (see `clone_support_labels()`).
#' @return The colours named by the labels; the clones with no label keep their name.
#' @noRd
relabel_clone_colors <- function(colors, labels) {
    if (is.null(colors)) {
        return(NULL)
    }
    renamed <- ifelse(names(colors) %in% names(labels), labels[names(colors)], names(colors))
    stats::setNames(colors, unname(renamed))
}

#' Caption of a figure of clones
#'
#' Says where the clones come from (with `show_origin`) and which cells the
#' threshold of native support left out; the second line is given whether or
#' not the origin is shown, because it changes what the figure counts.
#'
#' @param obj A `ScIGMA_object` (R6).
#' @param use_compass Whether the figure shows the COMPASS clones.
#' @param cells Barcodes of the cells that the figure draws (`NULL` for all).
#' @param show_origin Whether to say where the clones come from.
#' @param restriction Output of `restrict_clones_by_native_support()`.
#' @return A character string (two lines at most), or `NULL`.
#' @noRd
clone_figure_caption <- function(obj, use_compass, cells, show_origin, restriction) {
    if (isTRUE(restriction$active)) {
        if (is.null(cells)) {
            cells <- colnames(compass_origin_matrix(obj))
        }
        cells <- setdiff(cells, restriction$below)
    }
    parts <- c(
        if (isTRUE(show_origin)) clone_source_caption(obj, use_compass, cells),
        native_threshold_note(restriction)
    )
    if (length(parts) == 0L) NULL else paste(parts, collapse = "\n")
}
