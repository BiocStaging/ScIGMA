# Which clones a figure uses.

#' The clones of a figure
#'
#' After COMPASS `dna.clones` holds the COMPASS clones, which come from the
#' imputed genotypes; `dna.clones_pre_compass` holds the clones that were built
#' before it, from the cells whose native calls are all there. A figure that
#' shows the native genotypes uses the latter. Without COMPASS results both are
#' the same clones.
#'
#' @param obj A `ScIGMA_object` (R6).
#' @param use_compass Whether the figure shows the COMPASS genotypes.
#' @return A named factor of clones by barcode, or `NULL` when there is none.
#' @noRd
select_dna_clones <- function(obj, use_compass = TRUE) {
    if (isTRUE(use_compass) && has_compass(obj)) {
        return(obj$dna.clones)
    }
    if (!is.null(obj$dna.clones_pre_compass)) {
        return(obj$dna.clones_pre_compass)
    }
    if (has_compass(obj)) {
        # Their pre-COMPASS clones are gone: dna.clones are the COMPASS ones
        return(NULL)
    }
    obj$dna.clones
}

# Label of the cells that a figure greys out for their low native support
below_native_level <- "Below native threshold"
# Their colour: a grey that stays apart from "Missing" (#e0e0e0)
below_native_colour <- "#b0b0b0"

#' Restrict the clones to the cells that rest on native genotype calls
#'
#' After COMPASS a cell can have a clone although most of its genotypes were
#' imputed. This leaves out, or greys out, the cells whose share of native
#' calls (see `native_supported_cells()`) is below a threshold. Only the
#' COMPASS clones are restricted: the clones built from the native calls are
#' native by construction.
#'
#' @param obj A `ScIGMA_object` (R6).
#' @param clones Named factor of clones by barcode (see `select_dna_clones()`).
#' @param use_compass Whether the clones are the COMPASS clones.
#' @param min_native_pct Smallest share of native calls (0 to 100, boundary
#'   included) of a cell that keeps its clone; 0 or `NULL` restricts nothing.
#' @param below_threshold `"remove"` leaves the cells below the threshold out;
#'   `"grey"` gives them the level `below_native_level`.
#' @return A list: `clones` (the clones to draw: the cells below the threshold
#'   are absent, or at the level `below_native_level`), `kept` (the clones
#'   without those cells, for the sizes and shares of the clones), `below` (their
#'   barcodes), `min_native_pct`, `below_threshold` and `active` (whether the
#'   threshold restricted anything).
#' @noRd
restrict_clones_by_native_support <- function(
    obj,
    clones,
    use_compass = TRUE,
    min_native_pct = 0,
    below_threshold = c("remove", "grey")
) {
    below_threshold <- match.arg(below_threshold)
    result <- list(
        clones = clones,
        kept = clones,
        below = character(0),
        min_native_pct = 0,
        below_threshold = below_threshold,
        active = FALSE
    )
    min_native_pct <- muffle_conditions(as.numeric(min_native_pct), warnings = coercion_warnings())
    if (
        is.null(clones) ||
            length(min_native_pct) != 1L ||
            is.na(min_native_pct) ||
            min_native_pct <= 0 ||
            !isTRUE(use_compass) ||
            !has_compass(obj)
    ) {
        return(result)
    }
    assigned <- names(clones)[!is.na(clones)]
    below <- setdiff(assigned, native_supported_cells(obj, min_native_pct))
    kept <- droplevels(clones[setdiff(names(clones), below)])
    drawn <- kept
    if (identical(below_threshold, "grey") && length(below) > 0L) {
        values <- as.character(clones)
        values[names(clones) %in% below] <- below_native_level
        drawn <- stats::setNames(
            factor(values, levels = c(levels(kept), below_native_level)),
            names(clones)
        )
    }
    list(
        clones = drawn,
        kept = kept,
        below = below,
        min_native_pct = min_native_pct,
        below_threshold = below_threshold,
        active = TRUE
    )
}

#' Sentence that says which cells the threshold of native support left out
#'
#' @param restriction Output of `restrict_clones_by_native_support()`.
#' @return A character string, or `NULL` when nothing is restricted.
#' @noRd
native_threshold_note <- function(restriction) {
    if (!isTRUE(restriction$active)) {
        return(NULL)
    }
    sprintf(
        "Cells below %s%% native genotype calls: %s (n = %d)",
        format(restriction$min_native_pct, trim = TRUE),
        if (identical(restriction$below_threshold, "grey")) "greyed out" else "left out",
        length(restriction$below)
    )
}

#' Legend entry of the cells that a figure greys out
#'
#' @inheritParams native_threshold_note
#' @return A character string.
#' @noRd
native_threshold_label <- function(restriction) {
    sprintf(
        "Below %s%% native (n = %d)",
        format(restriction$min_native_pct, trim = TRUE),
        length(restriction$below)
    )
}

#' Message when the threshold of native support leaves no cell
#'
#' @inheritParams native_threshold_note
#' @return A character string, or `NULL` when a cell is left.
#' @noRd
native_support_message <- function(restriction) {
    if (isTRUE(restriction$active) && !any(!is.na(restriction$kept))) {
        return(sprintf(
            "No cell has at least %s%% native genotype calls: lower the threshold.",
            format(restriction$min_native_pct, trim = TRUE)
        ))
    }
    NULL
}
