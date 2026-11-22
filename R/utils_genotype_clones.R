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
