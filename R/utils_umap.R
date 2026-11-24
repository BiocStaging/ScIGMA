# Size of the points of the UMAPs.
#
# The points of every UMAP of the application (protein, markers, gates, clusters,
# DNA clones and genotypes) are 40% smaller than they were up to 0.99.9: the cells
# of a dataset of a thousand cells or more overlapped. The sizes below are the
# former ones; `umap_point_size()` applies the factor, in the units of ggplot2
# (`size` of `geom_point()`: 1.5, 1.2) and of plotly (`marker$size`: 5).

#' Factor applied to the former size of the points of the UMAPs
#'
#' @noRd
umap_point_scale <- 0.6

#' Size of the points of a UMAP
#'
#' @param base Size that the figure had before the points were reduced (1.5 or 1.2
#'   for ggplot2, 5 for plotly).
#' @return The size to give to the points.
#' @noRd
umap_point_size <- function(base) {
    base * umap_point_scale
}
