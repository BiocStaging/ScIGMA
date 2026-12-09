# Pieces of the genotype heatmap that show where each genotype comes from.

#' Percentage of native calls per row of a matrix of origins
#'
#' @param origin Integer matrix of origins (cells x variants, or variants x
#'   cells with `margin = 2`), coded as in `genotype_origin_levels`.
#' @param margin 1 for one value per row, 2 for one value per column.
#' @return Numeric vector: native calls over the calls that COMPASS inferred;
#'   `NA` when there is none.
#' @noRd
origin_pct_native <- function(origin, margin = 1L) {
    count <- if (margin == 1L) rowSums else colSums
    calls <- count(origin > genotype_origin_levels[["not inferred"]])
    native <- count(origin == genotype_origin_levels[["native"]])
    ifelse(calls > 0L, 100 * native / calls, NA_real_)
}

#' What the genotype heatmap draws
#'
#' @description
#' Without `origin` the cells are the genotypes alone (WT, HET, HOM). With it
#' they are the genotype x origin keys of `genotype_origin_palette()` ("HET |
#' imputed"...), so that the hue is the genotype and the lightness the origin.
#' A cell with no genotype (`NA`) stays `NA` (drawn black).
#'
#' @param gt Matrix of genotype codes (0, 1, 2; `NA` for missing), cells x variants.
#' @param origin Matrix of origins with the dimensions of `gt`, or `NULL`.
#' @param title Title of the legend.
#' @return A list: `matrix` (character, to draw), `col` (named colours) and
#'   `legend` (the `heatmap_legend_param` of the heatmap).
#' @noRd
heatmap_genotype_encoding <- function(gt, origin = NULL, title = "Genotype") {
    palette <- genotype_origin_palette()
    genotype <- recode_genotype(gt)
    if (is.null(origin)) {
        keys <- as.character(genotype)
        levels_drawn <- c("WT", "HET", "HOM")
        legend <- list(
            title = title,
            at = levels_drawn,
            labels = levels_drawn,
            grid_height = grid::unit(6, "mm")
        )
    } else {
        origin_label <- names(genotype_origin_levels)[match(origin, genotype_origin_levels)]
        keys <- as.character(genotype_origin_key(genotype, origin_label))
        levels_drawn <- setdiff(genotype_key_levels(TRUE), "Missing/ADO")
        legend <- list(
            title = title,
            at = levels_drawn,
            labels = sub(" | ", " ", levels_drawn, fixed = TRUE),
            ncol = 3L,
            by_row = FALSE,
            grid_height = grid::unit(5, "mm")
        )
    }
    keys[is.na(gt)] <- NA_character_
    keys[!keys %in% levels_drawn] <- NA_character_
    drawn <- matrix(keys, nrow = nrow(gt), dimnames = dimnames(gt))
    list(matrix = drawn, col = palette[levels_drawn], legend = legend)
}

#' Text that gives the share of native calls of a block of origins
#'
#' @param block Integer matrix of origins, coded as in `genotype_origin_levels`.
#' @return "82% native", or `""` when COMPASS inferred no call in the block.
#' @noRd
native_share_label <- function(block) {
    calls <- sum(block > genotype_origin_levels[["not inferred"]])
    if (calls == 0L) {
        return("")
    }
    # round() first: sprintf() leaves exact halves to the C library, and
    # 5 of 8 (62.5) gave "63%" on Windows arm64 and "62%" elsewhere
    sprintf("%.0f%% native", round(100 * sum(block == genotype_origin_levels[["native"]]) / calls))
}

#' Share of native calls of each clone, as the text shown at the right of the heatmap
#'
#' @param origin Matrix of the origins displayed (cells x variants, in the order
#'   of the heatmap).
#' @param split Factor that gives the clone of each row of `origin`.
#' @return A named character vector, one text per clone shown (the levels of
#'   `split` that occur), in the order of the levels.
#' @noRd
heatmap_clone_native_labels <- function(origin, split) {
    shown <- levels(droplevels(split))
    stats::setNames(
        vapply(
            shown,
            function(level) native_share_label(origin[split == level, , drop = FALSE]),
            character(1L)
        ),
        shown
    )
}

#' Share of native calls of each variant, as the text shown above its column
#'
#' @inheritParams heatmap_clone_native_labels
#' @param split Vector that gives the variant (the slice) of each column of
#'   `origin`.
#' @return A named character vector, one text per slice, in the order of
#'   appearance of the slices.
#' @noRd
heatmap_variant_native_labels <- function(origin, split) {
    shown <- unique(as.character(split))
    stats::setNames(
        vapply(
            shown,
            function(level) native_share_label(origin[, as.character(split) == level, drop = FALSE]),
            character(1L)
        ),
        shown
    )
}

#' Annotation at the right of the heatmap that gives the share of native calls of each clone
#'
#' @param labels Texts of the clones, in the order of the row slices (see
#'   `heatmap_clone_native_labels()`).
#' @return A ComplexHeatmap row annotation: one text per slice, no bar.
#' @noRd
heatmap_clone_native_annotation <- function(labels) {
    ComplexHeatmap::rowAnnotation(
        native = ComplexHeatmap::anno_block(
            labels = unname(labels),
            labels_gp = grid::gpar(fontsize = 9),
            labels_rot = 0,
            gp = grid::gpar(fill = NA, col = NA),
            width = grid::unit(2.2, "cm")
        ),
        show_annotation_name = FALSE
    )
}
