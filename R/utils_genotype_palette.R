# One palette and one set of labels for every figure that shows genotypes.
#
# The hue is the genotype; the lightness is the origin (native: the hue as it is,
# imputed: lighter, contradicted: darker). The base colours are colour-blind safe
# (Okabe-Ito blue, orange and reddish purple, and a mid grey for the genotypes that
# are missing). The distance between the keys, also under simulated protanopia,
# deuteranopia and tritanopia, is checked in tests/testthat/test-genotype_palette.R.

#' Labels of the genotypes, in the order of the legends
#'
#' @noRd
genotype_levels <- c("WT", "HET", "HOM", "Missing/ADO")

#' Labels of the origins of a genotype, in the order of the legends
#'
#' @noRd
genotype_origin_labels <- c("native", "imputed", "contradicted")

#' Genotype codes as labels
#'
#' @param code Genotype codes: 0 (WT), 1 (HET), 2 (HOM); anything else, 3 and `NA`
#'   included, is missing.
#' @return A factor with the levels of `genotype_levels`.
#' @noRd
recode_genotype <- function(code) {
    code <- suppressWarnings(as.integer(as.character(code)))
    label <- c("WT", "HET", "HOM")[match(code, 0:2)]
    label[is.na(label)] <- "Missing/ADO"
    factor(label, levels = genotype_levels)
}

#' Base colour of each genotype
#'
#' @return Named character vector (the names are `genotype_levels`).
#' @noRd
genotype_base_palette <- function() {
    c(WT = "#0072B2", HET = "#E69F00", HOM = "#CC79A7", "Missing/ADO" = "#7F7F7F")
}

#' Mix colours with another colour, in sRGB
#'
#' @param colours Colours.
#' @param with One colour.
#' @param amount Share of `with`, from 0 (the colours as they are) to 1 (`with`).
#' @return Hex colours.
#' @noRd
mix_colours <- function(colours, with, amount) {
    mixed <- grDevices::col2rgb(colours) * (1 - amount) + as.numeric(grDevices::col2rgb(with)) * amount
    mixed <- floor(mixed + 0.5) # half up: rgb() would truncate 127.5 to 127
    grDevices::rgb(mixed[1L, ], mixed[2L, ], mixed[3L, ], maxColorValue = 255)
}

#' Colours of the genotype x origin keys
#'
#' @param base Base colour of each genotype (see `genotype_base_palette()`).
#' @param tint Share of white mixed into the colour of an imputed genotype.
#' @param shade Share of black mixed into the colour of a contradicted genotype.
#' @return Named character vector: the genotypes alone ("WT", "HET", "HOM",
#'   "Missing/ADO", with their base colours, for figures that do not show the
#'   origin) and the keys "WT | native", "WT | imputed", "WT | contradicted", "HET
#'   | native"... for those that do.
#' @noRd
genotype_origin_palette <- function(base = genotype_base_palette(), tint = 0.5, shade = 0.45) {
    genotypes <- c("WT", "HET", "HOM")
    by_origin <- unlist(lapply(genotypes, function(genotype) {
        stats::setNames(
            c(
                base[[genotype]],
                mix_colours(base[[genotype]], "white", tint),
                mix_colours(base[[genotype]], "black", shade)
            ),
            paste(genotype, genotype_origin_labels, sep = " | ")
        )
    }))
    c(base[genotype_levels], by_origin)
}

#' Order of the keys of a figure, as the legend lists them
#'
#' @param show_origin Whether the figure shows the origin.
#' @return Character vector of keys of `genotype_origin_palette()`.
#' @noRd
genotype_key_levels <- function(show_origin) {
    if (!isTRUE(show_origin)) {
        return(genotype_levels)
    }
    c(
        paste(rep(c("WT", "HET", "HOM"), each = 3L), genotype_origin_labels, sep = " | "),
        "Missing/ADO"
    )
}

#' Key of each genotype x origin
#'
#' @param genotype Genotype labels (see `recode_genotype()`).
#' @param origin Origin labels ("native", "imputed", "contradicted", anything else
#'   when there is none), or `NULL` for a figure that does not show the origin.
#' @return A factor with the levels of `genotype_key_levels()`. A missing
#'   genotype is "Missing/ADO" whatever its origin; a genotype whose origin is
#'   not one of the three is `NA`.
#' @noRd
genotype_origin_key <- function(genotype, origin = NULL) {
    genotype <- as.character(genotype)
    if (is.null(origin)) {
        return(factor(genotype, levels = genotype_key_levels(FALSE)))
    }
    origin <- as.character(origin)
    key <- paste(genotype, origin, sep = " | ")
    key[is.na(genotype) | genotype == "Missing/ADO"] <- "Missing/ADO"
    factor(key, levels = genotype_key_levels(TRUE))
}

#' Caption that says where the genotypes of a figure come from
#'
#' @param obj A `ScIGMA_object` (R6).
#' @param use_compass Whether the figure shows the COMPASS genotypes.
#' @param cells Barcodes shown (`NULL` for all).
#' @param variants Variants shown (`NULL` for those given to COMPASS).
#' @return A character string.
#' @noRd
genotype_source_caption <- function(obj, use_compass = TRUE, cells = NULL, variants = NULL) {
    if (!isTRUE(use_compass) || !has_compass(obj)) {
        return("Genotypes: native calls (no imputation)")
    }
    origin <- get_genotype_origin(obj, variants = variants, cells = cells)
    calls <- sum(origin != genotype_origin_levels[["not inferred"]])
    if (calls == 0L) {
        return("Genotypes: COMPASS (no inferred call)")
    }
    share <- function(label) {
        round(100 * sum(origin == genotype_origin_levels[[label]]) / calls)
    }
    n_variants <- sum(rowSums(origin != genotype_origin_levels[["not inferred"]]) > 0L)
    sprintf(
        "Genotypes: COMPASS (native %d%%, imputed %d%%, contradicted %d%% of %d calls; %d variant%s)",
        share("native"),
        share("imputed"),
        share("contradicted"),
        calls,
        n_variants,
        if (n_variants == 1L) "" else "s"
    )
}

#' Black or white, whichever reads better on a fill colour
#'
#' @param fill Hex colour(s).
#' @return "white" for a dark fill, "black" for a light one.
#' @noRd
text_colour_for <- function(fill) {
    rgb <- grDevices::col2rgb(fill)
    luminance <- 0.299 * rgb[1L, ] + 0.587 * rgb[2L, ] + 0.114 * rgb[3L, ]
    ifelse(luminance < 140, "white", "black")
}

#' Theme of the caption that gives the source of the genotypes
#'
#' Left-aligned under the whole plot: the caption is long and would otherwise
#' run off the left edge.
#'
#' @return A ggplot2 theme.
#' @noRd
figure_caption_theme <- function() {
    ggplot2::theme(
        plot.caption = ggplot2::element_text(hjust = 0, size = 10, face = "plain"),
        plot.caption.position = "plot"
    )
}
