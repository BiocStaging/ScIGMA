# Controls and helpers for the threshold of native support (the share of native
# genotype calls that a cell needs to keep its COMPASS clone).

#' The threshold typed or slid by the user, as a number between 0 and 100
#'
#' @param x Value of an input (`NULL` while the interface is rebuilt).
#' @return A single number; 0 (no restriction) for anything that is not one.
#' @noRd
native_pct_value <- function(x) {
    x <- muffle_conditions(as.numeric(x), warnings = coercion_warnings())
    if (length(x) != 1L || is.na(x) || x < 0) {
        return(0)
    }
    min(x, 100)
}

#' What a UMAP does with the cells below the threshold
#'
#' @param x Value of an input.
#' @return `"grey"` or `"remove"`; `"grey"` for anything else.
#' @noRd
native_mode_value <- function(x) {
    if (identical(x, "remove")) "remove" else "grey"
}

#' Controls of the threshold of native support
#'
#' Only offered once COMPASS has run: before, every genotype is native.
#'
#' @param ns Namespace function of the module.
#' @param obj A `ScIGMA_object` (R6).
#' @param slider_id,mode_id Ids of the slider and of the choice between greying
#'   and leaving out the cells (`NULL`: no choice, the cells are left out).
#' @param value,mode Values that the controls had before the interface was rebuilt.
#' @param help Text under the controls, or `NULL`.
#' @return A tag list, or `NULL` without COMPASS results.
#' @noRd
native_support_ui <- function(ns, obj, slider_id, mode_id = NULL, value = NULL, mode = NULL, help = NULL) {
    if (!has_compass(obj)) {
        return(NULL)
    }
    native_support_controls(ns, slider_id, mode_id, value, mode, help)
}

#' The controls themselves (see `native_support_ui()`)
#'
#' @inheritParams native_support_ui
#' @return A tag list.
#' @noRd
native_support_controls <- function(ns, slider_id, mode_id = NULL, value = NULL, mode = NULL, help = NULL) {
    shiny::tagList(
        shiny::sliderInput(
            ns(slider_id),
            "Minimum share of native genotype calls per cell (%)",
            min = 0,
            max = 100,
            value = native_pct_value(value),
            step = 5,
            post = "%"
        ),
        if (!is.null(mode_id)) {
            shiny::radioButtons(
                ns(mode_id),
                "Cells below the minimum",
                choices = c("Grey them out" = "grey", "Leave them out" = "remove"),
                selected = native_mode_value(mode),
                inline = TRUE
            )
        },
        if (!is.null(help)) shiny::p(class = "text-muted small", help)
    )
}

#' Colours of the clones, their labels and the cells that a figure greys out
#'
#' @param colors Named vector of colours, by clone (`NULL` for the default ones).
#' @param labels Named vector of labels (see `clone_support_labels()`).
#' @param shown Labels that the figure shows.
#' @param grey_label Label of the cells below the threshold, or `NULL` when none
#'   is greyed.
#' @return A named vector of colours, or `NULL` when the figure keeps its default
#'   colours.
#' @noRd
clone_colour_values <- function(colors, labels, shown, grey_label = NULL) {
    if (is.null(colors) && is.null(grey_label)) {
        return(NULL)
    }
    base <- if (is.null(colors)) {
        others <- setdiff(shown, c(grey_label, "Missing"))
        stats::setNames(scales::hue_pal()(length(others)), others)
    } else {
        relabel_clone_colors(colors, labels)
    }
    c(
        base,
        if (!"Missing" %in% names(base)) c("Missing" = "#e0e0e0"),
        if (!is.null(grey_label)) stats::setNames(below_native_colour, grey_label)
    )
}

#' Clones for the CNV analysis, restricted to the cells with native support
#'
#' The cells below the threshold are left out (they get no clone), and the number
#' of them is kept with the clones, for the figures to say it. Only the COMPASS
#' clones are restricted: the clones built from the native calls are native by
#' construction.
#'
#' @param obj A `ScIGMA_object` (R6).
#' @param clones Named factor of clones by barcode.
#' @param min_native_pct Smallest share of native calls of a cell that stays; 0
#'   leaves everything.
#' @param use_compass Whether `clones` are the COMPASS clones (`FALSE`: the
#'   clones built from the native calls, see `select_dna_clones()`).
#' @return The clones, with the attribute `native_filter` (list: `min_native_pct`,
#'   `n_below`) when cells were left out, and the attribute `compass_clones` set
#'   to `FALSE` for the clones built from the native calls (read by
#'   `cnv_clone_labels()`). Stops when no cell stays.
#' @noRd
cnv_active_clones <- function(obj, clones, min_native_pct = 0, use_compass = TRUE) {
    restriction <- restrict_clones_by_native_support(
        obj, clones, use_compass = use_compass, min_native_pct, "remove"
    )
    if (!is.null(native_support_message(restriction))) {
        stop(native_support_message(restriction), call. = FALSE)
    }
    kept <- restriction$kept
    if (!isTRUE(use_compass) && !is.null(kept)) {
        attr(kept, "compass_clones") <- FALSE
    }
    if (restriction$active) {
        attr(kept, "native_filter") <- list(
            min_native_pct = restriction$min_native_pct,
            n_below = length(restriction$below)
        )
    }
    kept
}

#' Sentence that says which cells the CNV analysis left out for their native support
#'
#' @param obj A `ScIGMA_object` (R6).
#' @return A character string, or `NULL` when none was left out.
#' @noRd
cnv_native_note <- function(obj) {
    filter <- attr(obj$cnv.active.clones, "native_filter")
    if (is.null(filter)) {
        return(NULL)
    }
    sprintf(
        "Cells below %s%% native genotype calls: left out (n = %d)",
        format(filter$min_native_pct, trim = TRUE),
        filter$n_below
    )
}
