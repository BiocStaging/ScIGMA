#' Protein heatmap UI Function
#'
#' @description A shiny Module: the z-score heatmap of the protein abundance per
#'   DNA clone (see [generate_protein_heatmap()]), shown next to the ridge plot.
#'
#' @param id Module id.
#' @param current Named list of the values that the controls had before the
#'   interface was rebuilt (names: `mode`, `cluster_proteins`, `cluster_within`,
#'   `cluster_clones`, `unassigned`, `show_origin`, `min_native_pct`, `clip`,
#'   `max_cells`); missing entries get the defaults.
#' @param compass Whether COMPASS has run: the minimum share of native genotype
#'   calls per cell is only offered then.
#'
#' @noRd
mod_protein_heatmap_ui <- function(id, current = list(), compass = FALSE) {
    ns <- shiny::NS(id)
    value <- function(name, default) {
        if (is.null(current[[name]])) default else current[[name]]
    }
    shiny::tagList(
        shiny::uiOutput(ns("message")),
        shiny::fluidRow(
            shiny::column(
                3,
                shiny::radioButtons(
                    ns("mode"),
                    "Display",
                    choices = c(
                        "One column per cell, grouped by clone" = "cells",
                        "One column per clone (mean z-score)" = "clones"
                    ),
                    selected = value("mode", "cells")
                ),
                shiny::checkboxInput(
                    ns("cluster_proteins"),
                    "Cluster the proteins",
                    value = value("cluster_proteins", TRUE)
                ),
                shiny::conditionalPanel(
                    condition = sprintf("input['%s'] == 'cells'", ns("mode")),
                    shiny::checkboxInput(
                        ns("cluster_within"),
                        "Cluster the cells within each clone",
                        value = value("cluster_within", TRUE)
                    ),
                    shiny::numericInput(
                        ns("max_cells"),
                        "Maximum cells shown per clone",
                        value = value("max_cells", 2000),
                        min = 1,
                        step = 100
                    )
                ),
                shiny::conditionalPanel(
                    condition = sprintf("input['%s'] == 'clones'", ns("mode")),
                    shiny::checkboxInput(
                        ns("cluster_clones"),
                        "Cluster the clones (3 or more)",
                        value = value("cluster_clones", TRUE)
                    )
                ),
                shiny::checkboxInput(
                    ns("unassigned"),
                    "Show the unassigned cells",
                    value = value("unassigned", FALSE)
                ),
                shiny::checkboxInput(
                    ns("show_origin"),
                    "Show the native share of each clone and cell",
                    value = value("show_origin", TRUE)
                ),
                if (isTRUE(compass)) {
                    native_support_controls(
                        ns,
                        "min_native_pct",
                        value = value("min_native_pct", 0),
                        help = "Cells below the minimum are left out. 0 keeps every cell."
                    )
                },
                shiny::numericInput(
                    ns("clip"),
                    "Bound the z-score at \u00b1",
                    value = value("clip", 3),
                    min = 0.5,
                    max = 10,
                    step = 0.5
                ),
                shiny::downloadButton(
                    ns("download"),
                    "Download PDF",
                    class = "btn-sm"
                )
            ),
            shiny::column(
                9,
                shiny::plotOutput(ns("plot"), height = "auto")
            )
        )
    )
}

#' Height of the heatmap, in pixels
#'
#' One row per protein, plus room for the titles, the annotations and, in
#' the pseudo-bulk mode, the bar of the numbers of cells.
#'
#' @param n_proteins Number of proteins (rows).
#' @param mode `"cells"` or `"clones"`.
#' @noRd
protein_heatmap_height <- function(n_proteins, mode) {
    max(420L, as.integer(16L * n_proteins + 230L + if (mode == "clones") 100L else 0L))
}

#' Protein heatmap Server Functions
#'
#' @param id Module id.
#' @param ScIGMA_data A `ScIGMA_object` (R6).
#'
#' @noRd
mod_protein_heatmap_server <- function(id, ScIGMA_data) {
    shiny::moduleServer(id, function(input, output, session) {
        or_default <- function(value, default) {
            if (is.null(value) || length(value) != 1L || is.na(value)) default else value
        }
        # The numbers are typed: wait for the end of the typing
        clip <- shiny::debounce(shiny::reactive(input$clip), 500)
        max_cells <- shiny::debounce(shiny::reactive(input$max_cells), 500)

        # What the heatmap depends on is not reactive (an R6 object); these flags
        # say that it changed
        data_changed <- function() {
            gargoyle::watch("protein_normalized")
            gargoyle::watch("dnaVariant_filtered")
            gargoyle::watch("dnaVariant_selected")
            gargoyle::watch("dna_clones_renamed")
            gargoyle::watch("compass_completed")
        }
        mode <- shiny::reactive(or_default(input$mode, "cells"))

        output$message <- shiny::renderUI({
            data_changed()
            if (is.null(ScIGMA_data$dna.clones)) {
                shiny::div(
                    class = "alert alert-info",
                    "There are no variant clusters yet: filter the variants and",
                    "apply the clustering in the DNA tab, then come back."
                )
            } else {
                source <- if (is.null(S4Vectors::metadata(ScIGMA_data$mae)$compass)) {
                    "clusters of the selected variants"
                } else {
                    "COMPASS clones"
                }
                shiny::p(
                    class = "text-muted small",
                    sprintf("Clones: %s. Z-scores are computed over all cells.", source)
                )
            }
        })

        heatmap_object <- shiny::reactive({
            data_changed()
            shiny::req(ScIGMA_data$dna.clones)
            bound <- or_default(clip(), 3)
            per_clone <- or_default(max_cells(), 2000)
            shiny::validate(
                shiny::need(bound > 0, "The z-score bound must be positive."),
                shiny::need(per_clone >= 1, "At least one cell per clone must be shown.")
            )
            tryCatch(
                generate_protein_heatmap(
                    ScIGMA_data,
                    mode = mode(),
                    cluster_proteins = isTRUE(or_default(input$cluster_proteins, TRUE)),
                    cluster_within_clones = isTRUE(or_default(input$cluster_within, TRUE)),
                    cluster_clones = isTRUE(or_default(input$cluster_clones, TRUE)),
                    include_unassigned = isTRUE(or_default(input$unassigned, FALSE)),
                    show_origin = !isFALSE(input$show_origin),
                    min_native_pct = native_pct_value(input$min_native_pct),
                    max_cells_per_clone = per_clone,
                    clip = bound
                ),
                error = function(e) e
            )
        })
        draw_heatmap <- function() {
            heatmap <- heatmap_object()
            if (inherits(heatmap, "error")) {
                shiny::validate(conditionMessage(heatmap))
            }
            ComplexHeatmap::draw(heatmap, merge_legends = TRUE)
        }
        plot_height <- function() {
            n_proteins <- nrow(ScIGMA_data$mae[["proteins"]])
            protein_heatmap_height(if (is.null(n_proteins)) 20L else n_proteins, mode())
        }

        output$plot <- shiny::renderPlot(
            draw_heatmap(),
            height = plot_height
        )

        output$download <- shiny::downloadHandler(
            filename = function() {
                sprintf("protein_heatmap_%s_%s.pdf", mode(), format(Sys.Date(), "%Y%m%d"))
            },
            content = function(file) {
                grDevices::pdf(file, width = 11, height = plot_height() / 72 + 0.5)
                on.exit(grDevices::dev.off(), add = TRUE)
                draw_heatmap()
            }
        )
    })
}
