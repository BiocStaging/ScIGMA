#' Variant pre-selection UI Function
#'
#' @description A shiny Module: an optional zone, before the filtering and the
#'   annotation, to restrict them to the variants to study (whitelist and/or
#'   interactive table).
#'
#' @param id Module id.
#'
#' @noRd
mod_variant_selection_ui <- function(id) {
    ns <- NS(id)
    bslib::accordion(
        id = ns("acc"),
        open = FALSE,
        bslib::accordion_panel(
            "Pre-select variants (optional)",
            shiny::p(
                "Restrict the filtering and the annotation to the variants you",
                "want to study. Leave the selection empty to use all variants.",
                "The coverage of the cells is then measured on the selected",
                "variants only, so the cells kept can differ from a run without",
                "selection."
            ),
            shiny::fluidRow(
                shiny::column(
                    5,
                    shiny::fileInput(
                        ns("whitelist_file"),
                        "Whitelist file (.txt, .csv, .tsv)",
                        accept = c(".txt", ".csv", ".tsv", ".tab")
                    )
                ),
                shiny::column(
                    7,
                    shiny::textAreaInput(
                        ns("whitelist_text"),
                        "... or paste entries",
                        rows = 3,
                        width = "100%",
                        placeholder = paste(
                            "chr13:28608200:A/G   (variant)",
                            "chr13:28608200       (position, all alleles)",
                            "chr13:28608000-28608500   (region)",
                            "NPM1, FLT3           (gene symbols)",
                            sep = "\n"
                        )
                    ),
                    shiny::actionButton(
                        ns("add_whitelist"),
                        "Add to selection",
                        class = "btn-sm btn-primary"
                    )
                )
            ),
            shiny::uiOutput(ns("whitelist_report")),
            DT::DTOutput(ns("table")),
            shiny::div(
                class = "d-flex flex-wrap gap-2 mt-2",
                shiny::actionButton(
                    ns("select_filtered"),
                    "Select all filtered rows",
                    class = "btn-sm btn-outline-primary"
                ),
                shiny::actionButton(
                    ns("clear_selection"),
                    "Clear selection",
                    class = "btn-sm btn-outline-secondary"
                ),
                shiny::actionButton(
                    ns("compute_prevalence"),
                    "Compute prevalence",
                    class = "btn-sm btn-outline-primary"
                ),
                shiny::downloadButton(
                    ns("download_selection"),
                    "Download selection",
                    class = "btn-sm btn-outline-secondary"
                )
            ),
            shiny::helpText(
                class = "small mb-0",
                "Compute prevalence adds, from the raw file (before any filter),",
                "the cells genotyped, the cells mutated (HET/HOM) and the % of",
                "genotyped cells mutated, for each variant."
            ),
            shiny::uiOutput(ns("summary")),
            shiny::uiOutput(ns("affected_warning")),
            shiny::checkboxInput(
                ns("keep_selected"),
                paste(
                    "Keep the selected variants regardless of the prevalence",
                    "thresholds (the quality filters of the genotypes still apply)"
                ),
                value = TRUE
            ),
            shiny::uiOutput(ns("keep_warning"))
        )
    )
}

#' Variant pre-selection Server Function
#'
#' @param id Module id.
#' @param ScIGMA_data A `ScIGMA_object`. The table is built from `mae_raw`, so
#'   that it does not change when the data are filtered.
#'
#' @return A list of reactives: `ids` (character vector of the selected
#'   variants, in the order of the raw table; empty when nothing is selected)
#'   and `keep_selected` (logical).
#' @noRd
mod_variant_selection_server <- function(id, ScIGMA_data) {
    moduleServer(id, function(input, output, session) {
        ns <- session$ns

        # The selection, the raw prevalence (once computed) and the last whitelist
        selected <- shiny::reactiveVal(character())
        prevalence <- shiny::reactiveVal(NULL)
        whitelist_report <- shiny::reactiveVal(NULL)

        variant_table <- shiny::reactive({
            watch("dataLoaded")
            shiny::req(ScIGMA_data$mae_raw)
            variant_selection_table(ScIGMA_data$mae_raw)
        })
        display_table <- shiny::reactive(
            variant_selection_display_table(variant_table(), prevalence())
        )

        proxy <- DT::dataTableProxy("table", session = session)
        rows_of <- function(ids) match(ids, display_table()$variant_id)
        # Selected identifiers, in the order of the table
        in_table_order <- function(ids) {
            all_ids <- variant_table()$variant_id
            all_ids[all_ids %in% ids]
        }
        set_selection <- function(ids) {
            ids <- in_table_order(ids)
            selected(ids)
            DT::selectRows(proxy, rows_of(ids))
        }

        # A new file: nothing is selected yet
        shiny::observeEvent(
            watch("dataLoaded"),
            {
                selected(character())
                prevalence(NULL)
                whitelist_report(NULL)
            },
            ignoreInit = TRUE,
            priority = 10
        )

        # Clicks in the table
        shiny::observeEvent(
            input$table_rows_selected,
            selected(display_table()$variant_id[input$table_rows_selected]),
            ignoreNULL = FALSE,
            ignoreInit = TRUE
        )

        output$table <- DT::renderDT(
            {
                display <- display_table()
                DT::datatable(
                    display,
                    rownames = FALSE,
                    filter = "top",
                    selection = list(
                        mode = "multiple",
                        selected = shiny::isolate(rows_of(selected()))
                    ),
                    colnames = gsub("_", " ", names(display), fixed = TRUE),
                    options = list(
                        pageLength = 10,
                        lengthMenu = c(10, 25, 50, 100),
                        deferRender = TRUE,
                        scrollX = TRUE
                    )
                )
            },
            server = TRUE
        )

        # Whitelist: a file or pasted entries
        add_whitelist <- function(lines) {
            result <- parse_variant_whitelist(lines, variant_table())
            whitelist_report(result)
            if (length(result$ids) > 0L) {
                set_selection(union(selected(), result$ids))
            }
        }
        shiny::observeEvent(input$whitelist_file, {
            lines <- tryCatch(
                read_variant_whitelist(input$whitelist_file$datapath),
                error = function(e) {
                    shiny::showNotification(
                        paste("Cannot read the whitelist:", conditionMessage(e)),
                        type = "error"
                    )
                    NULL
                }
            )
            shiny::req(lines)
            add_whitelist(lines)
        })
        shiny::observeEvent(input$add_whitelist, {
            shiny::req(nzchar(trimws(input$whitelist_text)))
            add_whitelist(strsplit(input$whitelist_text, "\n", fixed = TRUE)[[1L]])
        })

        shiny::observeEvent(input$select_filtered, {
            filtered_rows <- input$table_rows_all
            shiny::req(length(filtered_rows) > 0L)
            set_selection(union(
                selected(),
                display_table()$variant_id[filtered_rows]
            ))
        })
        shiny::observeEvent(input$clear_selection, {
            selected(character())
            DT::selectRows(proxy, NULL)
        })

        shiny::observeEvent(input$compute_prevalence, {
            shiny::req(ScIGMA_data$mae_raw)
            waiter <- waiter::Waiter$new(
                html = waiter::spin_loaders(1, color = "black"),
                color = "rgba(255, 255, 255, 0.5)"
            )
            result <- scigma_run_step(
                waiter,
                "Computing the raw prevalence of the variants",
                compute_raw_variant_prevalence(ScIGMA_data$mae_raw)
            )
            shiny::req(!is.null(result))
            prevalence(result)
        })

        output$whitelist_report <- shiny::renderUI({
            result <- whitelist_report()
            shiny::req(result)
            unmatched <- result$unmatched
            shiny::div(
                class = if (length(unmatched) > 0L) {
                    "alert alert-warning py-2"
                } else {
                    "alert alert-success py-2"
                },
                sprintf(
                    "Whitelist: %d entries, %d variants matched (%s).",
                    result$n_tokens,
                    length(result$ids),
                    paste(
                        names(result$by_type),
                        result$by_type,
                        sep = ": ",
                        collapse = ", "
                    )
                ),
                if (length(unmatched) > 0L) {
                    shiny::tags$div(
                        sprintf("%d not found: ", length(unmatched)),
                        paste(
                            utils::head(unmatched, 10L),
                            collapse = ", "
                        ),
                        if (length(unmatched) > 10L) ", ..."
                    )
                }
            )
        })

        output$summary <- shiny::renderUI({
            shiny::req(nrow(variant_table()) > 0L)
            n_selected <- length(selected())
            shiny::div(
                class = "mt-2",
                shiny::strong(sprintf(
                    "%d of %d variants selected",
                    n_selected,
                    nrow(variant_table())
                )),
                if (n_selected == 0L) " (none: all variants will be used)"
            )
        })

        # Cells that carry the selected variants, in the raw file. The selection is
        # read again only once it has stopped changing (a click in the table, a
        # list pasted, "select all filtered rows"); until then nothing is shown,
        # so that a figure never belongs to an older selection.
        settled_selection <- shiny::debounce(
            shiny::reactive(selected()),
            400
        )
        affected_cells <- shiny::reactive({
            ids <- settled_selection()
            shiny::req(length(ids) > 0L, identical(ids, selected()))
            tryCatch(
                selected_variants_affected_cells(ScIGMA_data$mae_raw, ids),
                error = function(e) NULL
            )
        })
        output$affected_warning <- shiny::renderUI({
            result <- affected_cells()
            shiny::req(result)
            threshold <- getOption("ScIGMA.min_affected_cells_pct", 10)
            # Strictly below the threshold (compared without dividing)
            shiny::req(100 * result$n_affected < threshold * result$n_cells)
            shiny::div(
                class = "alert alert-warning py-2",
                sprintf(
                    paste(
                        "The selected variants are mutated (HET or HOM) in %s of",
                        "%s cells (%.1f %%) of the raw file, below %s %%. Few",
                        "cells will carry them: check the selection (the filters",
                        "have not been applied yet)."
                    ),
                    format(result$n_affected, big.mark = ","),
                    format(result$n_cells, big.mark = ","),
                    result$pct_affected,
                    format(threshold)
                )
            )
        })

        warning_threshold <- getOption("ScIGMA.keep_selected_warning", 200L)
        output$keep_warning <- shiny::renderUI({
            n_selected <- length(selected())
            shiny::req(isTRUE(input$keep_selected), n_selected > warning_threshold)
            shiny::div(
                class = "alert alert-warning py-2",
                sprintf(
                    paste(
                        "%d variants are selected and all of them will be kept",
                        "and annotated (Ensembl VEP), even those that are never",
                        "mutated. For a list of genes or regions, uncheck the",
                        "box above so that the prevalence thresholds apply."
                    ),
                    n_selected
                )
            )
        })

        output$download_selection <- shiny::downloadHandler(
            filename = function() {
                paste0(
                    "ScIGMA_variant_selection_",
                    format(Sys.time(), "%Y%m%d_%H%M%S"),
                    ".txt"
                )
            },
            content = function(file) {
                writeLines(selected(), file)
            }
        )

        list(
            ids = shiny::reactive(selected()),
            keep_selected = shiny::reactive(isTRUE(input$keep_selected))
        )
    })
}
