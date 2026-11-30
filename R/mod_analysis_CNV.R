#' analysis_right_CNV UI Function
#'
#' @description A shiny Module.
#'
#' @param id,input,output,session Internal parameters for {shiny}.
#'
#' @noRd
#'
#' @importFrom shiny NS tagList
mod_analysis_CNV_ui <- function(id) {
    ns <- NS(id)
    uiOutput(ns("cnv_processing"))
}

#' analysis_right_CNV Server Functions
#'
#' @noRd
mod_analysis_CNV_server <- function(id, ScIGMA_data) {
    moduleServer(id, function(input, output, session) {
        ns <- session$ns

        prev_plot_type <- shiny::reactiveVal("Heatmap")

        # Dynamic UI rendering
        output$cnv_processing <- renderUI({
            watch("dnaVariant_selected")
            watch("dataLoaded")
            watch("CNV_filtered")
            watch("compass_completed")

            if (is.null(ScIGMA_data$dna.clones)) {
                tagList(
                    br(),
                    fluidRow(
                        h4(
                            "Please select DNA variant first.",
                            class = "text-muted text-center"
                        )
                    )
                )
            } else {
                cnv_ready <- ScIGMA_data$is_cnv_filtered

                # Dynamic panel focus definition under 80 characters
                active_panel <- if (cnv_ready) {
                    "Plot Configuration"
                } else {
                    "Amplicon & Cell Filters"
                }

                tagList(
                    br(),
                    bslib::accordion(
                        id = ns("cnv_accordion_main"),
                        open = active_panel,

                        # PANEL 1: AMPLICON & CELL FILTERS
                        bslib::accordion_panel(
                            title = "Amplicon & Cell Filters",
                            icon = shiny::icon("filter"),
                            fluidRow(
                                column(
                                    width = 4,
                                    numericInput(
                                        inputId = ns("cnv_ampCompleteness"),
                                        label = "Amplicon completeness (%)",
                                        value = 50
                                    )
                                ),
                                column(
                                    width = 4,
                                    numericInput(
                                        inputId = ns("cnv_ampReadDepth"),
                                        label = "Minimum amplicon read depth",
                                        value = 10
                                    )
                                )
                            ),
                            br(),
                            fluidRow(
                                column(
                                    width = 6,
                                    shinyWidgets::materialSwitch(
                                        inputId = ns("cnv_use_compass_imputed"),
                                        label = "Use COMPASS imputed clones",
                                        value = FALSE,
                                        status = "primary"
                                    ),
                                    # Where the genotypes come from is known once COMPASS has run
                                    if (has_compass(ScIGMA_data)) {
                                        checkboxInput(
                                            ns("cnv_show_origin"),
                                            "Show the native share of the clone in the line plot title",
                                            TRUE
                                        )
                                    },
                                    native_support_ui(
                                        ns,
                                        ScIGMA_data,
                                        slider_id = "cnv_min_native_pct",
                                        value = shiny::isolate(input$cnv_min_native_pct),
                                        help = paste(
                                            "Applied with Apply Filters to the COMPASS imputed clones: the cells",
                                            "below the minimum are left out of the CNV analysis. 0 keeps every cell."
                                        )
                                    )
                                ),
                                column(
                                    width = 6,
                                    div(
                                        actionButton(
                                            inputId = ns("cnv_filter_button"),
                                            label = "Apply Filters",
                                            class = "btn-primary",
                                            icon = icon("play")
                                        ),
                                        align = "right"
                                    )
                                )
                            )
                        ),

                        # PANEL 2: PLOT CONFIGURATION
                        bslib::accordion_panel(
                            title = "Plot Configuration",
                            icon = shiny::icon("sliders"),
                            if (cnv_ready) {
                                tagList(
                                    uiOutput(ns("cnv_plot_parameters")),
                                    uiOutput(ns(
                                        "cnv_plot_additionalParameters"
                                    ))
                                )
                            } else {
                                fluidRow(
                                    h4(
                                        "Please filter amplicons first",
                                        class = "text-muted text-center",
                                        style = "margin-top: 20px;"
                                    )
                                )
                            }
                        ),

                        # PANEL 3: VISUALIZATION
                        bslib::accordion_panel(
                            title = "Visualization",
                            icon = shiny::icon("chart-area"),
                            if (cnv_ready) {
                                uiOutput(ns("dynamic_plot_container"))
                            } else {
                                fluidRow(
                                    h4(
                                        "Please filter amplicons first",
                                        class = "text-muted text-center",
                                        style = "margin-top: 20px;"
                                    )
                                )
                            }
                        )
                    )
                )
            }
        })

        # UI for plot parameters
        observeEvent(
            {
                watch("CNV_filtered")
            },
            {
                output$cnv_plot_parameters <- renderUI({
                    if (is.null(ScIGMA_data$cnv_dp_filtered)) {
                        return(NULL)
                    } else {
                        clones_to_use <- if (
                            !is.null(ScIGMA_data$cnv.active.clones)
                        ) {
                            ScIGMA_data$cnv.active.clones
                        } else {
                            ScIGMA_data$dna.clones
                        }
                        clone_choices <- levels(clones_to_use)[
                            levels(clones_to_use) != "small"
                        ]

                        cnv_id_table <- as.data.frame(SummarizedExperiment::rowData(ScIGMA_data$mae[[
                            "amplicons"
                        ]]))

                        tagList(
                            fluidRow(
                                column(
                                    4,
                                    pickerInput(
                                        inputId = ns("cnv_diploidClone"),
                                        label = "Diploid clone in DNA",
                                        choices = clone_choices,
                                        options = pickerOptions(
                                            container = "body"
                                        ),
                                        width = "100%"
                                    )
                                ),
                                column(
                                    4,
                                    pickerInput(
                                        inputId = ns("cnv_plotType"),
                                        label = "Plot Type",
                                        choices = c("Heatmap", "Lineplot"),
                                        options = pickerOptions(
                                            container = "body"
                                        ),
                                        width = "100%"
                                    )
                                ),
                                column(
                                    4,
                                    pickerInput(
                                        inputId = ns("cnv_xAxis"),
                                        label = "X-axis",
                                        choices = sort_genomic_chromosomes(
                                            cnv_id_table$chrom
                                        ),
                                        multiple = TRUE,
                                        options = pickerOptions(
                                            container = "body"
                                        ),
                                        width = "100%"
                                    )
                                )
                            )
                        )
                    }
                })

                session$onFlushed(
                    function() {
                        isolate(trigger("CNV_ui_cnv_plot_parameters_rendered"))
                    },
                    once = TRUE
                )
            }
        )

        # Render supplementary plot parameters
        observeEvent(
            {
                watch("CNV_ui_cnv_plot_parameters_rendered")
            },
            {
                message("Rendering cnv_plot_additionalParameters")
                output$cnv_plot_additionalParameters <- renderUI({
                    if (is.null(input$cnv_plotType)) {
                        return(NULL)
                    } else {
                        clones_to_use <- if (
                            !is.null(ScIGMA_data$cnv.active.clones)
                        ) {
                            ScIGMA_data$cnv.active.clones
                        } else {
                            ScIGMA_data$dna.clones
                        }
                        clone_choices <- levels(clones_to_use)[
                            levels(clones_to_use) != "small"
                        ]

                        tagList(
                            if (input$cnv_plotType == "Heatmap") {
                                fluidRow(
                                    column(
                                        4,
                                        pickerInput(
                                            inputId = ns(
                                                "cnv_xAxis_projection"
                                            ),
                                            label = "Heatmap projection",
                                            choices = c("Position", "Genes"),
                                            options = pickerOptions(
                                                container = "body"
                                            ),
                                            width = "100%"
                                        )
                                    )
                                )
                            } else {
                                fluidRow(
                                    column(
                                        4,
                                        pickerInput(
                                            inputId = ns(
                                                "cnv_xAxis_projection"
                                            ),
                                            label = "Lineplot projection",
                                            choices = c(
                                                "Position",
                                                "Genes+amplicons"
                                            ),
                                            options = pickerOptions(
                                                container = "body"
                                            ),
                                            width = "100%"
                                        )
                                    ),
                                    column(
                                        4,
                                        pickerInput(
                                            inputId = ns(
                                                "cnv_lineplot_cluster"
                                            ),
                                            label = "Select Clone",
                                            choices = clone_choices,
                                            options = pickerOptions(
                                                container = "body"
                                            ),
                                            width = "100%",
                                            selected = clone_choices[1]
                                        )
                                    )
                                )
                            }
                        )
                    }
                })

                session$onFlushed(
                    function() {
                        isolate(trigger(
                            "CNV_ui_cnv_plot_additionalParameters_rendered"
                        ))
                    },
                    once = TRUE
                )
            }
        )
        observeEvent(
            {
                input$cnv_filter_button
                watch("dna_clones_renamed")
            },
            ignoreInit = TRUE,
            handlerExpr = {
                message("Filtering cnv ...")
                shiny::req(ScIGMA_data$mae)
                shiny::req(input$cnv_filter_button > 0)
                use_compass <- isTRUE(input$cnv_use_compass_imputed)
                if (use_compass) {
                    if (is.null(S4Vectors::metadata(ScIGMA_data$mae)$compass)) {
                        shiny::showNotification(
                            "COMPASS inference missing. Please run COMPASS first.",
                            type = "error"
                        )
                        shinyWidgets::updateMaterialSwitch(
                            session,
                            "cnv_use_compass_imputed",
                            value = FALSE
                        )
                        return()
                    }
                    req(ScIGMA_data$variants.filtered)
                } else {
                    # After COMPASS `dna.clones` holds the COMPASS clones: the switch off asks
                    # for the clones built from the native calls
                    native_clones <- select_dna_clones(ScIGMA_data, use_compass = FALSE)
                    if (is.null(native_clones)) {
                        shiny::showNotification(
                            paste(
                                "The clones built from the native genotypes are not available:",
                                "draw the DNA heatmap without the COMPASS genotypes, or turn",
                                "'Use COMPASS imputed clones' on."
                            ),
                            type = "error"
                        )
                        return()
                    }
                }

                min_native_pct <- native_pct_value(input$cnv_min_native_pct)
                cnv_ampCompleteness <- input$cnv_ampCompleteness
                cnv_ampReadDepth <- input$cnv_ampReadDepth
                cnv_meanCellReadDepth <- 10

                # A failure is a notification, not the end of the session
                w <- waiter::Waiter$new(
                    html = waiter::spin_loaders(1, color = "black"),
                    color = "rgba(255, 255, 255, 0.5)"
                )
                step <- scigma_run_step(w, "CNV filtering", {
                    active_clones <- if (use_compass) {
                        ht_res <- generate_dna_variant_heatmap(
                            obj = ScIGMA_data,
                            selected_variants_df = ScIGMA_data$variants.filtered,
                            heatmap_include_all_samples = FALSE,
                            use_imputed = TRUE,
                            show_origin = FALSE # only the clones are used here
                        )
                        ht_res$clones
                    } else {
                        native_clones
                    }

                    # The cells whose COMPASS clone rests on too few native genotype calls are left out
                    active_clones <- cnv_active_clones(
                        ScIGMA_data,
                        active_clones,
                        min_native_pct,
                        use_compass = use_compass
                    )

                    list(
                        active_clones = active_clones,
                        filtered_data = filter_cnv_matrix_by_completeness(
                            ScIGMA_data,
                            amp_completeness = cnv_ampCompleteness,
                            amp_readDepth = cnv_ampReadDepth,
                            amp_meanCellRead = cnv_meanCellReadDepth
                        )
                    )
                })
                req(!is.null(step))

                active_clones <- step$active_clones
                if (!is.null(attr(active_clones, "native_filter"))) {
                    shiny::showNotification(
                        sprintf(
                            "%d cells below %s%% native genotype calls are left out of the CNV analysis.",
                            attr(active_clones, "native_filter")$n_below,
                            format(attr(active_clones, "native_filter")$min_native_pct, trim = TRUE)
                        ),
                        type = "message"
                    )
                }

                # Both are set together, once the filter has worked
                ScIGMA_data$cnv.active.clones <- active_clones
                ScIGMA_data$cnv_dp_filtered <- step$filtered_data
                ScIGMA_data$is_cnv_filtered <- TRUE
                record_analysis_step(ScIGMA_data, "cnv", list(
                    function_called = "filter_cnv_matrix_by_completeness, cnv_active_clones",
                    amp_completeness = cnv_ampCompleteness,
                    amp_read_depth = cnv_ampReadDepth,
                    mean_cell_read_depth = cnv_meanCellReadDepth,
                    use_compass_clones = isTRUE(use_compass),
                    min_native_pct = min_native_pct,
                    n_cells = length(active_clones[!is.na(active_clones)])
                ))
                trigger("CNV_filtered")

                clone_choices <- levels(active_clones)[
                    levels(active_clones) != "small"
                ]
                shinyWidgets::updatePickerInput(
                    session = session,
                    inputId = "cnv_diploidClone",
                    choices = clone_choices
                )
                shinyWidgets::updatePickerInput(
                    session = session,
                    inputId = "cnv_lineplot_cluster",
                    choices = clone_choices
                )
            }
        )

        # Observe event for ploidy computation
        observeEvent(input$cnv_diploidClone, {
            req(input$cnv_diploidClone)
            req(ScIGMA_data$cnv_dp_filtered)
            message("Recomputing ploidy ...")

            clones_to_use <- if (!is.null(ScIGMA_data$cnv.active.clones)) {
                ScIGMA_data$cnv.active.clones
            } else {
                ScIGMA_data$dna.clones
            }

            ploidy_data <- process_cnv_to_clonal_profile(
                ScIGMA_data$cnv_dp_filtered,
                clones_to_use,
                diploid_ref = input$cnv_diploidClone,
                exclude_clone = "small"
            )
            record_analysis_step(ScIGMA_data, "cnv_profile", list(
                function_called = "process_cnv_to_clonal_profile",
                diploid_reference_clone = input$cnv_diploidClone,
                exclude_clone = "small",
                normalization = "median of ratios to the reference clone, x 2"
            ))

            # Change R6 object
            ScIGMA_data$ploidy.mtx <- ploidy_data

            trigger("CNV_ploidy_computed")
        })

        observeEvent(
            {
                watch("CNV_ploidy_computed")
                input$cnv_xAxis_projection
                input$cnv_plotType
            },
            {
                req(ScIGMA_data$ploidy.mtx)

                plot_type_changed <- input$cnv_plotType != prev_plot_type()
                prev_plot_type(input$cnv_plotType)

                if (
                    is.null(input$cnv_xAxis_projection) ||
                        input$cnv_xAxis_projection == "Position"
                ) {
                    cnv_id_table <- as.data.frame(SummarizedExperiment::rowData(ScIGMA_data$mae[[
                        "amplicons"
                    ]]))
                    new_choices <- sort_genomic_chromosomes(cnv_id_table$chrom)
                    label_text <- "Select Chromosome(s)"
                } else {
                    new_choices <- render_annotation_table(
                        obj = ScIGMA_data,
                        ploidy_data = ScIGMA_data$ploidy.mtx
                    )$symbol |>
                        unique() |>
                        sort()
                    label_text <- "Select Gene(s)"
                }

                current_sel <- isolate(input$cnv_xAxis)

                final_selection <- if (plot_type_changed) {
                    NULL
                } else {
                    current_sel[current_sel %in% new_choices]
                }

                shinyWidgets::updatePickerInput(
                    session = session,
                    inputId = "cnv_xAxis",
                    label = label_text,
                    choices = new_choices,
                    selected = final_selection
                )
            },
            ignoreInit = TRUE
        )

        observeEvent(
            {
                watch("CNV_ploidy_computed")
                watch("CNV_ui_cnv_plot_additionalParameters_rendered")
                list(
                    input$cnv_plotType,
                    input$cnv_xAxis_projection,
                    input$cnv_xAxis,
                    input$cnv_xAxis_projection,
                    input$cnv_lineplot_cluster
                )
            },
            {
                req(input$cnv_plotType, ScIGMA_data$ploidy.mtx)

                cnv_plotType <- input$cnv_plotType
                cnv_xAxis <- input$cnv_xAxis

                if (cnv_plotType == "Heatmap") {
                    output$dynamic_plot_container <- renderUI({
                        plotOutput(ns("static_plot"))
                    })

                    tmp_ht <- tryCatch(
                        generate_cnv_heatmap_filtered(
                            obj = ScIGMA_data,
                            features = cnv_xAxis,
                            projection_type = input$cnv_xAxis_projection
                        ),
                        error = function(e) {
                            shiny::showNotification(
                                conditionMessage(e),
                                type = "warning"
                            )
                            NULL
                        }
                    )
                    req(tmp_ht)

                    output$static_plot <- renderPlot(tmp_ht)
                } else {
                    # Lineplot
                    output$dynamic_plot_container <- renderUI({
                        plotlyOutput(ns("interactive_plot"), height = "600px")
                    })

                    req(input$cnv_xAxis_projection, input$cnv_lineplot_cluster)

                    tmp_plot <- tryCatch(
                        generate_cnv_lineplot_filtered(
                            obj = ScIGMA_data,
                            features = cnv_xAxis,
                            projection_type = input$cnv_xAxis_projection,
                            clone = input$cnv_lineplot_cluster,
                            show_origin = !isFALSE(input$cnv_show_origin)
                        ),
                        error = function(e) {
                            shiny::showNotification(
                                conditionMessage(e),
                                type = "warning"
                            )
                            NULL
                        }
                    )
                    req(tmp_plot)

                    output$interactive_plot <- renderPlotly(tmp_plot)
                }
            }
        )
    })
}
