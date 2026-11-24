#' analysis_right_DNA UI Function
#'
#' @description A shiny Module.
#'
#' @param id,input,output,session Internal parameters for {shiny}.
#'
#' @noRd
#'
#' @importFrom DT DTOutput datatable renderDT
mod_analysis_DNA_ui <- function(id) {
    ns <- NS(id)
    tagList(
        navset_card_underline(
            id = ns("dna_tabs"),
            nav_panel(
                "Variant selection",
                accordion(
                    id = ns("acc"),
                    open = FALSE,
                    accordion_panel(
                        "Select DNA variants",
                        DTOutput(ns("variant_selection")),
                        br(),
                        fluidRow(
                            actionButton(
                                ns("btn_filtrer"),
                                "Apply",
                                class = "btn-primary"
                            )
                        )
                    ),
                    accordion_panel(
                        "DNA variant heatmap",
                        fluidRow(
                            div(
                                plotOutput(
                                    ns("dna_variant_heatmap"),
                                    height = "600px",
                                    width = "900px"
                                ),
                                align = "center"
                            ),
                            br(),
                            fluidRow(
                                column(
                                    3,
                                    div(
                                        shinyWidgets::materialSwitch(
                                            inputId = ns(
                                                "heatmap_include_all_samples"
                                            ),
                                            label = "Show missings ?",
                                            value = TRUE,
                                            status = "success"
                                        ),
                                        align = "left"
                                    )
                                ),
                                column(
                                    3,
                                    div(
                                        shinyWidgets::materialSwitch(
                                            inputId = ns(
                                                "heatmap_use_compass_imputed"
                                            ),
                                            label = "Use COMPASS imputed matrix ?",
                                            value = FALSE,
                                            # status = "primary"
                                            status = "success"
                                        ),
                                        align = "left"
                                    )
                                ),
                                column(
                                    3,
                                    # The options of the native genotypes exist once COMPASS has run
                                    shiny::uiOutput(ns("heatmap_origin_controls"))
                                ),
                                column(
                                    3,
                                    div(
                                        shiny::downloadButton(
                                            ns("btn_dna_variant_download"),
                                            "Download plot (.pdf)",
                                            class = "btn-primary"
                                        ),
                                        align = "center"
                                    )
                                )
                            )
                        )
                    ),
                    accordion_panel(
                        "Genotype provenance",
                        uiOutput(ns("provenance_ui"))
                    ),
                    accordion_panel(
                        "Rename clusters",
                        uiOutput(ns("rename_cluster_ui"))
                    ),
                )
            ),
            nav_panel(
                title = "COMPASS",
                value = "compass_tab",
                bslib::card(
                    fill = FALSE,
                    bslib::card_header(
                        shiny::icon("code-branch"),
                        "COMPASS: Clonal Architecture Inference",
                        class = "bg-dark text-white"
                    ),
                    bslib::card_body(
                        fillable = FALSE,
                        fill = FALSE,
                        shiny::p(
                            "COMPASS (COpy number and Mutation Phylogeny from
                            Amplicon Single-cell Sequencing) is a probabilistic
                            framework designed to infer high-resolution clonal
                            architecture from single-cell DNA sequencing."
                        ),
                        shiny::p(
                            "By jointly modeling somatic mutations (SNVs) and
                            copy number alterations (CNAs) through Markov Chain
                            Monte Carlo (MCMC) inference, the algorithm
                            rigorously resolves technical noise and performs
                            probabilistic imputation of allele dropouts
                            (missing data)."
                        ),
                        shiny::p(
                            shiny::strong("Utility in the current pipeline: "),
                            "This module computes the definitive genetic
                            backbone of the sample. By assigning each
                            individual cell to a mathematically validated
                            clonal lineage, it provides the strict ground
                            truth required to project mutational profiles onto
                            the downstream protein expression space (UMAP),
                            enabling robust genotype-to-phenotype mapping."
                        )
                    ),
                    br(),
                    helpText(
                        "Warning: Running COMPASS inference will reset the
                            clonal architecture and erase any custom clone
                            names. Please rename your clones only after your
                            final architecture is computed."
                    ),
                    shiny::br(),
                    fluidRow(
                        column(
                            3,
                            shiny::radioButtons(
                                inputId = ns("patient_sex"),
                                label = "Sex",
                                choices = c(
                                    "Female" = "female",
                                    "Male" = "male"
                                ),
                                selected = "female",
                                inline = TRUE
                            )
                        ),
                        column(
                            3,
                            sliderTextInput(
                                inputId = ns("run_compass_n_chains"),
                                label = "Number of Markov Chains",
                                choices = seq_len(8),
                                grid = TRUE,
                                selected = 4,
                                width = "100%"
                            )
                        ),
                        column(
                            3,
                            sliderTextInput(
                                inputId = ns("run_compass_length_chains"),
                                label = "Markov Chains length",
                                choices = seq(100, 5000, 50),
                                grid = TRUE,
                                selected = 800,
                                width = "100%"
                            )
                        ),
                        column(
                            3,
                            shiny::numericInput(
                                inputId = ns("run_compass_seed"),
                                label = "Random seed",
                                value = scigma_seed(),
                                min = 0,
                                max = .Machine$integer.max,
                                step = 1
                            )
                        ),
                        align = "center"
                    ),
                    shiny::br(),
                    shiny::div(
                        class = "d-flex justify-content-center gap-2",
                        shiny::actionButton(
                            inputId = ns("btn_run_compass"),
                            label = "Run MCMC Inference (background)",
                            icon = shiny::icon("play"),
                            class = "btn-primary"
                        ),
                        shinyjs::hidden(
                            shiny::actionButton(
                                inputId = ns("btn_cancel_compass"),
                                label = "Cancel",
                                icon = shiny::icon("stop"),
                                class = "btn-outline-danger"
                            )
                        )
                    ),
                    shiny::br(),
                    shiny::uiOutput(ns("compass_job_ui")),
                    shiny::br(),
                    shiny::uiOutput(ns("compass_tree_ui"))
                )
            )
        )
    )
}

#' analysis_right_DNA Server Functions
#'
#' @noRd
#'
#'
#' @import InteractiveComplexHeatmap
#' @importFrom ComplexHeatmap draw
#' @importFrom forcats fct_recode
mod_analysis_DNA_server <- function(id, ScIGMA_data) {
    moduleServer(id, function(input, output, session) {
        ns <- session$ns

        compass_tree_visible <- shiny::reactiveVal(FALSE)

        # The heatmap on screen, for its download
        current_heatmap <- shiny::reactiveVal(NULL)

        # Whether COMPASS results are there: the options that say where a genotype comes
        # from (native or imputed) are offered then, and not before
        compass_available <- shiny::reactiveVal(shiny::isolate(has_compass(ScIGMA_data)))
        shiny::observeEvent(
            watch("dataLoaded"),
            compass_available(has_compass(ScIGMA_data)),
            ignoreInit = TRUE,
            priority = 10
        )
        output$heatmap_origin_controls <- shiny::renderUI({
            shiny::req(compass_available())
            shiny::div(
                shinyWidgets::materialSwitch(
                    inputId = ns("heatmap_show_origin"),
                    label = "Show genotype origin (native / imputed) ?",
                    value = TRUE,
                    status = "success"
                ),
                shinyWidgets::materialSwitch(
                    inputId = ns("heatmap_show_clone_native"),
                    label = "Show the native share of each cluster ?",
                    value = TRUE,
                    status = "success"
                ),
                align = "left"
            )
        })

        bslib::nav_hide(id = "dna_tabs", target = "compass_tab")

        observeEvent(
            input$btn_filtrer,
            {
                req(ScIGMA_data$mae)

                ScIGMA_data$variants.filtered <- NULL
                ScIGMA_data$dna_clones_renamed <- NULL

                output$rename_cluster_ui <- renderUI({
                    NULL
                })

                # The imputed genotypes, the metadata (with the origin of the
                # genotypes) and the clones that follow from them go together
                if (
                    !is.null(S4Vectors::metadata(ScIGMA_data$mae)$compass) ||
                        ("dna_variants" %in% names(ScIGMA_data$mae) &&
                            "compass_imputed" %in%
                                SummarizedExperiment::assayNames(ScIGMA_data$mae[["dna_variants"]]))
                ) {
                    drop_compass_results(ScIGMA_data)
                    compass_available(FALSE)

                    shinyWidgets::updateMaterialSwitch(
                        session,
                        "heatmap_use_compass_imputed",
                        value = FALSE
                    )
                    compass_tree_visible(FALSE)

                    shiny::showNotification(
                        "Modified variants: Previous COMPASS model purged.",
                        type = "warning"
                    )
                }

                sel_indices <- input$variant_selection_rows_selected
                if (length(sel_indices) > 0) {
                    ScIGMA_profile("2. Variant filtering and annotation", {
                        sorted_annotation <- SummarizedExperiment::rowData(ScIGMA_data$mae[[
                            "dna_variants"
                        ]]) |>
                            as.data.frame() |>
                            dplyr::arrange(desc(cell_proportion), clinvar)

                        selected_df <- sorted_annotation[
                            sel_indices,
                            ,
                            drop = FALSE
                        ]
                        selected_df$label <- paste(
                            selected_df$protein,
                            selected_df$cdna,
                            sep = " / "
                        ) # Add label
                        ScIGMA_data$variants.filtered <- selected_df

                        short_vars <- rownames(selected_df)
                        gt_raw <- t(as.matrix(SummarizedExperiment::assay(
                            ScIGMA_data$mae[["dna_variants"]],
                            "gt"
                        ))[short_vars, , drop = FALSE])
                        msk_raw <- t(as.matrix(SummarizedExperiment::assay(
                            ScIGMA_data$mae[["dna_variants"]],
                            "variant_filter_mask"
                        ))[short_vars, , drop = FALSE]) !=
                            0

                        # Apply mask (3 = Missing/Dropout)
                        gt_raw[cbind(
                            row(msk_raw)[msk_raw],
                            col(msk_raw)[msk_raw]
                        )] <- 3L
                        gt_complete_cells <- gt_raw[
                            rowSums(gt_raw == 3L) == 0,
                            ,
                            drop = FALSE
                        ]

                        if (nrow(gt_complete_cells) > 0) {
                            res_raw <- generate_clonal_labels(
                                gt_complete_cells,
                                selected_df,
                                ignore_missing = TRUE
                            )
                            ScIGMA_data$dna.clones <- setNames(
                                as.factor(
                                    res_raw$cell_metadata$clonal_cluster_id
                                ),
                                res_raw$cell_metadata$cell_barcode
                            )
                            ScIGMA_data$dna.clones_pre_compass <- ScIGMA_data$dna.clones
                            ScIGMA_data$dna_clone_colors <- generate_clone_palette(
                                ScIGMA_data$dna.clones
                            )

                            bslib::nav_show(
                                id = "dna_tabs",
                                target = "compass_tab"
                            )
                        }
                    })
                } else {
                    bslib::nav_hide(id = "dna_tabs", target = "compass_tab")
                }
            },
            priority = 10,
            ignoreInit = TRUE
        )

        observeEvent(
            watch("dataLoaded"),
            {
                shinyWidgets::updateMaterialSwitch(
                    session,
                    "heatmap_use_compass_imputed",
                    value = FALSE
                )
                if (exists("compass_tree_visible")) {
                    compass_tree_visible(FALSE)
                }

                # Clear graphs
                output$dna_variant_heatmap <- renderPlot({
                    NULL
                })
                output$rename_cluster_ui <- renderUI({
                    NULL
                })

                bslib::nav_hide(id = "dna_tabs", target = "compass_tab")
            },
            priority = 20,
            ignoreInit = TRUE
        )

        # 1. Render DNA variants dataframe
        output$variant_selection <- renderDT({
            watch("dnaVariant_filtered")
            watch("dataLoaded")
            req(ScIGMA_data$mae)

            tmp_variant_annotation <- SummarizedExperiment::rowData(ScIGMA_data$mae[[
                "dna_variants"
            ]]) |>
                as.data.frame() |>
                dplyr::select(
                    gene,
                    transcript_id,
                    protein,
                    cdna,
                    variant_type,
                    gene_function,
                    clinvar,
                    cell_proportion
                ) |>
                # dplyr::filter(!is.na(variant_id)) |>
                dplyr::arrange(desc(cell_proportion), clinvar)

            datatable(
                tmp_variant_annotation,
                selection = "multiple",
                rownames = FALSE,
                colnames = stringr::str_replace_all(
                    names(tmp_variant_annotation),
                    "_",
                    " "
                ),
                options = list(
                    pageLength = 5,
                    lengthMenu = c(5, 10, 15)
                )
            )
        })

        observeEvent(
            {
                input$btn_filtrer
                input$heatmap_include_all_samples
                input$heatmap_use_compass_imputed
                input$heatmap_show_origin
                input$heatmap_show_clone_native
                watch("dna_clones_renamed")
                watch("compass_completed")
            },
            {
                sel_indices <- input$variant_selection_rows_selected
                heatmap_include_all_samples <- input$heatmap_include_all_samples
                use_imputed <- input$heatmap_use_compass_imputed
                show_origin <- !isFALSE(input$heatmap_show_origin)
                show_clone_native <- !isFALSE(input$heatmap_show_clone_native)

                if (
                    length(sel_indices) > 0 &&
                        max(sel_indices) <=
                            nrow(ScIGMA_data$mae[["dna_variants"]])
                ) {
                    if (isTRUE(use_imputed) && !has_compass(ScIGMA_data)) {
                        shiny::showNotification(
                            "COMPASS inference missing. Please run COMPASS first.",
                            type = "warning"
                        )

                        shinyWidgets::updateMaterialSwitch(
                            session,
                            "heatmap_use_compass_imputed",
                            value = FALSE
                        )
                        use_imputed <- FALSE
                    }

                    sorted_annotation <- SummarizedExperiment::rowData(ScIGMA_data$mae[[
                        "dna_variants"
                    ]]) |>
                        as.data.frame() |>
                        dplyr::select(
                            dplyr::any_of("variant_id"),
                            gene,
                            transcript_id,
                            protein,
                            cdna,
                            variant_type,
                            gene_function,
                            clinvar,
                            cell_proportion
                        ) |>
                        dplyr::arrange(desc(cell_proportion), clinvar)

                    selected_df <- sorted_annotation[
                        sel_indices,
                        ,
                        drop = FALSE
                    ]
                    selected_df$label <- paste(
                        selected_df$protein,
                        selected_df$cdna,
                        sep = " / "
                    ) # Add label
                    ScIGMA_data$variants.filtered <- selected_df

                    # print("selected_df")
                    # print(selected_df)

                    ht_res <- generate_dna_variant_heatmap(
                        obj = ScIGMA_data,
                        selected_variants_df = selected_df,
                        heatmap_include_all_samples = heatmap_include_all_samples,
                        use_imputed = use_imputed,
                        show_origin = show_origin,
                        show_clone_native = show_clone_native
                    )
                    current_heatmap(ht_res$heatmap)

                    ht <- ComplexHeatmap::draw(ht_res$heatmap)

                    if (is.null(ScIGMA_data$dna_clones_renamed)) {
                        is_compass_locked <- has_compass(ScIGMA_data)

                        if (!is_compass_locked) {
                            new_clones <- ht_res$clones

                            ScIGMA_data$dna.clones <- new_clones

                            if (!isTRUE(use_imputed)) {
                                ScIGMA_data$dna.clones_pre_compass <- new_clones
                            }

                            ScIGMA_data$dna_clone_colors <- generate_clone_palette(
                                ScIGMA_data$dna.clones
                            )

                            ScIGMA_data$cnv_dp_filtered <- NULL
                        }
                    }

                    shiny::showNotification(
                        ui = paste0(
                            "Success: ",
                            length(sel_indices),
                            " DNA variants successfully selected and processed."
                        ),
                        type = "message",
                        duration = 5
                    )

                    trigger("dnaVariant_selected")

                    output$dna_variant_heatmap <- renderPlot({
                        ht
                    })
                }
            },
            ignoreInit = TRUE
        )

        # UI of the 'Rename clusters' panel (shared by both renderUI calls)
        rename_cluster_ui <- function() {
            tagList(
                p(
                    "Here you can rename a cluster, select a cluster name on drop list on the left, write its new name in right box and click on 'Apply New Labels' button."
                ),
                fluidRow(
                    column(
                        6,
                        pickerInput(
                            inputId = ns("rename_cluster_ui_oldName"),
                            label = "Style : primary",
                            choices = levels(ScIGMA_data$dna.clones),
                            options = pickerOptions(
                                container = "body",
                                style = "btn-outline-primary"
                            ),
                            width = "100%"
                        )
                    ),
                    column(
                        6,
                        textInput(
                            ns("rename_cluster_ui_newName"),
                            "New name"
                        )
                    )
                ),
                div(
                    actionButton(
                        inputId = ns("btn_update_cluster_labels"),
                        label = "Apply New Labels",
                        icon = icon("check"),
                        class = "btn-primary w-100"
                    ),
                    style = "margin-top:10px;"
                )
            )
        }

        observeEvent(watch("dnaVariant_selected"), {
            req(ScIGMA_data$dna.clones)
            output$rename_cluster_ui <- renderUI(rename_cluster_ui())
        })

        observeEvent(input$btn_update_cluster_labels, {
            req(
                ScIGMA_data$dna.clones,
                input$rename_cluster_ui_oldName,
                input$rename_cluster_ui_newName
            )

            ScIGMA_data$update_dna_clone_names(
                old_name = input$rename_cluster_ui_oldName,
                new_name = input$rename_cluster_ui_newName
            )

            output$rename_cluster_ui <- renderUI(rename_cluster_ui())

            trigger("dna_clones_renamed")
        })

        # Dynamic UI rendering
        output$compass_tree_ui <- shiny::renderUI({
            shiny::req(compass_tree_visible())

            bslib::card(
                fill = FALSE,
                bslib::card_header(
                    div(
                        class = "d-flex justify-content-between align-items-center",
                        span(
                            shiny::icon("project-diagram"),
                            " Maximum Likelihood Phylogeny"
                        )
                    ),
                    class = "bg-dark text-white"
                ),
                bslib::card_body(
                    fillable = FALSE,
                    fill = FALSE,
                    shinycssloaders::withSpinner(
                        DiagrammeR::grVizOutput(
                            ns("compass_tree_plot"),
                            width = "100%",
                            height = "500px"
                        ),
                        type = 4,
                        color = "#007bff"
                    )
                ),
                bslib::card_footer(
                    shiny::downloadButton(
                        outputId = ns("btn_download_tree"),
                        label = "Download Tree (.svg)",
                        class = "btn-sm btn-light"
                    )
                )
            )
        })

        # ---- COMPASS: a background job that can be followed and cancelled ----
        # The MCMC runs in a separate R process (see R/utils_job.R): the
        # application stays responsive, the progress of the chains is shown, the
        # job can be cancelled, and it is killed when the session ends. It used to
        # run through future_promise() under plan(sequential), i.e. in the main
        # process, which blocked the whole application until the end.
        job_api <- getOption(
            "ScIGMA.compass_job_api",
            list(
                start = compass_job_start,
                poll = compass_job_poll,
                cancel = compass_job_cancel
            )
        )
        compass_job <- shiny::reactiveVal(NULL)
        # idle, running, cancelling, success, cancelled or error
        compass_state <- shiny::reactiveVal("idle")
        compass_progress <- shiny::reactiveVal(0)

        compass_stopped <- function(state) {
            compass_job(NULL)
            compass_state(state)
            shiny::removeNotification(id = "compass_notif")
            shinyjs::enable("btn_run_compass")
            shinyjs::hide("btn_cancel_compass")
        }
        compass_elapsed <- function(job) {
            seconds <- as.numeric(difftime(Sys.time(), job$started, units = "secs"))
            sprintf("%02d:%02d", as.integer(seconds %/% 60), as.integer(seconds %% 60))
        }

        output$compass_job_ui <- shiny::renderUI({
            shiny::req(compass_state() %in% c("running", "cancelling"))
            shinyWidgets::progressBar(
                id = ns("compass_progress"),
                value = 0,
                title = "COMPASS is starting...",
                status = "primary",
                striped = TRUE,
                display_pct = TRUE
            )
        })

        observeEvent(
            input$btn_run_compass,
            {
                req(ScIGMA_data$mae)

                shinyWidgets::confirmSweetAlert(
                    session = session,
                    inputId = ns("confirm_run_compass"),
                    type = "warning",
                    title = "MCMC Inference Initialization",
                    text = shiny::HTML(
                        "<b>Warning:</b> Running COMPASS will completely recalculate the clonal architecture.<br><br>Any custom clone names you have defined will be <b>permanently erased and reset</b>.<br><br>Do you want to proceed?"
                    ),
                    html = TRUE,
                    btn_labels = c("Cancel", "Run COMPASS"),
                    btn_colors = c("#d3d3d3", "#007bff")
                )
            },
            ignoreInit = TRUE
        )

        observeEvent(
            input$confirm_run_compass,
            {
                req(isTRUE(input$confirm_run_compass))

                req(ScIGMA_data$mae)
                req(input$run_compass_length_chains)
                req(!compass_state() %in% c("running", "cancelling"))

                # Validate the seed before locking the interface
                compass_seed <- tryCatch(
                    scigma_seed(input$run_compass_seed),
                    error = function(e) {
                        shiny::showNotification(
                            conditionMessage(e),
                            type = "error"
                        )
                        NULL
                    }
                )
                req(compass_seed)

                compass_tree_visible(TRUE)

                shinyjs::disable("btn_run_compass")
                shiny::showNotification(
                    "Extracting the HDF5 data and preparing the matrices...",
                    id = "compass_notif",
                    duration = NULL,
                    type = "message"
                )

                params <- list(
                    chains = as.integer(input$run_compass_n_chains),
                    chain_length = as.integer(input$run_compass_length_chains),
                    patient_sex = input$patient_sex,
                    seed = compass_seed
                )
                job <- tryCatch(
                    job_api$start(prepare_compass_inputs(ScIGMA_data), params),
                    error = function(e) {
                        shiny::showNotification(
                            paste("COMPASS could not be started:", conditionMessage(e)),
                            duration = NULL,
                            type = "error"
                        )
                        NULL
                    }
                )
                if (is.null(job)) {
                    compass_stopped("error")
                    req(FALSE)
                }

                compass_progress(0)
                compass_job(job)
                compass_state("running")
                shinyjs::show("btn_cancel_compass")
                shiny::showNotification(
                    "COMPASS runs in the background: you can keep using the application, and cancel the job with the Cancel button.",
                    id = "compass_notif",
                    duration = NULL,
                    type = "message"
                )
            },
            ignoreInit = TRUE
        )

        # Follow the job: progress while it runs, results when it ends
        observe({
            job <- compass_job()
            req(job, compass_state() == "running")
            shiny::invalidateLater(500, session)

            polled <- job_api$poll(job)
            fraction <- polled$progress$fraction
            if (!is.na(fraction)) {
                # Never go back: a chain that is writing its file reads as NA
                compass_progress(max(shiny::isolate(compass_progress()), fraction))
            }
            shinyWidgets::updateProgressBar(
                session = session,
                id = "compass_progress",
                value = round(100 * shiny::isolate(compass_progress())),
                title = paste("COMPASS is running...", compass_elapsed(job))
            )

            if (polled$state == "success") {
                applied <- tryCatch(
                    {
                        apply_compass_results(
                            ScIGMA_data,
                            prefix = job$prefix,
                            target_vars = job$target_vars,
                            seed = job$params$seed,
                            chains = job$params$chains,
                            chain_length = job$params$chain_length
                        )
                        TRUE
                    },
                    error = function(e) {
                        shiny::showNotification(
                            paste("The COMPASS results could not be applied:", conditionMessage(e)),
                            duration = NULL,
                            type = "error"
                        )
                        FALSE
                    }
                )
                compass_job_cleanup(job$prefix)
                if (applied) {
                    shinyWidgets::updateMaterialSwitch(
                        session,
                        "heatmap_use_compass_imputed",
                        value = TRUE
                    )
                    compass_stopped("success")
                    shiny::showNotification(
                        paste(
                            "COMPASS finished: Clonal architecture and Multi-Omics Matrix locked.",
                            genotype_source_caption(ScIGMA_data)
                        ),
                        duration = 10,
                        type = "message"
                    )
                    compass_available(TRUE)
                    trigger("compass_completed")
                } else {
                    compass_stopped("error")
                }
            } else if (polled$state == "error") {
                compass_job_cleanup(job$prefix)
                compass_stopped("error")
                shiny::showNotification(
                    paste("COMPASS failed:", polled$message),
                    duration = NULL,
                    type = "error"
                )
            }
        })

        observeEvent(
            input$btn_cancel_compass,
            {
                job <- compass_job()
                req(job, compass_state() == "running")
                compass_state("cancelling")
                job_api$cancel(job)
                compass_stopped("cancelled")
                shiny::showNotification(
                    "COMPASS was cancelled: no result was applied.",
                    duration = 10,
                    type = "warning"
                )
            },
            ignoreInit = TRUE
        )

        # A job must not outlive its session
        session$onSessionEnded(function() {
            job <- shiny::isolate(compass_job())
            if (!is.null(job)) {
                tryCatch(job_api$cancel(job), error = function(e) NULL)
            }
        })

        # The heatmap on screen, as a PDF (the legend says where the genotypes come from)
        output$btn_dna_variant_download <- shiny::downloadHandler(
            filename = function() {
                paste0("ScIGMA_dna_variant_heatmap_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".pdf")
            },
            content = function(file) {
                heatmap <- current_heatmap()
                req(heatmap)
                grDevices::pdf(file, width = 10, height = 9)
                on.exit(grDevices::dev.off(), add = TRUE)
                ComplexHeatmap::draw(heatmap)
            }
        )

        # Where the genotypes come from, after COMPASS
        provenance <- shiny::reactive({
            watch("compass_completed")
            watch("dna_clones_renamed")
            watch("dnaVariant_selected")
            if (!has_compass(ScIGMA_data)) {
                return(NULL)
            }
            genotype_provenance_tables(ScIGMA_data)
        })
        output$provenance_ui <- shiny::renderUI({
            tables <- provenance()
            if (is.null(tables)) {
                return(shiny::p(
                    class = "text-muted",
                    "Run COMPASS to see which genotypes are native and which it inferred."
                ))
            }
            overall <- provenance_display_table(tables$overall)
            shiny::tagList(
                shiny::p(
                    shiny::strong("Genotypes of the variants given to COMPASS: "),
                    sprintf(
                        "%s native, %s imputed, out of %s calls.",
                        overall$Native,
                        overall$Imputed,
                        overall$Calls
                    )
                ),
                shiny::p(
                    class = "text-muted small",
                    "Native: a usable native call that COMPASS confirms. Imputed: any other",
                    " genotype that COMPASS gives, because there is no usable native call (missing,",
                    " removed by the quality filters, or flagged by the Tapestri filter mask) or",
                    " because the tree changes the native call. COMPASS reads the same reads as the",
                    " native calls: a native call that the tree changes is a correction,",
                    " not an independent confirmation."
                ),
                shiny::h6("By variant"),
                shiny::tableOutput(ns("provenance_variant_table")),
                shiny::h6("By clone"),
                shiny::tableOutput(ns("provenance_clone_table")),
                shiny::downloadButton(
                    ns("btn_download_provenance"),
                    "Download table (.csv)",
                    class = "btn-sm btn-light"
                )
            )
        })
        output$provenance_variant_table <- shiny::renderTable({
            tables <- provenance()
            req(tables)
            provenance_display_table(tables$variant)
        })
        output$provenance_clone_table <- shiny::renderTable({
            tables <- provenance()
            req(tables, tables$clone)
            provenance_display_table(tables$clone)
        })
        output$btn_download_provenance <- shiny::downloadHandler(
            filename = function() {
                paste0("ScIGMA_genotype_provenance_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".csv")
            },
            content = function(file) {
                tables <- provenance()
                req(tables)
                utils::write.csv(provenance_csv_table(tables), file, row.names = FALSE)
            }
        )

        output$compass_tree_plot <- DiagrammeR::renderGrViz({
            watch("compass_completed")
            req(ScIGMA_data$mae)

            tree_content <- S4Vectors::metadata(
                ScIGMA_data$mae
            )$compass$tree_dot
            req(tree_content)

            DiagrammeR::grViz(tree_content)
        })

        output$btn_download_tree <- shiny::downloadHandler(
            filename = function() {
                paste0(
                    "ScIGMA_compass_phylogeny_",
                    format(Sys.time(), "%Y%m%d_%H%M%S"),
                    ".svg"
                )
            },
            content = function(file) {
                req(ScIGMA_data$mae)
                tree_content <- S4Vectors::metadata(
                    ScIGMA_data$mae
                )$compass$tree_dot
                req(tree_content)

                # Native conversion of DOT to a pure Vector format
                svg_code <- DiagrammeRsvg::export_svg(DiagrammeR::grViz(
                    tree_content
                ))

                writeLines(svg_code, file)
            }
        )
    })
}
