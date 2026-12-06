#' analysis_right_Protein UI Function
#'
#' @noRd
#' @importFrom plotly plotlyOutput
#' @importFrom shiny NS actionButton checkboxInput column fluidRow h3 h4 hr
mod_analysis_Protein_ui <- function(id) {
    ns <- NS(id)
    tagList(
        uiOutput(ns("protein_main_ui"))
    )
}

#' analysis_right_Protein Server Functions
#'
#' @noRd
#' @import ggplot2
#' @importFrom ggprism theme_prism
#' @importFrom plotly renderPlotly plot_ly layout event_data toWebGL config
#' @importFrom shiny moduleServer reactiveValues observe req updateSelectInput updateTextInput renderUI renderText actionLink div observeEvent
#' @importFrom tidyr pivot_longer
mod_analysis_Protein_server <- function(id, ScIGMA_data) {
    moduleServer(id, function(input, output, session) {
        ns <- session$ns

        # Plotly "Prism-like" theme specification
        prism_axis_style <- list(
            titlefont = list(size = 16, color = "black", family = "Arial"),
            tickfont = list(size = 14, color = "black", family = "Arial"),
            showline = TRUE,
            linewidth = 2,
            linecolor = "black",
            mirror = FALSE,
            ticks = "outside",
            tickwidth = 2,
            ticklen = 6,
            tickcolor = "black",
            showgrid = FALSE,
            zeroline = FALSE
        )

        is_filtered_flag <- shiny::reactiveVal(FALSE)
        # Set by the normalization: the interface is rebuilt afterwards and shows the
        # normalized abundances, so that the user sees what the run produced
        open_abundance <- shiny::reactiveVal(FALSE)

        observeEvent(
            {
                list(
                    watch("dnaVariant_filtered"),
                    watch("dataLoaded")
                )
            },
            {
                filter_status <- tryCatch(
                    S4Vectors::metadata(ScIGMA_data$mae)$variant_filter,
                    error = function(e) NULL
                )

                if (!is.null(filter_status) && filter_status == "filtered") {
                    is_filtered_flag(TRUE)
                } else {
                    is_filtered_flag(FALSE)
                }
            },
            ignoreNULL = FALSE,
            ignoreInit = FALSE
        )

        output$protein_main_ui <- shiny::renderUI({
            watch("dnaVariant_filtered")
            watch("compass_completed")
            watch("umap_computed")

            # print removed

            if (!isTRUE(is_filtered_flag())) {
                card(
                    br(),
                    br(),
                    h3(
                        "Please filter variant and cells first.",
                        style = "text-align: center; color: #7f8c8d;"
                    ),
                    br(),
                    br()
                )
            } else {
                umap_ready <- FALSE
                if (!is.null(ScIGMA_data$seurat_object)) {
                    umap_ready <- !is.null(
                        ScIGMA_data$seurat_object@reductions$umap
                    )
                }

                curr_features <- shiny::isolate(input$umap_features)
                if (!is.null(curr_features) && !is.null(ScIGMA_data$mae[["proteins"]])) {
                    # The normalization renames the markers (sanitize_protein_markers(): "Mouse IgG1k"
                    # becomes "Mouse-IgG1k"): the selection follows the new names instead of losing them
                    curr_features <- intersect(
                        sanitize_protein_markers(curr_features),
                        rownames(ScIGMA_data$mae[["proteins"]])
                    )
                    if (length(curr_features) == 0L) {
                        curr_features <- NULL
                    }
                }
                if (
                    is.null(curr_features) &&
                        !is.null(ScIGMA_data$mae[["proteins"]])
                ) {
                    curr_features <- rownames(ScIGMA_data$mae[["proteins"]])
                }

                curr_n_neighbors <- shiny::isolate(input$n_neighbors)
                if (is.null(curr_n_neighbors)) {
                    curr_n_neighbors <- 15
                }

                curr_min_dist <- shiny::isolate(input$min_dist)
                if (is.null(curr_min_dist)) {
                    curr_min_dist <- 0.2
                }

                curr_tab <- shiny::isolate(input$protein_tabs)
                if (is.null(curr_tab)) {
                    curr_tab <- "tab_description"
                }

                # The normalization method and its cofactor stay as set: rebuilt with the
                # default, the buttons showed DSB after an NSP run (and a new run used DSB)
                curr_norm_method <- shiny::isolate(input$protein_preprocess_normMethod)
                if (is.null(curr_norm_method)) {
                    curr_norm_method <- "DSB"
                }
                curr_asinh_cofactor <- shiny::isolate(input$protein_preprocess_asinhCofactor)
                if (is.null(curr_asinh_cofactor)) {
                    curr_asinh_cofactor <- 5
                }

                # The panels that the user opened stay open when the interface is
                # rebuilt; after a normalization the abundance panel is opened too
                open_panels <- shiny::isolate(input$acc_ptn)
                if (isTRUE(shiny::isolate(open_abundance()))) {
                    open_panels <- union(open_panels, "Protein abundance")
                    shiny::isolate(open_abundance(FALSE))
                }
                if (length(open_panels) == 0L) {
                    open_panels <- FALSE
                }

                # The abundance panel keeps its view and its controls when the
                # interface is rebuilt (after the UMAP, for example)
                curr_view <- shiny::isolate(input$abundance_view)
                if (is.null(curr_view)) {
                    curr_view <- "ridge"
                }
                heatmap_state <- lapply(
                    c(
                        mode = "mode",
                        cluster_proteins = "cluster_proteins",
                        cluster_within = "cluster_within",
                        cluster_clones = "cluster_clones",
                        unassigned = "unassigned",
                        show_origin = "show_origin",
                        clip = "clip",
                        max_cells = "max_cells"
                    ),
                    function(control) {
                        shiny::isolate(input[[paste0("abundance_heatmap-", control)]])
                    }
                )
                heatmap_state <- Filter(Negate(is.null), heatmap_state)

                # Markers of the ridge plot: the selection is kept when the interface is rebuilt,
                # renamed with the markers by the normalization
                all_markers <- rownames(ScIGMA_data$mae[["proteins"]])
                curr_ridge_markers <- shiny::isolate(input$ridge_markers)
                if (!is.null(curr_ridge_markers)) {
                    curr_ridge_markers <- intersect(sanitize_protein_markers(curr_ridge_markers), all_markers)
                }
                if (length(curr_ridge_markers) == 0L) {
                    curr_ridge_markers <- ridge_plot_markers(all_markers)
                }

                navset_card_underline(
                    id = ns("protein_tabs"),
                    selected = curr_tab,
                    nav_panel(
                        title = "Preprocessing & exploration",
                        value = "tab_description",
                        fluidRow(
                            column(
                                3,
                                radioGroupButtons(
                                    inputId = ns(
                                        "protein_preprocess_normMethod"
                                    ),
                                    label = "Normalization Method",
                                    choices = c("NSP", "DSB", "CLR", "asinh"),
                                    selected = curr_norm_method,
                                    justified = TRUE
                                )
                            ),
                            column(
                                3,
                                conditionalPanel(
                                    condition = sprintf(
                                        "input['%s'] == 'asinh'",
                                        ns("protein_preprocess_normMethod")
                                    ),
                                    numericInput(
                                        ns("protein_preprocess_asinhCofactor"),
                                        "Cofactor",
                                        value = curr_asinh_cofactor,
                                        min = 1
                                    )
                                )
                            ),
                            column(
                                4,
                                div(
                                    style = "margin-top: 24px;",
                                    actionBttn(
                                        inputId = ns("protein_preprocess_run"),
                                        label = "Run Normalization & PCA",
                                        color = "primary",
                                        style = "stretch",
                                        block = TRUE
                                    )
                                )
                            )
                        ),
                        br(),
                        accordion(
                            id = ns("acc_ptn"),
                            open = open_panels,
                            accordion_panel(
                                "Protein abundance",
                                radioGroupButtons(
                                    inputId = ns("abundance_view"),
                                    label = NULL,
                                    choices = c(
                                        "Ridge plot" = "ridge",
                                        "Heatmap (z-score)" = "heatmap"
                                    ),
                                    selected = curr_view,
                                    size = "sm"
                                ),
                                conditionalPanel(
                                    condition = sprintf(
                                        "input['%s'] == 'ridge'",
                                        ns("abundance_view")
                                    ),
                                    shinyWidgets::pickerInput(
                                        inputId = ns("ridge_markers"),
                                        label = "Markers shown",
                                        choices = all_markers,
                                        selected = curr_ridge_markers,
                                        multiple = TRUE,
                                        options = shinyWidgets::pickerOptions(
                                            actionsBox = TRUE,
                                            liveSearch = TRUE,
                                            selectedTextFormat = "count > 4"
                                        )
                                    ),
                                    fluidRow(uiOutput(ns("protein_ridge_container")))
                                ),
                                conditionalPanel(
                                    condition = sprintf(
                                        "input['%s'] == 'heatmap'",
                                        ns("abundance_view")
                                    ),
                                    mod_protein_heatmap_ui(
                                        ns("abundance_heatmap"),
                                        current = heatmap_state,
                                        compass = has_compass(ScIGMA_data)
                                    )
                                )
                            ),
                            accordion_panel(
                                "Protein bar plot",
                                fluidRow(plotlyOutput(
                                    outputId = ns("protein_bar")
                                ))
                            )
                        )
                    ),
                    nav_panel(
                        title = "scADT-seq Gating",
                        value = "tab_biplot",
                        fluidRow(
                            column(
                                3,
                                bslib::card(
                                    area = "sidebar",
                                    h3("Controls"),
                                    selectInput(
                                        ns("xvar"),
                                        "X-axis",
                                        choices = rownames(ScIGMA_data$mae[[
                                            "proteins"
                                        ]])
                                    ),
                                    selectInput(
                                        ns("yvar"),
                                        "Y-axis",
                                        choices = rownames(ScIGMA_data$mae[[
                                            "proteins"
                                        ]])
                                    ),
                                    checkboxInput(
                                        ns("logx"),
                                        "Log X",
                                        FALSE
                                    ),
                                    checkboxInput(
                                        ns("logy"),
                                        "Log Y",
                                        FALSE
                                    ),
                                    selectInput(
                                        ns("color_genotype"),
                                        "Color by Genotype",

                                        choices = c(
                                            "None",
                                            levels(ScIGMA_data$dna.clones)
                                        )
                                    ),
                                    # Where the genotypes come from is known once COMPASS has run
                                    if (has_compass(ScIGMA_data)) {
                                        checkboxInput(
                                            ns("biplot_show_origin"),
                                            "Show the native share of each clone",
                                            TRUE
                                        )
                                    },
                                    native_support_ui(
                                        ns,
                                        ScIGMA_data,
                                        slider_id = "biplot_min_native_pct",
                                        mode_id = "biplot_below_native",
                                        value = shiny::isolate(input$biplot_min_native_pct),
                                        mode = shiny::isolate(input$biplot_below_native),
                                        help = "Applies to the clones coloured above."
                                    ),
                                    hr(),
                                    h4("Gating"),
                                    textInput(
                                        ns("subset_name"),
                                        "Gate name",
                                        placeholder = "ex: Gate A"
                                    ),
                                    actionButton(
                                        ns("mk_subset"),
                                        "Create sub-sample",
                                        class = "btn-primary"
                                    ),
                                    verbatimTextOutput(ns("selection_info"))
                                )
                            ),
                            # 2. Visualization (Bi-plot)
                            column(
                                6,
                                bslib::card(uiOutput(ns("biplot_container")))
                            ),
                            # 3. Tree navigation
                            column(
                                3,
                                bslib::card(
                                    area = "subsets",
                                    h3("Sub-samples"),
                                    uiOutput(ns("subsets_ui")),
                                    hr(),
                                    actionButton(
                                        ns("save_to_r6"),
                                        "Save for further analysis",
                                        class = "btn-success",
                                        style = "margin-bottom: 10px; width: 100%;"
                                    ),
                                    actionButton(
                                        ns("reset_root"),
                                        "Reset root",
                                        class = "btn-warning"
                                    )
                                )
                            )
                        )
                    ),
                    nav_panel(
                        title = "UMAP",
                        value = "tab_umap",
                        accordion(
                            id = ns("umap_accordion_main"),
                            accordion_panel(
                                "Built UMAP model",
                                fluidRow(
                                    column(
                                        3,
                                        tagList(
                                            bslib::card(
                                                area = "umap_accordion_first",
                                                h3("UMAP parameters"),
                                                shinyWidgets::pickerInput(
                                                    inputId = ns(
                                                        "umap_features"
                                                    ),
                                                    label = "Protein markers",
                                                    choices = rownames(ScIGMA_data$mae[[
                                                        "proteins"
                                                    ]]),
                                                    selected = curr_features,
                                                    multiple = TRUE,
                                                    options = shinyWidgets::pickerOptions(
                                                        actionsBox = TRUE,
                                                        liveSearch = TRUE,
                                                        size = 10,
                                                        `selected-text-format` = "count > 3"
                                                    )
                                                ),
                                                numericInput(
                                                    ns("n_neighbors"),
                                                    "Neighbors",
                                                    value = curr_n_neighbors,
                                                    min = 5,
                                                    max = 100
                                                ),
                                                numericInput(
                                                    ns("min_dist"),
                                                    "Distance Min",
                                                    value = curr_min_dist,
                                                    min = 0.01,
                                                    max = 1.0,
                                                    step = 0.1
                                                ),
                                                hr(),
                                                actionBttn(
                                                    inputId = ns(
                                                        "run_umap_btn"
                                                    ),
                                                    label = "Run UMAP",
                                                    style = "unite",
                                                    color = "primary"
                                                ),
                                                helpText(
                                                    "The calculation may take a few seconds."
                                                ),
                                                uiOutput(ns(
                                                    "umap_evaluation_panel"
                                                )),
                                                hr(),
                                                downloadButton(
                                                    outputId = ns(
                                                        "protein_umap_download_bttn"
                                                    ),
                                                    label = "Download UMAP in high resolution."
                                                )
                                            )
                                        )
                                    ),
                                    column(
                                        9,
                                        bslib::card(
                                            area = "main",
                                            h3("2D Projection"),
                                            plotlyOutput(
                                                ns("umap_plot_build"),
                                                height = "600px"
                                            )
                                        )
                                    )
                                )
                            ),
                            accordion_panel(
                                "Markers expression",
                                if (umap_ready) {
                                    uiOutput(ns("markers_umap_panel_ui"))
                                } else {
                                    fluidRow(h3(
                                        "Please compute UMAP first",
                                        style = "text-align: center; color: #7f8c8d; margin-top: 20px;"
                                    ))
                                }
                            ),
                            accordion_panel(
                                "scADT-seq Gating",
                                if (umap_ready) {
                                    uiOutput(ns("biplotClones_umap_panel_ui"))
                                } else {
                                    fluidRow(h3(
                                        "Please compute UMAP first",
                                        style = "text-align: center; color: #7f8c8d; margin-top: 20px;"
                                    ))
                                }
                            ),
                            accordion_panel(
                                "Unsupervised clustering",
                                if (umap_ready) {
                                    fluidRow(
                                        column(
                                            3,
                                            tagList(
                                                bslib::card(
                                                    area = "sidebar",
                                                    h3("Clustering parameters"),
                                                    numericInput(
                                                        ns(
                                                            "umap_clust_resolution"
                                                        ),
                                                        "Resolution",
                                                        value = 0.15,
                                                        min = 0.01,
                                                        max = 5
                                                    ),
                                                    hr(),
                                                    actionButton(
                                                        ns("find_clusters_btn"),
                                                        "Find clusters",
                                                        class = "btn-primary",
                                                        width = "100%"
                                                    )
                                                )
                                            )
                                        ),
                                        column(
                                            9,
                                            bslib::card(
                                                area = "main",
                                                h3("2D Projection"),
                                                plotlyOutput(
                                                    ns("umap_clustering_plot"),
                                                    height = "600px"
                                                )
                                            )
                                        )
                                    )
                                } else {
                                    fluidRow(h3(
                                        "Please compute UMAP first",
                                        style = "text-align: center; color: #7f8c8d; margin-top: 20px;"
                                    ))
                                }
                            )
                        )
                    )
                )
            }
        })

        observeEvent(input$protein_preprocess_run, {
            req(ScIGMA_data$mae)

            prot_norm_method <- input$protein_preprocess_normMethod
            asinh_cofactor <- input$protein_preprocess_asinhCofactor
            req(prot_norm_method)

            w <- Waiter$new(
                html = step_progress_html(0L, protein_pca_steps, "Starting"),
                color = "rgba(255, 255, 255, 0.5)"
            )

            # The waiter says which step runs; a failure is reported in a
            # notification instead of ending the session
            result <- scigma_run_step(w, "Protein normalization", {
                message("Preprocessing protein data ...")
                started <- Sys.time()

                safe_rownames <- sanitize_protein_markers(rownames(ScIGMA_data$mae[[
                    "proteins"
                ]]))
                rownames(ScIGMA_data$mae[["proteins"]]) <- safe_rownames

                seurat <- protein_run_pca(
                    ScIGMA_data,
                    norm_method = prot_norm_method,
                    asinh_cofactor = ifelse(
                        is.null(asinh_cofactor),
                        5,
                        asinh_cofactor
                    ),
                    progress = function(step, n_steps, label) {
                        w$update(html = step_progress_html(step, n_steps, label))
                    }
                )
                list(
                    seurat = seurat,
                    seconds = as.numeric(difftime(
                        Sys.time(),
                        started,
                        units = "secs"
                    ))
                )
            })
            req(!is.null(result))

            ScIGMA_data$seurat_object <- result$seurat
            pca <- result$seurat@reductions$pca
            record_analysis_step(ScIGMA_data, "protein_normalization", list(
                function_called = "protein_run_pca",
                method_requested = prot_norm_method,
                method_used = S4Vectors::metadata(ScIGMA_data$mae)$protein_normalize_method,
                asinh_cofactor = if (identical(tolower(prot_norm_method), "asinh")) ifelse(is.null(asinh_cofactor), 5, asinh_cofactor) else NULL,
                seed = ScIGMA_data$seed_log[["Protein PCA"]],
                pca = "exact SVD (Seurat::RunPCA approx = FALSE, center = FALSE) of the scaled markers",
                n_pcs = if (is.null(pca)) NULL else ncol(pca@cell.embeddings),
                n_cells = ncol(result$seurat),
                markers = as.list(rownames(result$seurat))
            ))

            if (!is.null(ScIGMA_data$seurat_object@reductions$umap)) {
                ScIGMA_data$seurat_object@reductions$umap <- NULL
            }

            n_cells_current <- ncol(SummarizedExperiment::assay(
                ScIGMA_data$mae[["proteins"]],
                ifelse(
                    "normalized" %in%
                        SummarizedExperiment::assayNames(ScIGMA_data$mae[[
                            "proteins"
                        ]]),
                    "normalized",
                    "counts"
                )
            ))

            # Reset local state
            r_state$subsets <- list(root = seq_len(n_cells_current))
            r_state$subset_meta <- list(
                root = list(name = "All", parent = NA, depth = 0)
            )
            r_state$current_view <- "root"
            r_state$temp_selection <- NULL

            # What was done (the method actually applied, cells left out) and where
            # to see it: the abundance panel is open in the rebuilt interface
            run_summary <- protein_run_summary(
                ScIGMA_data,
                prot_norm_method,
                result$seurat,
                result$seconds
            )
            shiny::showNotification(
                run_summary$text,
                type = if (run_summary$fallback) "warning" else "message",
                duration = if (run_summary$fallback) 15 else 8
            )

            open_abundance(TRUE)
            trigger("protein_normalized")
            trigger("umap_computed")
        })

        # Reset UMAP UI when normalization method changes
        observeEvent(
            input$protein_preprocess_normMethod,
            {
                req(ScIGMA_data$mae[["proteins"]])
                shinyWidgets::updatePickerInput(
                    session = session,
                    inputId = "umap_features",
                    selected = rownames(ScIGMA_data$mae[["proteins"]])
                )
                updateNumericInput(session, "n_neighbors", value = 15)
                updateNumericInput(session, "min_dist", value = 0.2)
            },
            ignoreInit = TRUE
        )
        # 1. Initialization & State (Bi-plot Logic)

        # State: Stores indices (pointers) only. Zero data duplication.
        r_state <- reactiveValues(
            subsets = list(),
            subset_meta = list(),
            current_view = "root",
            temp_selection = NULL
        )

        # Subsets whose navigation link already has an observer. Kept in an
        # environment so that the observers can update it.
        listeners <- new.env(parent = emptyenv())
        listeners$ids <- character(0)

        # Initialize Inputs & Root Gate from R6 Object
        observeEvent(
            list(
                watch("dataLoaded"),
                watch("dnaVariant_filtered"),
                watch("compass_completed"),
                input$reset_root
            ),
            {
                req(ScIGMA_data$mae)

                if (!("proteins" %in% names(ScIGMA_data$mae))) {
                    return()
                }

                assay_to_use_state <- ifelse(
                    "normalized" %in%
                        SummarizedExperiment::assayNames(ScIGMA_data$mae[[
                            "proteins"
                        ]]),
                    "normalized",
                    "counts"
                )
                n_cells_current <- ncol(SummarizedExperiment::assay(
                    ScIGMA_data$mae[["proteins"]],
                    assay_to_use_state
                ))

                r_state$subsets <- list()
                r_state$subsets[["root"]] <- seq_len(n_cells_current)

                r_state$subset_meta <- list()
                r_state$subset_meta[["root"]] <- list(
                    name = "All",
                    parent = NA,
                    depth = 0
                )

                r_state$current_view <- "root"
                r_state$temp_selection <- NULL

                listeners$ids <- character(0)

                updateSelectInput(
                    session = session,
                    inputId = "protein_umap_markers",
                    choices = c(
                        "None",
                        rownames(ScIGMA_data$mae[["proteins"]])
                    ),
                    selected = "None"
                )
            },
            ignoreInit = FALSE
        )

        # 2. Bi-plot Rendering (Optimized)

        # Container output to ensure correct sizing
        output$biplot_container <- renderUI({
            plotlyOutput(ns("biplot"), height = "600px")
        })

        shiny::observeEvent(
            list(
                watch("dnaVariant_selected"),
                watch("dna_clones_renamed"),
                watch("compass_completed")
            ),
            {
                shiny::req(ScIGMA_data$dna.clones)

                current_clones <- unique(as.character(ScIGMA_data$dna.clones))

                current_clones <- setdiff(
                    current_clones,
                    c("Missing", "Missing/ADO", "small", "NA", "Unknown")
                )

                # 3. Clean sorting
                current_clones <- sort(current_clones)

                shiny::updateSelectInput(
                    session = session,
                    inputId = "color_genotype",
                    choices = c("None", current_clones)
                )
            },
            ignoreInit = TRUE
        )

        output$biplot <- renderPlotly({
            req(input$xvar, input$yvar, r_state$current_view)

            current_indices <- r_state$subsets[[r_state$current_view]]
            assay_to_use <- ifelse(
                "normalized" %in%
                    SummarizedExperiment::assayNames(ScIGMA_data$mae[[
                        "proteins"
                    ]]),
                "normalized",
                "counts"
            )

            raw_x <- SummarizedExperiment::assay(
                ScIGMA_data$mae[["proteins"]],
                assay_to_use
            )[input$xvar, current_indices]
            raw_y <- SummarizedExperiment::assay(
                ScIGMA_data$mae[["proteins"]],
                assay_to_use
            )[input$yvar, current_indices]

            plot_df <- data.frame(
                x = raw_x,
                y = raw_y,
                custom_id = current_indices
            )

            if (input$logx) {
                plot_df$x <- log1p(plot_df$x)
            }
            if (input$logy) {
                plot_df$y <- log1p(plot_df$y)
            }

            color_formula <- NULL
            color_palette <- NULL
            marker_config <- list(size = 5, opacity = 0.8, color = "#2c3e50")
            threshold_note <- NULL

            if (
                !is.null(input$color_genotype) && input$color_genotype != "None"
            ) {
                below_threshold <- native_mode_value(input$biplot_below_native)
                restriction <- restrict_clones_by_native_support(
                    ScIGMA_data,
                    ScIGMA_data$dna.clones,
                    use_compass = TRUE,
                    native_pct_value(input$biplot_min_native_pct),
                    below_threshold
                )
                if (!is.null(native_support_message(restriction))) {
                    shiny::validate(native_support_message(restriction))
                }
                if (restriction$active && identical(below_threshold, "remove")) {
                    plot_df <- plot_df[!rownames(plot_df) %in% restriction$below, , drop = FALSE]
                }
                plot_df$Genotype <- as.character(restriction$kept[rownames(
                    plot_df
                )])

                plot_df$Genotype <- ifelse(
                    plot_df$Genotype %in% input$color_genotype,
                    plot_df$Genotype,
                    "Other"
                )

                # The clones with their size and their share of native genotype calls
                clone_labels <- clone_support_labels(
                    ScIGMA_data,
                    restriction$kept,
                    use_compass = TRUE,
                    show_origin = !isFALSE(input$biplot_show_origin)
                )
                shown_labels <- ifelse(
                    input$color_genotype %in% names(clone_labels),
                    clone_labels[input$color_genotype],
                    input$color_genotype
                )
                plot_df$Genotype <- ifelse(
                    plot_df$Genotype %in% input$color_genotype,
                    shown_labels[match(plot_df$Genotype, input$color_genotype)],
                    plot_df$Genotype
                )

                # The cells below the threshold of native support, in grey
                grey_label <- native_threshold_label(restriction)
                greyed <- restriction$active &
                    identical(below_threshold, "grey") &
                    rownames(plot_df) %in% restriction$below
                plot_df$Genotype[greyed] <- grey_label
                threshold_note <- native_threshold_note(restriction)

                # 3. Factorial locking (Z-Indexing): By placing "Other" first, Plotly will draw the gray points in the background
                plot_df$Genotype <- factor(
                    plot_df$Genotype,
                    levels = c("Other", unname(shown_labels), if (any(greyed)) grey_label)
                )
                plot_df <- plot_df[order(plot_df$Genotype), ]

                color_formula <- ~Genotype

                color_palette <- c(
                    relabel_clone_colors(ScIGMA_data$dna_clone_colors, clone_labels),
                    "Other" = "#e0e0e033",
                    if (any(greyed)) stats::setNames(below_native_colour, grey_label)
                )

                marker_config <- list(size = 5)
            }

            plotly::plot_ly(
                data = plot_df,
                x = ~x,
                y = ~y,
                key = ~custom_id,
                color = color_formula,
                colors = color_palette,
                type = "scattergl",
                mode = "markers",
                source = ns("gating_plot"),
                marker = marker_config
            ) %>%
                plotly::layout(
                    title = list(
                        text = paste0(
                            "<b>Gate:</b> ",
                            r_state$subset_meta[[r_state$current_view]]$name,
                            if (!is.null(threshold_note)) {
                                paste0("<br><sup>", threshold_note, "</sup>")
                            }
                        ),
                        font = list(family = "Arial", size = 18)
                    ),
                    plot_bgcolor = "white",
                    paper_bgcolor = "white",
                    xaxis = c(
                        list(
                            title = paste("<b>", input$xvar, "</b>"),
                            range = list(min(plot_df$x), max(plot_df$x))
                        ),
                        prism_axis_style
                    ),
                    yaxis = c(
                        list(
                            title = paste("<b>", input$yvar, "</b>"),
                            range = list(min(plot_df$y), max(plot_df$y))
                        ),
                        prism_axis_style
                    ),
                    dragmode = "lasso",
                    legend = list(title = list(text = "<b>Genotype</b>")),
                    margin = list(l = 60, r = 30, b = 60, t = if (is.null(threshold_note)) 50 else 70)
                ) %>%
                plotly::config(displaylogo = FALSE) %>%
                plotly::event_register("plotly_selected")
        })

        # 3. Selection & Gating Logic

        # Listener
        observeEvent(
            # plotly warns while the gating plot is not drawn yet (its event is
            # registered when it is)
            muffle_conditions(
                event_data("plotly_selected", source = ns("gating_plot")),
                warnings = "is not registered"
            ),
            {
                sel <- muffle_conditions(
                    event_data("plotly_selected", source = ns("gating_plot")),
                    warnings = "is not registered"
                )

                # 1. Absolute shield: Intercept NULL, list(), and empty dataframes
                if (
                    is.null(sel) ||
                        length(sel) == 0 ||
                        (is.data.frame(sel) && nrow(sel) == 0)
                ) {
                    r_state$temp_selection <- NULL
                    return()
                }

                # 2. Extraction cascade
                extracted_indices <- NULL
                if ("customdata" %in% colnames(sel)) {
                    extracted_indices <- as.numeric(sel$customdata)
                } else if ("key" %in% colnames(sel)) {
                    extracted_indices <- as.numeric(sel$key)
                } else if ("pointNumber" %in% colnames(sel)) {
                    current_indices <- r_state$subsets[[r_state$current_view]]
                    extracted_indices <- current_indices[
                        as.numeric(sel$pointNumber) + 1
                    ]
                }

                if (!is.null(extracted_indices)) {
                    valid_indices <- extracted_indices[
                        !is.na(extracted_indices)
                    ]

                    if (length(valid_indices) > 0) {
                        r_state$temp_selection <- valid_indices
                    } else {
                        r_state$temp_selection <- NULL
                    }
                } else {
                    r_state$temp_selection <- NULL
                }
            },
            ignoreNULL = FALSE,
            ignoreInit = TRUE
        )

        # Feedback Info
        output$selection_info <- renderText({
            req(r_state$temp_selection)
            n <- length(r_state$temp_selection)
            parent_n <- length(r_state$subsets[[r_state$current_view]])
            pct <- round(n / parent_n * 100, 1)
            paste0("Selection: ", n, " (", pct, "%)")
        })

        # Create Subset
        observeEvent(input$mk_subset, {
            req(r_state$temp_selection)

            new_id <- paste0("sub_", as.numeric(Sys.time()))

            safe_name <- sanitize_gate_name(input$subset_name)

            if (safe_name == "") {
                safe_name <- paste0("Gate_", length(r_state$subsets))
            }

            # Save Indices & Meta
            r_state$subsets[[new_id]] <- r_state$temp_selection

            parent_id <- r_state$current_view
            # The axes on which the gate was drawn: the reproducibility archive reports them
            r_state$subset_meta[[new_id]] <- list(
                name = safe_name,
                parent = parent_id,
                depth = r_state$subset_meta[[parent_id]]$depth + 1,
                x_marker = input$xvar,
                y_marker = input$yvar,
                log_x = isTRUE(input$logx),
                log_y = isTRUE(input$logy),
                assay = if ("normalized" %in% SummarizedExperiment::assayNames(ScIGMA_data$mae[["proteins"]])) "normalized" else "counts"
            )

            # Update View
            r_state$current_view <- new_id
            r_state$temp_selection <- NULL
            updateTextInput(session, "subset_name", value = "")
        })

        # 4. Navigation Tree

        output$subsets_ui <- renderUI({
            req(length(r_state$subset_meta) > 0)
            meta_list <- r_state$subset_meta

            build_tree_ui <- function(node_id) {
                meta <- meta_list[[node_id]]
                indent <- meta$depth * 15

                style_str <- paste0(
                    "margin-left:",
                    indent,
                    "px; ",
                    "display: block; padding: 2px 0; ",
                    if (node_id == r_state$current_view) {
                        "font-weight:bold; color:#007bff;"
                    } else {
                        "color:#333;"
                    }
                )

                # 1. Render parent node
                current_ui <- div(
                    actionLink(
                        ns(paste0("go_", node_id)),
                        label = meta$name,
                        style = style_str
                    )
                )

                children_ids <- names(meta_list)[vapply(
                    meta_list,
                    function(m) {
                        !is.na(m$parent) && m$parent == node_id
                    },
                    logical(1)
                )]

                if (length(children_ids) > 0) {
                    children_ui <- lapply(children_ids, build_tree_ui)
                    return(tagList(current_ui, do.call(tagList, children_ui)))
                } else {
                    return(current_ui)
                }
            }

            if ("root" %in% names(meta_list)) {
                return(build_tree_ui("root"))
            } else {
                return(NULL)
            }
        })

        # Tree Navigation Logic
        observe({
            sids <- names(r_state$subsets)

            new_sids <- setdiff(sids, listeners$ids)

            lapply(new_sids, function(sid) {
                # Remove once = TRUE. Click is persistent.
                observeEvent(
                    input[[paste0("go_", sid)]],
                    {
                        r_state$current_view <- sid
                        r_state$temp_selection <- NULL
                    },
                    ignoreInit = TRUE
                )
            })

            if (length(new_sids) > 0) {
                listeners$ids <- c(listeners$ids, new_sids)
            }
        })

        # Heatmap of the z-scored abundance per DNA clone, next to the ridge plot
        mod_protein_heatmap_server("abundance_heatmap", ScIGMA_data)

        # Ridge plot of the selected markers (the first 20 by default); its height follows their number
        ridge_markers <- reactive({
            watch("dnaVariant_filtered")
            watch("protein_normalized")
            req(ScIGMA_data$mae[["proteins"]])
            available <- rownames(ScIGMA_data$mae[["proteins"]])
            ridge_plot_markers(available, intersect(input$ridge_markers, available))
        })
        output$protein_ridge_container <- renderUI({
            plotlyOutput(
                outputId = ns("protein_ridge"),
                height = paste0(ridge_plot_height(length(ridge_markers())), "px")
            )
        })
        output$protein_ridge <- renderPlotly({
            render_protein_ridge_plot(obj = ScIGMA_data, markers = ridge_markers())
        })

        # --- 6. PERSISTENCE LOGIC (R6 Bridge) ---

        observeEvent(input$save_to_r6, {
            req(ScIGMA_data)

            if (length(r_state$subsets) <= 1) {
                showNotification(
                    "No sub-population created to save.",
                    type = "warning"
                )
                return()
            }

            # The barcodes as well: the indices hold only for the cells of the object at that time
            gate_cells <- colnames(SummarizedExperiment::assay(ScIGMA_data$mae[["proteins"]], 1L))
            ScIGMA_data$protein_gating_tree <- list(
                "gates_list" = r_state$subsets,
                "meta_list" = r_state$subset_meta,
                "barcodes_list" = lapply(r_state$subsets, function(i) gate_cells[i])
            )
            record_analysis_step(ScIGMA_data, "gating", list(
                method = "manual gates drawn on the protein biplot (lasso or box selection); cells in gates.csv and gate_cells.csv",
                gates = unname(lapply(names(r_state$subset_meta), function(id) {
                    meta <- r_state$subset_meta[[id]]
                    c(meta[intersect(names(meta), c("name", "x_marker", "y_marker", "log_x", "log_y", "assay"))],
                      list(parent = if (is.na(meta$parent)) NULL else r_state$subset_meta[[meta$parent]]$name,
                           n_cells = length(r_state$subsets[[id]])))
                }))
            ))

            showNotification(
                paste(
                    "Success !",
                    length(r_state$subsets),
                    "populations saved."
                ),
                type = "message"
            )

            trigger("gating_updated")
        })

        # 5. UMAP Calculation

        observeEvent(input$run_umap_btn, {
            gargoyle::trigger("launch_umap")
        })

        observe({
            watch("launch_umap")

            w <- waiter::Waiter$new(
                html = waiter::spin_loaders(1, color = "black"),
                color = "rgba(255, 255, 255, 0.5)"
            )
            w$show()

            n_neighbors <- isolate(input$n_neighbors)
            min_dist <- isolate(input$min_dist)

            umap_features <- isolate(input$umap_features)

            req(ScIGMA_data$mae[["proteins"]])

            if (is.null(umap_features) || length(umap_features) < 3) {
                shiny::showNotification(
                    "Please select at least 3 protein markers to build a UMAP model.",
                    type = "error"
                )
                w$hide()
                return()
            }

            message("Computing UMAP...")

            umap_seed <- scigma_seed()
            scigma_log_seed("UMAP", umap_seed, ScIGMA_data)
            ScIGMA_data$seurat_object <- Seurat::RunUMAP(
                ScIGMA_data$seurat_object,
                features = umap_features,
                min.dist = min_dist,
                n.neighbors = n_neighbors,
                seed.use = umap_seed
            )

            message(
                "Computing rigorous UMAP metrics against raw normalized data..."
            )

            assay_to_use <- ifelse(
                "normalized" %in%
                    SummarizedExperiment::assayNames(ScIGMA_data$mae[[
                        "proteins"
                    ]]),
                "normalized",
                "counts"
            )

            true_ground_truth_mat <- t(SummarizedExperiment::assay(
                ScIGMA_data$mae[["proteins"]],
                assay_to_use
            )[umap_features, , drop = FALSE])
            umap_mat <- ScIGMA_data$seurat_object@reductions$umap@cell.embeddings

            # Compute metrics triplet
            metrics <- compute_umap_metrics(
                high_dim_mat = true_ground_truth_mat,
                low_dim_mat = umap_mat,
                k = n_neighbors
            )

            ScIGMA_data$umaps$metrics <- list(
                trustworthiness = round(metrics$trustworthiness * 100, 1),
                continuity = round(metrics$continuity * 100, 1),
                spearman = round(metrics$global_spearman, 3)
            )

            record_analysis_step(ScIGMA_data, "umap", list(
                function_called = "Seurat::RunUMAP",
                features = as.list(umap_features),
                n_neighbors = n_neighbors,
                min_dist = min_dist,
                seed = umap_seed,
                other_arguments = "Seurat defaults (metric cosine, umap.method uwot)",
                quality = ScIGMA_data$umaps$metrics
            ))
            w$hide()
            gargoyle::trigger("umap_computed")
            message("UMAP computation and evaluations finished.")
        }) |>
            shiny::bindEvent(input$run_umap_btn)

        # Render dynamic score panel (Radar Plot)
        output$umap_evaluation_panel <- renderUI({
            watch("umap_computed")
            req(ScIGMA_data$umaps$metrics)

            div(
                style = "margin-top: 15px; padding: 5px; background-color: #f8f9fa; border-radius: 5px; border: 1px solid #dee2e6;",
                plotlyOutput(ns("umap_radar_plot"), height = "280px")
            )
        })

        output$umap_radar_plot <- renderPlotly({
            watch("umap_computed")
            req(ScIGMA_data$umaps$metrics)

            metrics <- ScIGMA_data$umaps$metrics

            spearman_scaled <- max(0, metrics$spearman * 100)

            r_values <- c(
                metrics$trustworthiness,
                metrics$continuity,
                spearman_scaled,
                metrics$trustworthiness
            )

            theta_labels <- c(
                "<b>Local</b><br>(Trustworthiness)",
                "<b>Structure</b><br>(Continuity)",
                "<b>Global</b><br>(Topology)",
                "<b>Local</b><br>(Trustworthiness)"
            )

            plot_ly(
                type = "scatterpolar",
                r = r_values,
                theta = theta_labels,
                fill = "toself",
                fillcolor = "rgba(41, 128, 185, 0.3)",
                line = list(color = "#2c3e50", width = 2),
                marker = list(color = "#e74c3c", size = 6)
            ) %>%
                layout(
                    polar = list(
                        radialaxis = list(
                            visible = TRUE,
                            range = c(0, 100),
                            tickfont = list(
                                family = "Arial",
                                size = 10,
                                color = "black"
                            ),
                            gridcolor = "#e0e0e0",
                            linecolor = "black"
                        ),
                        angularaxis = list(
                            tickfont = list(
                                family = "Arial",
                                size = 11,
                                color = "black"
                            ),
                            linecolor = "black"
                        )
                    ),
                    margin = list(t = 40, b = 20, l = 40, r = 40),
                    paper_bgcolor = "rgba(0,0,0,0)", # Fond transparent
                    plot_bgcolor = "rgba(0,0,0,0)",
                    showlegend = FALSE,
                    title = list(
                        text = "<b>Model Fidelity (%)</b>",
                        font = list(
                            family = "Arial",
                            size = 14,
                            color = "black"
                        ),
                        y = 0.95
                    )
                ) %>%
                config(displaylogo = FALSE, displayModeBar = FALSE)
        })

        # render UMAP without clustering
        observeEvent(
            {
                watch("umap_computed")
            },
            {
                req(ScIGMA_data$seurat_object)
                req("umap" %in% names(ScIGMA_data$seurat_object@reductions))
                umap_cluster <- ScIGMA_data$seurat_object@reductions$umap@cell.embeddings |>
                    as.data.frame()
                umap_cluster$barcode <- rownames(umap_cluster)

                assay_to_use <- ifelse(
                    "normalized" %in%
                        SummarizedExperiment::assayNames(ScIGMA_data$mae[[
                            "proteins"
                        ]]),
                    "normalized",
                    "counts"
                )

                mat <- t(SummarizedExperiment::assay(
                    ScIGMA_data$mae[["proteins"]],
                    assay_to_use
                ))
                mat <- mat[umap_cluster$barcode, , drop = FALSE]

                ptn_names <- colnames(mat)
                n_top <- min(3, ncol(mat))

                top_strings <- apply(mat, 1, function(x) {
                    idx <- order(x, decreasing = TRUE)[seq_len(n_top)]
                    paste(
                        paste0(
                            "<b>",
                            seq_len(n_top),
                            ". ",
                            ptn_names[idx],
                            "</b>: ",
                            round(x[idx], 2)
                        ),
                        collapse = "<br>"
                    )
                })

                umap_cluster$hover_info <- paste0(
                    "<b>--- Top Expression ---</b><br>",
                    top_strings
                )

                ScIGMA_data$umaps$umap_protein_general <- umap_cluster |>
                    ggplot(aes(x = umap_1, y = umap_2)) +
                    geom_point(size = umap_point_size(1.5), color = "#2c3e50", alpha = 0.8) +
                    xlab("UMAP 1") +
                    ylab("UMAP 2") +
                    ggprism::theme_prism(base_size = 14, base_fontface = "bold")

                # Interactive version (Plotly)
                output$umap_plot_build <- renderPlotly({
                    p <- plot_ly(
                        data = umap_cluster,
                        x = ~umap_1,
                        y = ~umap_2,
                        type = "scattergl",
                        mode = "markers",
                        text = ~hover_info,
                        hoverinfo = "text",
                        marker = list(
                            size = umap_point_size(5),
                            opacity = 0.8,
                            color = "#2c3e50"
                        )
                    ) %>%
                        layout(
                            plot_bgcolor = "white",
                            paper_bgcolor = "white",
                            xaxis = list(visible = FALSE),
                            yaxis = list(visible = FALSE),
                            margin = list(l = 60, r = 30, b = 10, t = 30)
                        ) %>%
                        config(displaylogo = FALSE)
                    return(p)
                })
            },
            ignoreInit = TRUE
        )

        # Render Barplot for all proteins
        output$protein_bar <- renderPlotly({
            watch("dnaVariant_filtered")
            watch("protein_normalized")

            plot_protein_barplot(obj = ScIGMA_data)
        })

        # render UMAP with clustering
        observeEvent(
            {
                watch("umap_computed")
                input$find_clusters_btn
            },
            {
                clustering_resolution <- input$umap_clust_resolution
                # Compute umap
                if (is.null(ScIGMA_data$seurat_object@reductions$umap)) {
                    message("UMAP is missing, computing default UMAP") # TODO: display notification

                    fallback_seed <- scigma_seed()
                    ScIGMA_data$seurat_object <- RunUMAP(
                        ScIGMA_data$seurat_object,
                        dims = seq_len(nrow(ScIGMA_data$seurat_object) - 2),
                        min.dist = 0.15,
                        n.neighbors = 30,
                        future.seed = TRUE,
                        seed.use = fallback_seed
                    )
                    record_analysis_step(ScIGMA_data, "umap", list(
                        function_called = "Seurat::RunUMAP (default UMAP made before the clustering)",
                        dims = nrow(ScIGMA_data$seurat_object) - 2,
                        n_neighbors = 30,
                        min_dist = 0.15,
                        seed = fallback_seed
                    ))
                }
                # 1. Clustering via API wrapper
                ScIGMA_data <- run_protein_clustering(
                    obj = ScIGMA_data,
                    resolution = clustering_resolution
                )
                record_analysis_step(ScIGMA_data, "clustering", list(
                    function_called = "run_protein_clustering (Seurat::FindNeighbors then FindClusters)",
                    resolution = clustering_resolution,
                    seed = ScIGMA_data$seed_log[["Protein clustering"]],
                    neighbours = "shared nearest-neighbour graph on every PC (Seurat defaults: k.param 20, prune.SNN 1/15)",
                    algorithm = "Louvain (Seurat FindClusters algorithm 1)",
                    n_clusters = length(unique(ScIGMA_data$seurat_object$seurat_clusters))
                ))

                umap_cluster <- ScIGMA_data$seurat_object@reductions$umap@cell.embeddings |>
                    as.data.frame()
                umap_cluster$cluster <- ScIGMA_data$seurat_object$seurat_clusters[rownames(
                    umap_cluster
                )]

                # 2. Rendering
                output$umap_clustering_plot <- renderPlotly({
                    w <- Waiter$new(
                        id = ns("umap_clustering_plot"),
                        html = spin_3(),
                        color = transparent(0.5)
                    )
                    w$show()

                    n_clusters <- length(unique(umap_cluster$cluster))
                    pal <- viridis::viridis(n_clusters)

                    p <- plot_ly(
                        data = umap_cluster,
                        x = ~umap_1,
                        y = ~umap_2,
                        type = "scattergl",
                        mode = "markers",
                        color = ~cluster,
                        colors = pal,
                        marker = list(size = umap_point_size(5), opacity = 0.8)
                    ) %>%
                        layout(
                            plot_bgcolor = "white",
                            paper_bgcolor = "white",
                            xaxis = list(visible = FALSE),
                            yaxis = list(visible = FALSE),
                            legend = list(
                                title = list(
                                    text = "<b>Cluster</b>",
                                    font = list(
                                        family = "Arial",
                                        color = "black"
                                    )
                                ),
                                font = list(
                                    family = "Arial",
                                    size = 12,
                                    color = "black"
                                )
                            ),
                            margin = list(l = 60, r = 30, b = 10, t = 30)
                        ) %>%
                        config(displaylogo = FALSE)

                    w$hide()
                    return(p)
                })

                trigger("clusters_computed")
            },
            ignoreInit = TRUE
        )

        # Markers projection
        observeEvent(
            watch("umap_computed"),
            {
                req(ScIGMA_data$seurat_object)

                if (is.null(ScIGMA_data$seurat_object@reductions$umap)) {
                    output$markers_umap_panel_ui <- renderUI({
                        tagList(fluidRow(h2("Please compute UMAP first")))
                    })
                } else {
                    protein_names <- rownames(ScIGMA_data$mae[["proteins"]])

                    output$markers_umap_panel_ui <- renderUI({
                        fluidRow(
                            tagList(
                                column(
                                    3,
                                    bslib::card(
                                        area = "umap_marker_select",
                                        virtualSelectInput(
                                            inputId = ns(
                                                "protein_umap_markers"
                                            ),
                                            label = "Markers :",
                                            choices = protein_names,
                                            multiple = TRUE,
                                            width = "100%",
                                            dropboxWrapper = "body",
                                            selected = "None"
                                        ),
                                        hr(),
                                        actionBttn(
                                            inputId = ns(
                                                "protein_umap_markers_bttn"
                                            ),
                                            label = "Plot markers projections",
                                            style = "unite",
                                            color = "primary"
                                        ),
                                        hr(),
                                        downloadButton(
                                            outputId = ns(
                                                "protein_umap_markers_download_bttn"
                                            ),
                                            label = "Download UMAPs"
                                        )
                                    )
                                ),
                                column(
                                    9,
                                    plotOutput(
                                        ns("umap_plot_markers"),
                                        height = "600px"
                                    )
                                )
                            )
                        )
                    })
                }
            },
            ignoreInit = TRUE
        )

        # Biplot clones projection
        observeEvent(
            list(
                watch("umap_computed"),
                input$save_to_r6
            ),
            {
                req(ScIGMA_data$seurat_object)

                if (is.null(ScIGMA_data$seurat_object@reductions$umap)) {
                    output$biplotClones_umap_panel_ui <- renderUI({
                        tagList(fluidRow(h2("Please compute UMAP first")))
                    })
                    return()
                }
                gating_tree <- ScIGMA_data$protein_gating_tree
                if (
                    is.null(gating_tree) || length(gating_tree$meta_list) <= 1
                ) {
                    output$biplotClones_umap_panel_ui <- renderUI({
                        tagList(fluidRow(h4(
                            "No sub-samples saved yet. Please create and save gates in the scADT-seq Gating tab.",
                            style = "color:#7f8c8d; padding:20px;"
                        )))
                    })
                    return()
                }

                meta_list <- gating_tree$meta_list
                valid_ids <- setdiff(names(meta_list), "root")

                choices_list <- setNames(
                    valid_ids,
                    vapply(
                        valid_ids,
                        function(id) meta_list[[id]]$name,
                        character(1)
                    )
                )

                output$biplotClones_umap_panel_ui <- renderUI({
                    fluidRow(
                        tagList(
                            column(
                                3,
                                bslib::card(
                                    area = "umap_clone_select",
                                    virtualSelectInput(
                                        inputId = ns("umap_clones_to_project"),
                                        label = "Select sub-gates:",
                                        choices = choices_list,
                                        multiple = TRUE,
                                        width = "100%",
                                        dropboxWrapper = "body"
                                    ),
                                    hr(),
                                    actionBttn(
                                        inputId = ns("project_clones_btn"),
                                        label = "Project gates",
                                        style = "unite",
                                        color = "primary"
                                    ),
                                    helpText(
                                        "Child gates are automatically drawn on top of their parents."
                                    )
                                )
                            ),
                            column(
                                9,
                                plotlyOutput(
                                    ns("umap_plot_biplot_clones"),
                                    height = "600px"
                                )
                            )
                        )
                    )
                })
            },
            ignoreInit = TRUE
        )

        observeEvent(input$project_clones_btn, {
            req(ScIGMA_data$seurat_object@reductions$umap)
            req(input$umap_clones_to_project)

            selected_ids <- input$umap_clones_to_project
            gates_list <- ScIGMA_data$protein_gating_tree$gates_list
            meta_list <- ScIGMA_data$protein_gating_tree$meta_list
            all_cell_barcodes <- colnames(ScIGMA_data$mae[["proteins"]])

            # Extract UMAP
            req("umap" %in% names(ScIGMA_data$seurat_object@reductions))
            umap_df <- ScIGMA_data$seurat_object@reductions$umap@cell.embeddings |>
                as.data.frame()
            umap_df$barcode <- rownames(umap_df)
            umap_df$Clone <- "Background"

            # 1. Sort by depth (Depth-First)
            depths <- vapply(
                selected_ids,
                function(id) meta_list[[id]]$depth,
                numeric(1)
            )
            ordered_ids <- selected_ids[order(depths)]

            for (sid in ordered_ids) {
                cell_indices <- gates_list[[sid]]
                cell_barcodes <- all_cell_barcodes[cell_indices]
                valid_barcodes <- intersect(cell_barcodes, umap_df$barcode)

                clone_name <- meta_list[[sid]]$name
                umap_df[valid_barcodes, "Clone"] <- clone_name
            }

            clone_levels <- c(
                "Background",
                vapply(
                    ordered_ids,
                    function(id) meta_list[[id]]$name,
                    character(1)
                )
            )
            umap_df$Clone <- factor(
                umap_df$Clone,
                levels = unique(clone_levels)
            )
            umap_df <- umap_df[order(umap_df$Clone), ]

            n_clones <- length(unique(clone_levels)) - 1
            pal <- if (n_clones > 0) scales::hue_pal()(n_clones) else c()
            color_map <- setNames(c("#e0e0e0", pal), unique(clone_levels))

            # 5. WebGL rendering
            p <- plot_ly(
                data = umap_df,
                x = ~umap_1,
                y = ~umap_2,
                color = ~Clone,
                colors = color_map,
                type = "scattergl",
                mode = "markers",
                marker = list(size = umap_point_size(5), opacity = 0.8),
                text = ~ paste("<b>Gate:</b>", Clone),
                hoverinfo = "text"
            ) %>%
                layout(
                    plot_bgcolor = "white",
                    paper_bgcolor = "white",
                    xaxis = list(visible = FALSE),
                    yaxis = list(visible = FALSE),
                    legend = list(
                        title = list(
                            text = "<b>Sub-gates</b>",
                            font = list(family = "Arial", color = "black")
                        ),
                        font = list(
                            family = "Arial",
                            size = 12,
                            color = "black"
                        )
                    ),
                    margin = list(l = 60, r = 30, b = 10, t = 30)
                ) %>%
                config(displaylogo = FALSE)

            output$umap_plot_biplot_clones <- renderPlotly({
                p
            })
        })

        # Protein markers
        observeEvent(
            input$protein_umap_markers_bttn,
            {
                req(input$protein_umap_markers)
                umap_marker_choice <- input$protein_umap_markers

                # Extract UMAP base
                req("umap" %in% names(ScIGMA_data$seurat_object@reductions))

                if (
                    length(umap_marker_choice) == 0 ||
                        "None" %in% umap_marker_choice
                ) {
                    umap_df <- ScIGMA_data$seurat_object@reductions$umap@cell.embeddings |>
                        as.data.frame()
                    umap_df$ptn_expression <- 0
                    umap_df$marker <- "No marker selected"
                    ScIGMA_data$umaps$umap_protein_markers <- umap_df |>
                        ggplot(aes(
                            x = umap_1,
                            y = umap_2,
                            color = ptn_expression
                        )) +
                        geom_point(size = umap_point_size(1.2), alpha = 0.9) +
                        facet_wrap(~marker) +
                        scale_color_viridis_c("inferno", name = "z-score") +
                        xlab("UMAP 1") +
                        ylab("UMAP 2") +
                        ggprism::theme_prism(base_size = 14, base_fontface = "bold")
                } else {
                    # The z-score of each marker, bounded at +-3 as the heatmap: the
                    # figure of the API, so that the two cannot differ
                    ScIGMA_data$umaps$umap_protein_markers <- generate_protein_umap_markers(
                        ScIGMA_data,
                        umap_marker_choice
                    )
                }

                output$umap_plot_markers <- renderPlot(
                    ScIGMA_data$umaps$umap_protein_markers
                )
            },
            ignoreInit = TRUE
        )

        # Download primary UMAP
        output$protein_umap_download_bttn <- downloadHandler(
            filename = function() {
                "protein_umap.png"
            },
            content = function(file) {
                ggsave(
                    file,
                    ScIGMA_data$umaps$umap_protein_general,
                    units = "in",
                    width = 12,
                    height = 10,
                    dpi = 300,
                    bg = "transparent"
                )
            }
        )

        # Download markers UMAPs
        output$protein_umap_markers_download_bttn <- downloadHandler(
            filename = function() {
                "protein_umap_markers.png"
            },
            content = function(file) {
                ggsave(
                    file,
                    ScIGMA_data$umaps$umap_protein_markers,
                    units = "in",
                    width = 12,
                    height = 10,
                    dpi = 300,
                    bg = "transparent"
                )
            }
        )
    })
}

## To be copied in the UI
# mod_analysis_Protein_ui("analysis_Protein_1")

## To be copied in the server
# mod_analysis_Protein_server("analysis_Protein_1")
