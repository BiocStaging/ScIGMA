#' analysis_multiomics UI Function
#' @importFrom shiny NS tagList uiOutput plotOutput
#' @importFrom bslib card navset_card_underline nav_panel
#' @noRd
mod_analysis_multiomics_ui <- function(id) {
    ns <- shiny::NS(id)

    shiny::tagList(
        shiny::uiOutput(ns("multiomics_main_ui"))
    )
}

#' analysis_multiomics Server Functions
#' @noRd
mod_analysis_multiomics_server <- function(id, ScIGMA_data) {
    shiny::moduleServer(id, function(input, output, session) {
        ns <- session$ns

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

        output$multiomics_main_ui <- shiny::renderUI({
            watch("umap_computed")
            watch("dnaVariant_selected")
            watch("dna_clones_renamed")
            watch("compass_completed")
            watch("clusters_computed")
            watch("gating_updated")

            # A. Do DNA clones exist?
            has_dna <- !is.null(ScIGMA_data$dna.clones_pre_compass) || !is.null(ScIGMA_data$dna.clones)

            has_umap <- !is.null(ScIGMA_data$seurat_object) && !is.null(ScIGMA_data$seurat_object@reductions$umap)

            has_clusters <- has_umap && ("seurat_clusters" %in% colnames(ScIGMA_data$seurat_object@meta.data))

            # D. Is manual gating done?
            has_gates <- !is.null(ScIGMA_data$protein_gating_tree) && (length(ScIGMA_data$protein_gating_tree) > 0)

            if (!has_dna || (!has_umap && !has_clusters && !has_gates)) {
                return(
                    shiny::div(
                        class = "text-center mt-5",
                        shiny::h4("Please compute UMAP unsupervised clusters and DNA clones first", class = "text-muted")
                    )
                )
            }

            tabs <- list()

            compass_exists <- has_compass(ScIGMA_data)

            # "Show genotype origin ?": on by default, offered once COMPASS has run (before, there
            # is no origin to show, and the switch is not there)
            origin_switch_ui <- function(id, label = "Show genotype origin (native / imputed) ?") {
                if (!compass_exists) {
                    return(NULL)
                }
                shiny::div(
                    shinyWidgets::materialSwitch(
                        inputId = ns(id),
                        label = label,
                        value = TRUE,
                        status = "success"
                    ),
                    align = "left"
                )
            }

            # Panel 1 : Protein UMAP x SNV
            if (has_dna && has_umap) {
                compass_switch_ui_ptnUMAP_DNA <- shinyWidgets::materialSwitch(
                    inputId = ns("ptnUMAP_DNA_acc_gtMtx_choice"),
                    label = if (compass_exists) {
                        "Use COMPASS imputed matrix ?"
                    } else {
                        "Run MCMC first"
                    },
                    value = compass_exists,
                    status = "success"
                )

                compass_switch_ui_ptnUMAP_DNA_acc_dnaVariants <- shinyWidgets::materialSwitch(
                    inputId = ns("use_compass_variant"),
                    label = if (compass_exists) {
                        "Use COMPASS imputed matrix ?"
                    } else {
                        "Run MCMC first"
                    },
                    value = compass_exists,
                    status = "success"
                )

                if (!compass_exists) {
                    compass_switch_ui_ptnUMAP_DNA <- shiny::div(
                        style = "pointer-events: none; opacity: 0.5;",
                        compass_switch_ui_ptnUMAP_DNA
                    )

                    compass_switch_ui_ptnUMAP_DNA_acc_dnaVariants <- shiny::div(
                        style = "pointer-events: none; opacity: 0.5;",
                        compass_switch_ui_ptnUMAP_DNA_acc_dnaVariants
                    )
                } else {
                    compass_switch_ui_ptnUMAP_DNA <- shiny::div(
                        compass_switch_ui_ptnUMAP_DNA
                    )

                    compass_switch_ui_ptnUMAP_DNA_acc_dnaVariants <- shiny::div(
                        compass_switch_ui_ptnUMAP_DNA_acc_dnaVariants
                    )
                }

                tabs[[length(tabs) + 1]] <- bslib::nav_panel(
                    title = "Protein UMAP x SNV",
                    accordion(
                        id = ns("ptnUMAP_DNA_acc"),
                        open = FALSE,
                        accordion_panel(
                            "DNA clones",
                            shiny::fluidRow(
                                shiny::column(
                                    3,
                                    bslib::card(
                                        shiny::h3("Projection Controls"),
                                        shiny::div(compass_switch_ui_ptnUMAP_DNA, align = "left"),
                                        origin_switch_ui("show_origin_clones", "Show the genotype origin behind the clones ?")
                                    )
                                ),
                                shiny::column(
                                    9,
                                    bslib::card(
                                        shiny::h3("Orthogonal Projection"),
                                        plotlyOutput(ns("ptnUMAP_DNA_acc_dnaClones_plot"), height = "600px")
                                    )
                                )
                            )
                        ),
                        accordion_panel(
                            "DNA Variants",
                            shiny::fluidRow(
                                shiny::column(
                                    3,
                                    bslib::card(
                                        shiny::h4("Variant Projection"),
                                        shinyWidgets::pickerInput(
                                            inputId = ns("selected_variant"),
                                            label = "Targeted Variant",
                                            # choices = rownames(ScIGMA_data$mae[["dna_variants"]]),,
                                            choices = ScIGMA_data$variants.filtered$label,
                                            options = list(`live-search` = TRUE)
                                        ),
                                        shiny::div(compass_switch_ui_ptnUMAP_DNA_acc_dnaVariants,
                                            align = "left"
                                        ),
                                        origin_switch_ui("show_origin_variant")
                                    )
                                ),
                                shiny::column(
                                    9,
                                    bslib::card(
                                        plotly::plotlyOutput(ns("ptnUMAP_DNA_acc_dnaVariants_plot"), height = "600px")
                                    )
                                )
                            )
                        )
                    )
                )
            }

            # Panel 2 : UMAP Unsupervised Clusters x SNV
            if (has_dna && has_clusters) {
                compass_switch_ui_clusterPtn_DNA <- shinyWidgets::materialSwitch(
                    inputId = ns("clusterPtn_DNA_compass_choice"),
                    label = if (compass_exists) {
                        "Use COMPASS imputed matrix ?"
                    } else {
                        "Run MCMC first"
                    },
                    value = compass_exists,
                    status = "success"
                )


                if (!compass_exists) {
                    compass_switch_ui_clusterPtn_DNA <- shiny::div(
                        style = "pointer-events: none; opacity: 0.5;",
                        compass_switch_ui_clusterPtn_DNA
                    )
                } else {
                    compass_switch_ui_clusterPtn_DNA <- shiny::div(
                        compass_switch_ui_clusterPtn_DNA
                    )
                }

                tabs[[length(tabs) + 1]] <- bslib::nav_panel(
                    title = "UMAP Unsupervised Clusters x SNV",
                    shiny::fluidRow(
                        shiny::column(
                            3,
                            bslib::card(
                                shiny::h4("Controls"),
                                shinyWidgets::pickerInput(
                                    inputId = ns("selected_clusters_multiomics"),
                                    label = "Displayed Clusters",
                                    choices = levels(ScIGMA_data$seurat_object$seurat_clusters),
                                    selected = levels(ScIGMA_data$seurat_object$seurat_clusters),
                                    multiple = TRUE,
                                    options = list(`actions-box` = TRUE)
                                ),
                                shiny::div(compass_switch_ui_clusterPtn_DNA, align = "left"),
                                origin_switch_ui("show_origin_cluster")
                            )
                        ),
                        shiny::column(
                            9,
                            accordion(
                                id = ns("UMAPclusters_DNA_acc"),
                                open = FALSE,
                                # --- SUB-PANEL 1 : CLONES ---
                                bslib::accordion_panel(
                                    title = "DNA clones",
                                    bslib::card(
                                        area = "main",
                                        shiny::h3("Clonal Distribution"),
                                        plotly::plotlyOutput(ns("plot_clust_clones"), height = "500px")
                                    )
                                ),
                                # --- SUB-PANEL 2 : VARIANTS ---
                                bslib::accordion_panel(
                                    title = "DNA Variants",
                                    bslib::card(
                                        area = "main",
                                        shiny::h3("Variant Genotypes"),
                                        plotly::plotlyOutput(ns("plot_clust_variants"), height = "720px")
                                    )
                                )
                            )
                        )
                    )
                )
            }

            # Panel 3 : Bi-plot Gates x SNV
            if (has_dna && has_gates) {
                compass_switch_ui_use_compass_biplot <- shinyWidgets::materialSwitch(
                    inputId = ns("use_compass_biplot"),
                    label = if (compass_exists) {
                        "Use COMPASS imputed matrix ?"
                    } else {
                        "Run MCMC first"
                    },
                    value = compass_exists,
                    status = "success"
                )

                if (!compass_exists) {
                    compass_switch_ui_use_compass_biplot <- shiny::div(
                        style = "pointer-events: none; opacity: 0.5;",
                        compass_switch_ui_use_compass_biplot
                    )
                } else {
                    compass_switch_ui_use_compass_biplot <- shiny::div(
                        compass_switch_ui_use_compass_biplot
                    )
                }

                tabs[[length(tabs) + 1]] <- bslib::nav_panel(
                    title = "scADT-seq Gating x SNV",
                    shiny::fluidRow(
                        shiny::column(
                            3,
                            bslib::card(
                                shiny::h4("Population Profiling"),
                                shinyWidgets::pickerInput(
                                    inputId = ns("selected_biplot_pop"),
                                    label = "Target Population (Variant Genotypes)",
                                    # Unnamed: a named vector would show the internal ids of the gates as labels
                                    choices = unname(vapply(
                                        ScIGMA_data$protein_gating_tree$meta_list[names(ScIGMA_data$protein_gating_tree$gates_list)],
                                        \(x) as.character(x$name), character(1)
                                    )),
                                    options = list(`live-search` = TRUE)
                                ),
                                shiny::div(compass_switch_ui_use_compass_biplot, align = "left"),
                                origin_switch_ui("show_origin_biplot")
                            )
                        ),
                        shiny::column(
                            9,
                            bslib::card(
                                shiny::h5("Variant Genotypes in Selected Target Population"),
                                plotly::plotlyOutput(ns("biplot_dna_distribution_plot"), height = "600px")
                            ),
                            bslib::card(
                                shiny::h5("DNA Clones Distribution across Selected Gating Populations"),
                                shinyWidgets::pickerInput(
                                    inputId = ns("selected_gates_multiomics"),
                                    label = "Displayed Populations:",
                                    # Unnamed: a named vector would show the internal ids of the gates as labels
                                    choices = unname(vapply(
                                        ScIGMA_data$protein_gating_tree$meta_list[names(ScIGMA_data$protein_gating_tree$gates_list)],
                                        \(x) as.character(x$name), character(1)
                                    )),
                                    selected = unname(vapply(
                                        ScIGMA_data$protein_gating_tree$meta_list[names(ScIGMA_data$protein_gating_tree$gates_list)],
                                        \(x) as.character(x$name), character(1)
                                    )),
                                    multiple = TRUE,
                                    options = list(`actions-box` = TRUE)
                                ),
                                plotly::plotlyOutput(ns("biplot_dna_clone_distribution_plot"), height = "600px")
                            )
                        )
                    )
                )
            }

            if (length(tabs) > 0) {
                shiny::tagList(
                    if (compass_exists) {
                        bslib::card(
                            bslib::card_header("Clones: native support"),
                            native_support_ui(
                                ns,
                                ScIGMA_data,
                                slider_id = "min_native_pct",
                                mode_id = "below_native",
                                value = shiny::isolate(input$min_native_pct),
                                mode = shiny::isolate(input$below_native),
                                help = paste(
                                    "Applies to the figures of clones (UMAP, per cluster, per gate), not to",
                                    "the genotypes of a variant. A cell below the minimum has a COMPASS clone",
                                    "made mostly of imputed genotypes. The UMAP greys these cells or leaves",
                                    "them out; the barplots always leave them out. 0 keeps every cell."
                                )
                            )
                        )
                    },
                    do.call(bslib::navset_card_underline, c(list(id = ns("multiomics_tabs")), tabs))
                )
            } else {
                return(
                    shiny::div(
                        class = "text-center mt-5",
                        shiny::h4("Please compute UMAP unsupervised clusters and DNA clones first", class = "text-muted")
                    )
                )
            }
        })

        # Protein UMAP x SNV
        # Clones
        output$ptnUMAP_DNA_acc_dnaClones_plot <- plotly::renderPlotly({
            watch("umap_computed")
            watch("dna_clones_renamed")
            watch("compass_completed")

            w <- waiter::Waiter$new(id = ns("ptnUMAP_DNA_acc_dnaClones_plot"), html = waiter::spin_3(), color = waiter::transparent(0.5))
            w$show()

            # FIX: Use isTRUE to prevent crashes if input is NULL during UI rebuild
            use_compass <- isTRUE(input$ptnUMAP_DNA_acc_gtMtx_choice)

            if (use_compass && !has_compass(ScIGMA_data)) {
                shiny::showNotification("COMPASS not run. Displaying raw clones.", type = "warning")
            }
            dna_clones_to_use <- select_dna_clones(ScIGMA_data, use_compass)

            shiny::req(dna_clones_to_use)

            show_origin <- !isFALSE(input$show_origin_clones)
            below_threshold <- native_mode_value(input$below_native)
            restriction <- restrict_clones_by_native_support(
                ScIGMA_data, dna_clones_to_use, use_compass,
                native_pct_value(input$min_native_pct), below_threshold
            )
            if (!is.null(native_support_message(restriction))) {
                shiny::validate(native_support_message(restriction))
            }
            clone_labels <- clone_support_labels(ScIGMA_data, restriction$kept, use_compass, show_origin)

            ptnUmap_dna_df <- as.data.frame(ScIGMA_data$seurat_object@reductions$umap@cell.embeddings)
            if (restriction$active && identical(below_threshold, "remove")) {
                ptnUmap_dna_df <- ptnUmap_dna_df[!rownames(ptnUmap_dna_df) %in% restriction$below, , drop = FALSE]
            }
            ptnUmap_dna_df$dna_clones <- as.character(restriction$clones[rownames(ptnUmap_dna_df)])
            ptnUmap_dna_df$dna_clones[is.na(ptnUmap_dna_df$dna_clones)] <- "Missing"
            greyed <- ptnUmap_dna_df$dna_clones == below_native_level
            ptnUmap_dna_df$dna_clones <- ifelse(
                ptnUmap_dna_df$dna_clones %in% names(clone_labels),
                clone_labels[ptnUmap_dna_df$dna_clones],
                ptnUmap_dna_df$dna_clones
            )
            grey_label <- if (restriction$active) native_threshold_label(restriction) else below_native_level
            ptnUmap_dna_df$dna_clones[greyed] <- grey_label
            caption <- clone_figure_caption(ScIGMA_data, use_compass, NULL, show_origin, restriction)

            p <- plot_ly(
                data = ptnUmap_dna_df,
                x = ~umap_1, y = ~umap_2,
                type = "scattergl", mode = "markers",
                color = ~dna_clones,
                # R6 palette utilization
                colors = clone_colour_values(
                    ScIGMA_data$dna_clone_colors, clone_labels,
                    unique(ptnUmap_dna_df$dna_clones),
                    if (any(greyed)) grey_label
                ),
                marker = list(size = umap_point_size(5), opacity = 0.8),
                text = ~ paste("<b>DNA clones</b>:", dna_clones),
                hoverinfo = "text"
            ) %>%
                layout(
                    xaxis = c(list(title = "<b>UMAP 1</b>"), prism_axis_style),
                    yaxis = c(list(title = "<b>UMAP 2</b>"), prism_axis_style),
                    title = genotype_figure_title(if (!is.null(caption)) gsub("\n", "<br>", caption, fixed = TRUE)),
                    legend = list(title = list(text = "<b>Clones</b>"))
                ) %>%
                config(displaylogo = FALSE)

            w$hide()
            return(p)
        })
        # Variants
        observeEvent(
            {
                watch("dataLoaded")
                watch("dna_clones_renamed")
            },
            {
                shiny::req(ScIGMA_data$mae)
                # available_variants <- rownames(ScIGMA_data$mae[["dna_variants"]])
                available_variants <- ScIGMA_data$variants.filtered$label
                shinyWidgets::updatePickerInput(
                    session = session,
                    inputId = "selected_variant",
                    choices = available_variants
                )
            },
            ignoreInit = TRUE
        )

        output$ptnUMAP_DNA_acc_dnaVariants_plot <- plotly::renderPlotly({
            watch("umap_computed")
            watch("dna_clones_renamed")
            watch("compass_completed")

            w <- waiter::Waiter$new(id = ns("ptnUMAP_DNA_acc_dnaVariants_plot"), html = waiter::spin_3(), color = waiter::transparent(0.5))
            w$show()

            shiny::req("DNA Variants" %in% input$ptnUMAP_DNA_acc)
            shiny::req(ScIGMA_data$seurat_object, input$selected_variant)

            # FIX: Ensure targeted variant still exists after filtering
            shiny::req(input$selected_variant %in% ScIGMA_data$variants.filtered$label)

            tmp_selected_variant <- rownames(ScIGMA_data$variants.filtered)[ScIGMA_data$variants.filtered$label == input$selected_variant]
            use_compass <- isTRUE(input$use_compass_variant)
            show_origin <- !isFALSE(input$show_origin_variant)

            plot_df <- genotype_umap_data(
                ScIGMA_data,
                variant_id = tmp_selected_variant,
                use_compass = use_compass,
                show_origin = show_origin
            )
            p <- genotype_umap_plotly(
                plot_df,
                caption = if (show_origin) {
                    genotype_source_caption(
                        ScIGMA_data,
                        use_compass = use_compass,
                        cells = plot_df$Barcode,
                        variants = tmp_selected_variant
                    )
                }
            )

            w$hide()
            return(p)
        })

        # Bi-plot Gates x SNV Distribution
        output$biplot_dna_distribution_plot <- plotly::renderPlotly({
            watch("dna_clones_renamed")
            watch("compass_completed")
            watch("clusters_computed")

            shiny::req(input$selected_biplot_pop, ScIGMA_data$variants.filtered)

            selected_biplot_gate_name <- input$selected_biplot_pop
            selected_biplot_gate_ids_list <- vapply(ScIGMA_data$protein_gating_tree$meta_list, \(x){
                as.character(x$name)
            }, character(1))
            selected_biplot_gate_ids <- names(selected_biplot_gate_ids_list)[selected_biplot_gate_ids_list == selected_biplot_gate_name]

            assay_to_use <- ifelse("normalized" %in% SummarizedExperiment::assayNames(ScIGMA_data$mae[["proteins"]]), "normalized", "counts")

            assay_colnames <- SummarizedExperiment::assay(ScIGMA_data$mae[["proteins"]], assay_to_use) |> colnames()
            cel_barcode <- assay_colnames[ScIGMA_data$protein_gating_tree$gates_list[[selected_biplot_gate_ids]]]

            use_compass <- isTRUE(input$use_compass_biplot)
            show_origin <- !isFALSE(input$show_origin_biplot)
            variant_ids <- rownames(ScIGMA_data$variants.filtered)

            bars <- genotype_bar_data(
                ScIGMA_data,
                variant_ids = variant_ids,
                cells = cel_barcode,
                use_compass = use_compass,
                show_origin = show_origin
            )
            shiny::validate(shiny::need(
                nrow(bars) > 0,
                "None of the cells of this population has a genotype."
            ))
            # The axis names the protein change when there is one
            bars$Variant <- paste(
                ifelse(is.na(bars$protein) | bars$protein == "NA", bars$gene, bars$protein),
                bars$cdna,
                sep = "<br>"
            )

            genotype_gate_bars_plotly(
                bars,
                caption = if (show_origin) {
                    genotype_source_caption(
                        ScIGMA_data,
                        use_compass = use_compass,
                        cells = cel_barcode,
                        variants = variant_ids
                    )
                }
            )
        })

        output$biplot_dna_clone_distribution_plot <- plotly::renderPlotly({
            watch("dna_clones_renamed")
            watch("compass_completed")
            watch("protein_normalized")

            shiny::req(ScIGMA_data$protein_gating_tree$gates_list)

            dna_clones_to_use <- select_dna_clones(ScIGMA_data, isTRUE(input$use_compass_biplot))
            shiny::req(dna_clones_to_use)

            restriction <- restrict_clones_by_native_support(
                ScIGMA_data, dna_clones_to_use, isTRUE(input$use_compass_biplot),
                native_pct_value(input$min_native_pct), "remove"
            )
            if (!is.null(native_support_message(restriction))) {
                shiny::validate(native_support_message(restriction))
            }
            dna_clones_to_use <- restriction$kept

            assay_to_use <- ifelse("normalized" %in% SummarizedExperiment::assayNames(ScIGMA_data$mae[["proteins"]]), "normalized", "counts")
            assay_colnames <- SummarizedExperiment::assay(ScIGMA_data$mae[["proteins"]], assay_to_use) |> colnames()

            df_list <- list()
            for (gate_id in names(ScIGMA_data$protein_gating_tree$gates_list)) {
                gate_name <- ScIGMA_data$protein_gating_tree$meta_list[[gate_id]]$name
                cel_indices <- ScIGMA_data$protein_gating_tree$gates_list[[gate_id]]
                cel_barcodes <- setdiff(assay_colnames[cel_indices], restriction$below) # not the cells left out
                
                clones_in_gate <- dna_clones_to_use[cel_barcodes]
                df_list[[gate_id]] <- data.frame(
                    Gate = gate_name,
                    Clone = clones_in_gate
                )
            }
            df_all <- do.call(rbind, df_list)
            df_all$Clone <- as.character(df_all$Clone)
            df_all$Clone[is.na(df_all$Clone)] <- "Missing"

            use_compass <- isTRUE(input$use_compass_biplot)
            show_origin <- !isFALSE(input$show_origin_biplot)
            clone_labels <- clone_support_labels(ScIGMA_data, dna_clones_to_use, use_compass, show_origin)
            caption <- clone_figure_caption(ScIGMA_data, use_compass, NULL, show_origin, restriction)
            df_all$Clone <- ifelse(df_all$Clone %in% names(clone_labels), clone_labels[df_all$Clone], df_all$Clone)
            
            # Reorder Gate based on original tree order
            gate_levels <- vapply(ScIGMA_data$protein_gating_tree$meta_list, \(x) as.character(x$name), character(1))
            df_all$Gate <- factor(df_all$Gate, levels = unique(gate_levels))

            if (!is.null(input$selected_gates_multiomics) && length(input$selected_gates_multiomics) > 0) {
                df_all <- df_all |> dplyr::filter(as.character(Gate) %in% input$selected_gates_multiomics)
                df_all$Gate <- droplevels(df_all$Gate)
            }

            df_summarized <- df_all |>
                dplyr::group_by(Gate, Clone) |>
                dplyr::summarise(Count = dplyr::n(), .groups = "drop") |>
                dplyr::group_by(Gate) |>
                dplyr::mutate(
                    Total = sum(Count),
                    Percentage = (Count / Total) * 100
                ) |>
                dplyr::ungroup()

            plotly::plot_ly(
                data = df_summarized,
                x = ~Gate,
                y = ~Percentage,
                color = ~Clone,
                type = "bar",
                text = ~ paste0(round(Percentage, 1), "%<br>(n=", Count, ")"),
                textposition = "outside",
                textfont = list(size = 12, color = "black", family = "Arial"),
                constraintext = "none",
                hoverinfo = "text"
            ) |>
                plotly::layout(
                    barmode = "group",
                    xaxis = c(list(title = "", tickangle = 45), prism_axis_style),
                    yaxis = c(list(title = "<b>Frequency (%)</b>", range = c(0, 125)), prism_axis_style),
                    title = genotype_figure_title(if (!is.null(caption)) gsub("\n", "<br>", caption, fixed = TRUE)),
                    legend = list(title = list(text = "<b>Clone</b>")),
                    margin = list(b = 100, t = 50)
                ) |>
                plotly::config(displaylogo = FALSE)
        })

        # 1. Barplot Rendering: Clusters x Clones
        output$plot_clust_clones <- plotly::renderPlotly({
            watch("dna_clones_renamed")
            watch("compass_completed")
            watch("clusters_computed")

            shiny::req(ScIGMA_data$seurat_object)

            if (isTRUE(input$clusterPtn_DNA_compass_choice) && !has_compass(ScIGMA_data)) {
                shiny::showNotification("COMPASS not run. Displaying raw clones.", type = "warning")
            }
            dna_clones_to_use <- select_dna_clones(ScIGMA_data, isTRUE(input$clusterPtn_DNA_compass_choice))

            shiny::req(dna_clones_to_use)

            restriction <- restrict_clones_by_native_support(
                ScIGMA_data, dna_clones_to_use, isTRUE(input$clusterPtn_DNA_compass_choice),
                native_pct_value(input$min_native_pct), "remove"
            )
            if (!is.null(native_support_message(restriction))) {
                shiny::validate(native_support_message(restriction))
            }
            dna_clones_to_use <- restriction$kept

            cell_barcodes <- SummarizedExperiment::assay(ScIGMA_data$mae[["proteins"]], "normalized") |>
                colnames()
            cell_barcodes <- setdiff(cell_barcodes, restriction$below) # not the cells left out

            dna_clones_clusters_df <- data.frame(
                "Barcode" = cell_barcodes,
                "Clone" = dna_clones_to_use[cell_barcodes],
                "Cluster" = ScIGMA_data$seurat_object$seurat_clusters[cell_barcodes]
            )

            dna_clones_clusters_df$Clone <- forcats::fct_na_value_to_level(dna_clones_clusters_df$Clone, level = "Missing")

            use_compass <- isTRUE(input$clusterPtn_DNA_compass_choice)
            show_origin <- !isFALSE(input$show_origin_cluster)
            clone_labels <- clone_support_labels(ScIGMA_data, dna_clones_to_use, use_compass, show_origin)
            caption <- clone_figure_caption(ScIGMA_data, use_compass, NULL, show_origin, restriction)
            dna_clones_clusters_df$Clone <- as.character(dna_clones_clusters_df$Clone)
            dna_clones_clusters_df$Clone <- ifelse(
                dna_clones_clusters_df$Clone %in% names(clone_labels),
                clone_labels[dna_clones_clusters_df$Clone],
                dna_clones_clusters_df$Clone
            )

            if (!is.null(input$selected_clusters_multiomics) && length(input$selected_clusters_multiomics) > 0) {
                dna_clones_clusters_df <- dna_clones_clusters_df |> dplyr::filter(as.character(Cluster) %in% input$selected_clusters_multiomics)
                dna_clones_clusters_df$Cluster <- droplevels(dna_clones_clusters_df$Cluster)
            }

            dna_clones_clusters_df_summarized <- dna_clones_clusters_df |>
                dplyr::group_by(Clone, Cluster) |>
                dplyr::summarise(Count = dplyr::n(), .groups = "drop") |>
                dplyr::group_by(Cluster) |>
                dplyr::mutate(
                    Total_In_Variant = sum(Count),
                    Percentage = (Count / Total_In_Variant) * 100
                ) |>
                dplyr::ungroup()


            plotly::plot_ly(
                data = dna_clones_clusters_df_summarized,
                x = ~Cluster,
                y = ~Percentage,
                color = ~Clone,
                # colors = variant_colors,
                type = "bar",
                text = ~ paste0(round(Percentage, 1), "%<br>(n=", Count, ")"),
                textposition = "outside",
                textfont = list(size = 12, color = "black", family = "Arial"),
                constraintext = "none",
                hoverinfo = "text"
            ) |>
                plotly::layout(
                    barmode = "group",
                    # xaxis = c(list(title = "<b>DNA Variants</b>"), prism_axis_style),
                    xaxis = c(list(title = ""), prism_axis_style),
                    yaxis = c(list(title = "<b>Frequency (%)</b>", range = c(0, 125)), prism_axis_style),
                    title = genotype_figure_title(if (!is.null(caption)) gsub("\n", "<br>", caption, fixed = TRUE)),
                    legend = list(title = list(text = "<b>Clone</b>")),
                    margin = list(b = 100, t = 50)
                ) |>
                plotly::config(displaylogo = FALSE)
        })


        # 2. Barplot Rendering: Clusters x Variants (Mutations)
        output$plot_clust_variants <- plotly::renderPlotly({
            watch("dna_clones_renamed")
            watch("compass_completed")
            watch("clusters_computed")

            shiny::req(ScIGMA_data$seurat_object, ScIGMA_data$variants.filtered)

            assay_to_use <- ifelse(
                "normalized" %in% SummarizedExperiment::assayNames(
                    ScIGMA_data$mae[["proteins"]]
                ),
                "normalized",
                "counts"
            )
            assay_colnames <- SummarizedExperiment::assay(
                ScIGMA_data$mae[["proteins"]],
                assay_to_use
            ) |> colnames()

            selected_clusters <- input$selected_clusters_multiomics
            generate_multi_barplot_variant_genotype(
                ScIGMA_data,
                variant_ids = rownames(ScIGMA_data$variants.filtered),
                use_compass = isTRUE(input$clusterPtn_DNA_compass_choice),
                show_origin = !isFALSE(input$show_origin_cluster),
                cluster_subset = if (length(selected_clusters) > 0) selected_clusters,
                cells = assay_colnames
            )
        })
    })
}
