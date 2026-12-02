#' download_panel UI Function
#'
#' @description A shiny Module.
#'
#' @param id,input,output,session Internal parameters for {shiny}.
#'
#' @noRd
#'
#' @importFrom shiny NS tagList uiOutput div h4
mod_download_panel_ui <- function(id) {
    ns <- NS(id)
    tagList(
        shiny::uiOutput(ns("download_main_ui")),
        # Static, so that it is there before any file is loaded
        example_dataset_card()
    )
}

#' The cell metadata in the order of the cells of an object
#'
#' @param meta Data frame with a `Cell_Barcode` column (its row names are 1..n).
#' @param cells Barcodes of the cells of the object.
#' @return `meta` with one row per cell of `cells`, named by barcode; a cell that is
#'   not in `meta` gets `NA`.
#' @noRd
align_cell_metadata <- function(meta, cells) {
    aligned <- meta[match(cells, meta$Cell_Barcode), , drop = FALSE]
    rownames(aligned) <- cells
    aligned
}

#' download_panel Server Functions
#'
#' @noRd
#' @importFrom zip zip
#' @importFrom utils write.csv
mod_download_panel_server <- function(id, ScIGMA_data) {
    moduleServer(id, function(input, output, session) {
        ns <- session$ns

        # 1. MAIN UI RENDERER (Empty State Logic)
        output$download_main_ui <- shiny::renderUI({
            watch("dataLoaded")
            watch("dnaVariant_filtered")
            watch("CNV_filtered")

            if (is.null(ScIGMA_data$mae)) {
                return(
                    shiny::div(
                        class = "text-center mt-5", style = "padding: 50px;",
                        shiny::icon("file-import", class = "fa-4x text-muted", style = "margin-bottom: 20px;"),
                        shiny::h3("No data available for export", class = "text-muted"),
                        shiny::p("Please upload an H5 file and process it in the 'Analysis' tab first. No file at hand? An example dataset is offered below.", class = "text-muted")
                    )
                )
            }

            choices_list <- c(
                "Cell Metadata" = "metadata",
                "DNA Genotypes" = "dna"
            )

            if (!is.null(ScIGMA_data$variants.filtered)) {
                choices_list <- c(choices_list,
                    "DNA Variants Info" = "variants",
                    "Proteins (Normalized)" = "proteins"
                )
            }

            if (!is.null(ScIGMA_data$cnv_dp_filtered)) {
                choices_list <- c(choices_list, "Amplicons (CNV)" = "cnv")
            }


            shiny::tagList(
                bslib::card(
                    bslib::card_header(
                        shiny::icon("download"),
                        "Export ScIGMA Project",
                        class = "bg-primary text-white"
                    ),
                    bslib::card_body(
                        shiny::p("Download your processed data and metadata in standard bioinformatics formats. Options will unlock automatically as you progress through the analysis."),
                        shiny::br(),
                        shiny::fluidRow(
                            # --- CONFIGURATION (Left Column) ---
                            shiny::column(
                                4,
                                bslib::card(
                                    shiny::h4("Export Configuration"),
                                    shiny::hr(),
                                    shiny::h5("Include Omics Data:"),
                                    shinyWidgets::checkboxGroupButtons(
                                        inputId = ns("export_omics_selection"),
                                        choices = choices_list,
                                        selected = unname(choices_list),
                                        direction = "vertical",
                                        status = "outline-primary",
                                        width = "100%"
                                    ),
                                    shiny::br(),

                                    # 2. Clonal Options
                                    shiny::h5("Clonal Metadata Architecture:"),
                                    shiny::uiOutput(ns("export_clones_options_ui")),
                                    shiny::br()
                                )
                            ),

                            # --- EXPORT ACTIONS (Right Column) ---
                            shiny::column(
                                8,
                                # Option 1: Seurat
                                bslib::card(
                                    shiny::fluidRow(
                                        shiny::column(
                                            8,
                                            shiny::h4(shiny::icon("r-project"), " Seurat Object (.rds)"),
                                            shiny::p("The gold standard for single-cell analysis in R. Includes PCA, UMAP, and all selected metadata integrated natively.", class = "text-muted")
                                        ),
                                        shiny::column(
                                            4,
                                            shiny::div(
                                                shiny::uiOutput(ns("btn_download_seurat_ui")),
                                                align = "right"
                                            )
                                        )
                                    )
                                ),

                                # Option 2: MultiAssayExperiment
                                bslib::card(
                                    shiny::fluidRow(
                                        shiny::column(
                                            8,
                                            shiny::h4(shiny::icon("database"), " MultiAssayExperiment (.rds)"),
                                            shiny::p("The native BioConductor format. Contains the raw and processed matrices exactly as managed in the ScIGMA backend.", class = "text-muted")
                                        ),
                                        shiny::column(
                                            4,
                                            shiny::div(
                                                shiny::downloadButton(ns("btn_download_mae"), "Download MAE", class = "btn-info w-100"),
                                                align = "right"
                                            )
                                        )
                                    )
                                ),

                                # Option 3: Flat CSV
                                bslib::card(
                                    shiny::fluidRow(
                                        shiny::column(
                                            8,
                                            shiny::h4(shiny::icon("file-csv"), " Flat Tables (.zip)"),
                                            shiny::p("Universal format. Generates a ZIP archive containing individual CSV files for matrices and unified cell metadata. Ideal for Python/Pandas.", class = "text-muted")
                                        ),
                                        shiny::column(
                                            4,
                                            shiny::div(
                                                shiny::downloadButton(ns("btn_download_csv"), "Download ZIP", class = "btn-secondary w-100"),
                                                align = "right"
                                            )
                                        )
                                    )
                                ),

                                # Option 4: Reproducibility archive
                                bslib::card(
                                    shiny::fluidRow(
                                        shiny::column(
                                            8,
                                            shiny::h4(shiny::icon("clipboard-list"), " Reproducibility archive (.zip)"),
                                            shiny::p("Everything needed to redo the analysis outside the application: every parameter set (filters, selected variants, COMPASS and its seed, copy number, normalization, PCA, UMAP, clustering), the gates with their cells, the history of the steps, the results per cell and an R script (reproduce.R) that reruns the analysis with the same version of ScIGMA.", class = "text-muted")
                                        ),
                                        shiny::column(
                                            4,
                                            shiny::div(
                                                shiny::downloadButton(ns("btn_download_reproducibility"), "Download archive", class = "btn-dark w-100"),
                                                align = "right"
                                            )
                                        )
                                    )
                                )
                            )
                        )
                    )
                )
            )
        })

        # 2. DYNAMIC UI SUB-CONTROLS

        output$export_clones_options_ui <- shiny::renderUI({
            watch("dataLoaded")
            watch("compass_completed")

            if (is.null(ScIGMA_data$mae)) {
                return(NULL)
            }

            compass_exists <- !is.null(S4Vectors::metadata(ScIGMA_data$mae)$compass)

            if (compass_exists) {
                shinyWidgets::materialSwitch(
                    inputId = ns("export_use_compass_clones"),
                    label = "Use COMPASS imputed clones",
                    value = TRUE,
                    status = "success"
                )
            } else {
                shiny::div(
                    shinyWidgets::materialSwitch(
                        inputId = ns("export_use_compass_clones"),
                        label = "Run COMPASS first to unlock imputation",
                        value = FALSE,
                        status = "default"
                    ),
                    style = "pointer-events: none; opacity: 0.5;"
                )
            }
        })

        output$btn_download_seurat_ui <- shiny::renderUI({
            watch("dataLoaded")
            watch("umap_computed")

            if (is.null(ScIGMA_data$seurat_object)) {
                shiny::actionButton(ns("btn_seurat_disabled"), "Download Seurat", class = "btn-success w-100 disabled", icon = shiny::icon("lock"))
            } else {
                shiny::downloadButton(ns("btn_download_seurat"), "Download Seurat", class = "btn-success w-100")
            }
        })

        # Whether the export carries the COMPASS genotypes (and so their origin)
        export_compass <- function() {
            isTRUE(input$export_use_compass_clones) && has_compass(ScIGMA_data)
        }

        # 3. METADATA AGGREGATOR HELPER
        compile_global_metadata <- function() {
            req(ScIGMA_data$mae)

            cells <- colnames(ScIGMA_data$mae)[["dna_variants"]]


            meta_df <- data.frame(Cell_Barcode = cells, stringsAsFactors = FALSE)

            # 2. DNA Clones
            if (isTRUE(input$export_use_compass_clones) && !is.null(ScIGMA_data$dna.clones)) {
                meta_df$DNA_Clone <- as.character(ScIGMA_data$dna.clones[cells])
            } else if (!is.null(ScIGMA_data$dna.clones_pre_compass)) {
                meta_df$DNA_Clone <- as.character(ScIGMA_data$dna.clones_pre_compass[cells])
            } else {
                meta_df$DNA_Clone <- "Unassigned"
            }
            meta_df$DNA_Clone[is.na(meta_df$DNA_Clone)] <- "Missing"

            # Where the genotypes of each cell come from (after COMPASS): the numbers of
            # native and imputed calls, and the share of native calls
            if (export_compass()) {
                origin_table <- genotype_origin_cell_table(ScIGMA_data, cells)
                meta_df <- cbind(meta_df, origin_table[, setdiff(colnames(origin_table), "Cell_Barcode")])
            }

            # 3. Seurat Clusters
            if (!is.null(ScIGMA_data$seurat_object) && "seurat_clusters" %in% colnames(ScIGMA_data$seurat_object@meta.data)) {
                cluster_vec <- as.character(ScIGMA_data$seurat_object$seurat_clusters)
                names(cluster_vec) <- rownames(ScIGMA_data$seurat_object@meta.data)

                meta_df$Protein_UMAP_Cluster <- cluster_vec[cells]
                meta_df$Protein_UMAP_Cluster[is.na(meta_df$Protein_UMAP_Cluster)] <- "Unassigned"
            } else {
                meta_df$Protein_UMAP_Cluster <- "Unassigned"
            }

            # 4. Manual Gating (scADT-seq Gating)
            meta_df$scADT_seq_Gate <- "Background"
            if (!is.null(ScIGMA_data$protein_gating_tree) && length(ScIGMA_data$protein_gating_tree$gates_list) > 0) {
                gates <- ScIGMA_data$protein_gating_tree$gates_list
                meta <- ScIGMA_data$protein_gating_tree$meta_list

                valid_ids <- setdiff(names(gates), "root")
                if (length(valid_ids) > 0) {
                    depths <- vapply(valid_ids, function(id) meta[[id]]$depth, numeric(1))
                    ordered_ids <- valid_ids[order(depths)]

                    all_cell_barcodes <- colnames(ScIGMA_data$mae[["proteins"]])

                    for (sid in ordered_ids) {
                        cell_indices <- gates[[sid]]
                        cell_barcodes <- all_cell_barcodes[cell_indices]

                        valid_barcodes <- intersect(cell_barcodes, meta_df$Cell_Barcode)
                        if (length(valid_barcodes) > 0) {
                            meta_df$scADT_seq_Gate[match(valid_barcodes, meta_df$Cell_Barcode)] <- meta[[sid]]$name
                        }
                    }
                }
            }

            # rename Cell_Barcode.value column
            colnames(meta_df)[colnames(meta_df) == "Cell_Barcode.value"] <- "Cell_Barcode"

            return(meta_df)
        }

        # 3b. RUN INFORMATION (seeds and versions) helpers
        compile_run_info <- function() {
            list(
                ScIGMA_version = tryCatch(
                    as.character(utils::packageVersion("ScIGMA")),
                    error = function(e) NA_character_
                ),
                export_time = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"),
                seed_log = ScIGMA_data$seed_log,
                genotype_origin = if (export_compass()) genotype_origin_info(ScIGMA_data),
                session_info = utils::capture.output(utils::sessionInfo())
            )
        }

        write_run_info <- function(path) {
            info <- compile_run_info()
            writeLines(
                c(
                    paste0("ScIGMA version: ", info$ScIGMA_version),
                    paste0("Export time: ", info$export_time),
                    "",
                    "Random seeds used (step: seed):",
                    if (length(info$seed_log) > 0) {
                        paste0(
                            "  ",
                            names(info$seed_log),
                            ": ",
                            unlist(info$seed_log)
                        )
                    } else {
                        "  none recorded"
                    },
                    "",
                    if (!is.null(info$genotype_origin)) {
                        c(genotype_origin_run_info_lines(info$genotype_origin), "")
                    },
                    "Session information:",
                    info$session_info
                ),
                path
            )
        }

        # 4. DOWNLOAD HANDLERS

        # --- A. Export SEURAT (.rds) ---
        output$btn_download_seurat <- shiny::downloadHandler(
            filename = function() {
                paste0("ScIGMA_SeuratProject_", format(Sys.time(), "%Y%m%d_%H%M"), ".rds")
            },
            content = function(file) {
                shiny::req(ScIGMA_data$seurat_object)
                shiny::showNotification("Building final Seurat object... This may take a moment.", type = "message", duration = 5)

                export_seurat <- ScIGMA_data$seurat_object

                global_meta <- compile_global_metadata()
                aligned_meta <- align_cell_metadata(global_meta, colnames(export_seurat))
                export_seurat <- Seurat::AddMetaData(export_seurat, metadata = aligned_meta)
                export_seurat@misc$ScIGMA_run <- compile_run_info()

                if ("dna" %in% input$export_omics_selection && !is.null(ScIGMA_data$mae[["dna_variants"]])) {
                    use_compass <- isTRUE(input$export_use_compass_clones)
                    if (use_compass && "compass_imputed" %in% SummarizedExperiment::assayNames(ScIGMA_data$mae[["dna_variants"]])) {
                        gt_mat <- SummarizedExperiment::assay(ScIGMA_data$mae[["dna_variants"]], "compass_imputed")
                        assay_name <- "DNA_Imputed"
                    } else {
                        gt_mat <- SummarizedExperiment::assay(ScIGMA_data$mae[["dna_variants"]], "gt")
                        assay_name <- "DNA_Raw"
                    }

                    gt_mat_aligned <- as.matrix(gt_mat[, colnames(export_seurat), drop = FALSE])
                    gt_mat_aligned[gt_mat_aligned == 3L] <- NA

                    if (!is.null(ScIGMA_data$variants.filtered)) {
                        valid_vars <- intersect(rownames(ScIGMA_data$variants.filtered), rownames(gt_mat_aligned))
                        gt_mat_aligned <- gt_mat_aligned[valid_vars, , drop = FALSE]
                        rownames(gt_mat_aligned) <- ScIGMA_data$variants.filtered[valid_vars, "label"]
                    }

                    dna_assay <- Seurat::CreateAssayObject(counts = gt_mat_aligned)
                    export_seurat[[assay_name]] <- dna_assay

                    # The origin of each COMPASS genotype, with the rows of the genotypes (the
                    # codes are in misc$ScIGMA_run$genotype_origin)
                    if (identical(assay_name, "DNA_Imputed")) {
                        origin_codes <- genotype_origin_export_matrix(
                            ScIGMA_data,
                            cells = colnames(export_seurat),
                            variants = if (is.null(ScIGMA_data$variants.filtered)) {
                                rownames(gt_mat)
                            } else {
                                valid_vars
                            },
                            row_names = rownames(gt_mat_aligned)
                        )
                        export_seurat[["DNA_Origin"]] <- Seurat::CreateAssayObject(counts = origin_codes)
                    }
                }

                saveRDS(export_seurat, file = file)
            }
        )

        # --- B. Export MultiAssayExperiment (.rds) ---
        output$btn_download_mae <- shiny::downloadHandler(
            filename = function() {
                paste0("ScIGMA_MAE_", format(Sys.time(), "%Y%m%d_%H%M"), ".rds")
            },
            content = function(file) {
                shiny::req(ScIGMA_data$mae)
                shiny::showNotification("Saving MultiAssayExperiment...", type = "message")

                export_mae <- ScIGMA_data$mae
                global_meta <- compile_global_metadata()
                current_colData <- as.data.frame(SummarizedExperiment::colData(export_mae))
                current_colData$Cell_Barcode <- rownames(current_colData)

                merged_colData <- merge(current_colData, global_meta, by = "Cell_Barcode", all.x = TRUE)
                merged_colData <- merged_colData[match(
                    colnames(export_mae)[["dna_variants"]],
                    merged_colData$Cell_Barcode
                ), ]
                rownames(merged_colData) <- merged_colData$Cell_Barcode
                SummarizedExperiment::colData(export_mae) <- S4Vectors::DataFrame(merged_colData[match(
                    colnames(export_mae)[["dna_variants"]],
                    merged_colData$Cell_Barcode
                ), ])

                S4Vectors::metadata(export_mae)$ScIGMA_run <- compile_run_info()

                # The origin of each COMPASS genotype travels with the results, coded as in
                # `origin_levels`; an object saved before it was stored gets it computed, and
                # one saved with the code of "contradicted" gets it read as imputed
                if (has_compass(ScIGMA_data)) {
                    compass_results <- S4Vectors::metadata(export_mae)$compass
                    compass_results$origin <- compass_origin_matrix(ScIGMA_data)
                    compass_results$origin_levels <- genotype_origin_levels
                    S4Vectors::metadata(export_mae)$compass <- compass_results
                }

                saveRDS(export_mae, file = file)
            }
        )

        # --- D. Reproducibility archive (.zip) ---
        output$btn_download_reproducibility <- shiny::downloadHandler(
            filename = function() {
                paste0("ScIGMA_reproducibility_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".zip")
            },
            content = function(file) {
                shiny::req(ScIGMA_data$mae)
                write_reproducibility_bundle(ScIGMA_data, file)
            },
            contentType = "application/zip"
        )

        # --- C. Export CSV Tables (.zip) ---
        output$btn_download_csv <- shiny::downloadHandler(
            filename = function() {
                paste0("ScIGMA_Export_Tables_", format(Sys.time(), "%Y%m%d_%H%M"), ".zip")
            },
            content = function(file) {
                shiny::req(ScIGMA_data$mae)
                shiny::showNotification("Generating CSV files and compressing archive...", type = "message", duration = 5)

                temp_dir <- file.path(tempdir(), paste0("scigma_export_", as.numeric(Sys.time())))
                dir.create(temp_dir)
                files_to_zip <- c()

                if ("metadata" %in% input$export_omics_selection) {
                    meta_df <- compile_global_metadata()
                    meta_file <- file.path(temp_dir, "metadata_cells.csv")
                    write.csv(meta_df, meta_file, row.names = FALSE)
                    files_to_zip <- c(files_to_zip, meta_file)
                }

                # 2. DNA Variants Info
                if ("variants" %in% input$export_omics_selection && !is.null(ScIGMA_data$mae[["dna_variants"]])) {
                    var_info <- as.data.frame(SummarizedExperiment::rowData(ScIGMA_data$mae[["dna_variants"]]))
                    var_info$Variant_ID <- rownames(var_info)
                    var_file <- file.path(temp_dir, "dna_variants_annotation.csv")
                    write.csv(var_info, var_file, row.names = FALSE)
                    files_to_zip <- c(files_to_zip, var_file)
                }

                # 3. DNA Genotypes Matrix
                if ("dna" %in% input$export_omics_selection && !is.null(ScIGMA_data$mae[["dna_variants"]])) {
                    use_compass <- isTRUE(input$export_use_compass_clones)
                    if (use_compass && "compass_imputed" %in% SummarizedExperiment::assayNames(ScIGMA_data$mae[["dna_variants"]])) {
                        gt_mat <- as.matrix(SummarizedExperiment::assay(ScIGMA_data$mae[["dna_variants"]], "compass_imputed"))
                        gt_file <- file.path(temp_dir, "matrix_dna_genotypes_imputed.csv")
                    } else {
                        gt_mat <- as.matrix(SummarizedExperiment::assay(ScIGMA_data$mae[["dna_variants"]], "gt"))
                        gt_file <- file.path(temp_dir, "matrix_dna_genotypes_raw.csv")
                    }
                    write.csv(gt_mat, gt_file, row.names = TRUE)
                    files_to_zip <- c(files_to_zip, gt_file)

                    # Where each COMPASS genotype comes from, and how much of each clone rests
                    # on native calls
                    if (export_compass()) {
                        origin_file <- file.path(temp_dir, "matrix_dna_genotypes_origin.csv")
                        write.csv(genotype_origin_labelled_matrix(ScIGMA_data), origin_file, row.names = TRUE)
                        files_to_zip <- c(files_to_zip, origin_file)

                        if (!is.null(ScIGMA_data$dna.clones)) {
                            support_file <- file.path(temp_dir, "clone_native_support.csv")
                            write.csv(
                                clone_native_support_table(ScIGMA_data, ScIGMA_data$dna.clones),
                                support_file,
                                row.names = FALSE
                            )
                            files_to_zip <- c(files_to_zip, support_file)
                        }
                    }
                }

                # 4. Proteins Matrix
                if ("proteins" %in% input$export_omics_selection && !is.null(ScIGMA_data$mae[["proteins"]])) {
                    assay_to_use <- ifelse("normalized" %in% SummarizedExperiment::assayNames(ScIGMA_data$mae[["proteins"]]), "normalized", "counts")
                    ptn_mat <- as.matrix(SummarizedExperiment::assay(ScIGMA_data$mae[["proteins"]], assay_to_use))
                    ptn_file <- file.path(temp_dir, paste0("matrix_proteins_", assay_to_use, ".csv"))
                    write.csv(ptn_mat, ptn_file, row.names = TRUE)
                    files_to_zip <- c(files_to_zip, ptn_file)
                }

                # 5. CNV Matrix
                if ("cnv" %in% input$export_omics_selection && !is.null(ScIGMA_data$mae[["amplicons"]])) {
                    cnv_mat <- as.matrix(SummarizedExperiment::assay(ScIGMA_data$mae[["amplicons"]], "counts"))
                    cnv_file <- file.path(temp_dir, "matrix_cnv_amplicons_counts.csv")
                    write.csv(cnv_mat, cnv_file, row.names = TRUE)
                    files_to_zip <- c(files_to_zip, cnv_file)
                }

                info_file <- file.path(temp_dir, "run_info.txt")
                write_run_info(info_file)
                files_to_zip <- c(files_to_zip, info_file)

                current_wd <- getwd()
                setwd(temp_dir)
                on.exit(setwd(current_wd))

                zip::zip(zipfile = file, files = basename(files_to_zip))
            }
        )
    })
}
## To be copied in the UI
# mod_download_panel_ui("download_panel_1")

## To be copied in the server
# mod_download_panel_server("download_panel_1", ScIGMA_data)
