#' Run ScIGMA pipeline on the downloaded dataset
#' @param h5_path Path to the raw .h5 file
#' @param params Parsed YAML configuration list
#' @param manual_gates Manual scADT-seq gates (see `data/manual_gates.rds`)
#' @param scigma_version Version of the ScIGMA package that runs the analysis
#'   (makes this step, and the figures, depend on it)
#' @return A processed data object
run_scigma_pipeline <- function(
    h5_path,
    params,
    manual_gates,
    scigma_version = as.character(utils::packageVersion("ScIGMA"))
) {
    message("Running analytical pipeline on: ", h5_path, " (ScIGMA ", scigma_version, ")")

    # 1. High-Fidelity Data Ingestion
    message("Loading HDF5 matrix...")
    ScIGMA_data <- ScIGMA:::loadH5_HDF5_biocond(
        filepath = h5_path,
        sample_name = "Zenodo_AML_Test"
    )

    # 2. Rigorous Variant Filtering & Annotation (VEP/ClinVar)
    message("Filtering and annotating variants...")
    ScIGMA_data <- ScIGMA:::filter_and_annotate_variants(
        obj = ScIGMA_data,
        min_dp = params$variant_filtering$min_dp,
        min_gq = params$variant_filtering$min_gq,
        vaf_ref = params$variant_filtering$vaf_ref,
        vaf_hom = params$variant_filtering$vaf_hom,
        vaf_het = params$variant_filtering$vaf_het,
        min_cell_pt = params$variant_filtering$min_cell_pt,
    )

    # 3. Select DNA variant
    message("Select DNA variant...")
    selected_variants <- SummarizedExperiment::rowData(ScIGMA_data$mae[[
        "dna_variants"
    ]]) |>
        as.data.frame() |>
        dplyr::filter(cdna %in% params$indels_selected)
    ScIGMA_data$variants.filtered <- selected_variants

    # The clones of the native calls name the clones once, as in the application:
    # a COMPASS clone takes the name of the native clone with the same genotype
    # (config: cnv_clonal_inference$ref_clone is such a name)
    ScIGMA:::build_native_clones(ScIGMA_data, selected_variants)

    # 4. Run COMPASS
    message("Run COMPASS...")
    ScIGMA_data <- ScIGMA:::run_compass_inference(
        obj = ScIGMA_data,
        chains = params$compass$chains,
        chain_length = params$compass$chain_length,
        patient_sex = params$compass$patient_sex,
        seed = params$seed
    )

    # 5. DNA Variant Heatmap Visualization
    message("Generating DNA variant heatmap...")
    ht_res <- ScIGMA:::generate_dna_variant_heatmap(
        obj = ScIGMA_data,
        selected_variants_df = ScIGMA_data$variants.filtered,
        heatmap_include_all_samples = FALSE,
        use_imputed = TRUE,
        show_origin = FALSE # only the clones are used here; the figure is made in 03_figures.R
    )

    # The cells whose clone rests on too few native genotype calls are left out of the CNV
    # analysis (config: native_support$min_pct; 0 keeps every cell)
    active_clones <- ScIGMA:::cnv_active_clones(
        ScIGMA_data,
        ht_res$clones,
        params$native_support$min_pct
    )
    ScIGMA_data$cnv.active.clones <- active_clones

    # 6. Process protein data
    message("Processing protein data...")
    ScIGMA_data$mae <- ScIGMA:::sanitize_mae_strings(ScIGMA_data$mae)
    safe_rownames <- ScIGMA:::sanitize_protein_markers(rownames(ScIGMA_data$mae[[
        "proteins"
    ]]))
    rownames(ScIGMA_data$mae[["proteins"]]) <- safe_rownames
    ScIGMA_data$seurat_object <- ScIGMA:::protein_run_pca(
        ScIGMA_data,
        norm_method = params$protein_normalization$normalization_method,
        seed = params$seed
    )

    # 7. Filter CNV
    message("Filtering CNV...")
    filtered_data <- ScIGMA:::filter_cnv_matrix_by_completeness(
        ScIGMA_data,
        amp_completeness = params$cnv_filtering$cnv_ampCompleteness,
        amp_readDepth = params$cnv_filtering$cnv_ampReadDepth,
        amp_meanCellRead = params$cnv_filtering$cnv_meanCellReadDepth
    )
    ScIGMA_data$cnv_dp_filtered <- filtered_data
    ScIGMA_data$is_cnv_filtered <- TRUE

    ploidy_data <- ScIGMA:::process_cnv_to_clonal_profile(
        ScIGMA_data$cnv_dp_filtered,
        active_clones,
        diploid_ref = params$cnv_clonal_inference$ref_clone,
        exclude_clone = "small"
    )

    # Change R6 object
    ScIGMA_data$ploidy.mtx <- ploidy_data

    # 8. scADT-seq gating
    message("scADT-seq gating...")
    if (!is.null(manual_gates)) {
        message("Injecting manual scADT-seq gates...")
        ScIGMA_data$protein_gating_tree <- manual_gates

        # Translate to protein_gates for plotting functions
        gates_list <- manual_gates$gates_list
        meta_list <- manual_gates$meta_list
        assay_colnames <- colnames(SummarizedExperiment::assay(
            ScIGMA_data$mae[["proteins"]],
            "counts"
        ))

        protein_gates <- list()
        for (gate_id in names(gates_list)) {
            if (gate_id == "root") {
                next
            }
            gate_name <- meta_list[[gate_id]]$name
            cell_indices <- gates_list[[gate_id]]
            protein_gates[[gate_name]] <- assay_colnames[cell_indices]
        }
        ScIGMA_data$protein_gates <- protein_gates
    }

    # 9. Run UMAP
    message("Running UMAP...")
    ScIGMA:::scigma_log_seed("UMAP", params$seed, ScIGMA_data)
    ScIGMA_data$seurat_object <- Seurat::RunUMAP(
        ScIGMA_data$seurat_object,
        features = params$protein_umap$umap_features,
        min.dist = params$protein_umap$umap_min_dist,
        n.neighbors = params$protein_umap$umap_n_neighbors,
        seed.use = params$seed
    )

    # 10. Unsupervised clustering
    message("Unsupervised clustering...")
    ScIGMA_data <- ScIGMA:::run_protein_clustering(
        obj = ScIGMA_data,
        resolution = params$unsupervised_custering$resolution,
        seed = params$seed
    )

    return(ScIGMA_data)
}

#' Write where the COMPASS genotypes come from
#'
#' After COMPASS every genotype is the one of the cell's node of the tree. The
#' table counts, overall, per variant and per clone, the native and imputed
#' calls (see `?ScIGMA::summarise_genotype_origin`).
#' @param ScIGMA_obj Processed ScIGMA object (after COMPASS).
#' @param path Output file
#' @return The path of the written file
write_genotype_origin <- function(
    ScIGMA_obj,
    path = "results/genotype_origin.csv"
) {
    dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
    tables <- ScIGMA:::genotype_provenance_tables(ScIGMA_obj)
    utils::write.csv(
        ScIGMA:::provenance_csv_table(tables),
        path,
        row.names = FALSE
    )
    path
}

#' Write the software versions and the seeds of the run
#' @param ScIGMA_obj Processed ScIGMA object, whose `seed_log` lists the seeds
#'   logged by the analysis (also makes this step depend on the analysis).
#' @param params Parsed YAML configuration list
#' @param path Output file
#' @return The path of the written file
write_session_info <- function(
    ScIGMA_obj,
    params,
    path = "results/session_info.txt"
) {
    dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
    seed_log <- ScIGMA_obj$seed_log
    writeLines(
        c(
            paste0(
                "ScIGMA version: ",
                as.character(utils::packageVersion("ScIGMA"))
            ),
            paste0("Run time: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
            paste0("Seed (config.yml): ", params$seed),
            paste0(
                "Minimum share of native genotype calls per cell (config.yml, native_support$min_pct): ",
                if (is.null(params$native_support$min_pct)) 0 else params$native_support$min_pct
            ),
            "Seeds logged by the analysis (step: seed):",
            if (length(seed_log) > 0) {
                paste0("  ", names(seed_log), ": ", unlist(seed_log))
            } else {
                "  none recorded"
            },
            "",
            utils::capture.output(utils::sessionInfo())
        ),
        path
    )
    path
}
