# The options that say where a genotype comes from (native or imputed) are offered once
# COMPASS has run, and not before: they are absent from the interface (not greyed out),
# they appear when COMPASS completes and they go when its results are purged.

# What COMPASS adds to the object: the metadata (the assay of the imputed genotypes is there)
compass_metadata <- function() list(target_variants = origin_variant_ids()[1:4], seed = 1L)

test_that("the CNV tab offers the native share of the clone in its title only after COMPASS", {
    flags <- c(
        "dnaVariant_selected", "dataLoaded", "dna_clones_renamed", "CNV_filtered", "compass_completed",
        "CNV_ploidy_computed", "CNV_ui_cnv_plot_parameters_rendered",
        "CNV_ui_cnv_plot_additionalParameters_rendered"
    )
    obj <- origin_module_object(with_cnv = TRUE)
    obj$is_cnv_filtered <- FALSE
    S4Vectors::metadata(obj$mae)$compass <- NULL
    shiny::testServer(
        mod_analysis_CNV_server,
        args = list(ScIGMA_data = obj),
        {
            do.call(gargoyle::init, as.list(flags))
            session$flushReact()
            html <- as.character(output$cnv_processing$html)
            expect_match(html, "cnv_ampCompleteness", fixed = TRUE) # the rest of the controls is there
            expect_false(grepl("cnv_show_origin", html, fixed = TRUE))
            expect_false(grepl("cnv_min_native_pct", html, fixed = TRUE))

            S4Vectors::metadata(ScIGMA_data$mae)$compass <- compass_metadata()
            gargoyle::trigger("compass_completed")
            session$flushReact()
            html <- as.character(output$cnv_processing$html)
            expect_match(html, "cnv_show_origin", fixed = TRUE)
            expect_match(html, "cnv_min_native_pct", fixed = TRUE)
        }
    )
})

test_that("the protein tab offers the native share of the clones only after COMPASS", {
    flags <- c(
        "dnaVariant_filtered", "compass_completed", "umap_computed", "dataLoaded", "dnaVariant_selected",
        "dna_clones_renamed", "protein_normalized", "launch_umap", "clusters_computed", "gating_updated"
    )
    obj <- origin_module_object()
    S4Vectors::metadata(obj$mae)$variant_filter <- "filtered"
    S4Vectors::metadata(obj$mae)$compass <- NULL
    withCallingHandlers(
        shiny::testServer(
            mod_analysis_Protein_server,
            args = list(ScIGMA_data = obj),
            {
                do.call(gargoyle::init, as.list(flags))
                session$flushReact()
                html <- as.character(output$protein_main_ui$html)
                expect_match(html, "xvar", fixed = TRUE) # the biplot and the heatmap are there
                expect_match(html, "abundance_heatmap-clip", fixed = TRUE)
                for (id in c("biplot_show_origin", "biplot_min_native_pct", "abundance_heatmap-show_origin")) {
                    expect_false(grepl(id, html, fixed = TRUE), info = id)
                }

                S4Vectors::metadata(ScIGMA_data$mae)$compass <- compass_metadata()
                gargoyle::trigger("compass_completed")
                session$flushReact()
                html <- as.character(output$protein_main_ui$html)
                for (id in c("biplot_show_origin", "biplot_min_native_pct", "abundance_heatmap-show_origin")) {
                    expect_match(html, id, fixed = TRUE)
                }
            }
        ),
        warning = function(w) {
            if (grepl("plotly_selected", conditionMessage(w), fixed = TRUE)) {
                invokeRestart("muffleWarning")
            }
        }
    )
})

# The DNA tab with the rows of annotation that the variant table needs
dna_tab_object <- function() {
    obj <- compass_origin_object()
    rowdata <- S4Vectors::DataFrame(
        variant_id = paste0(c("KIT", "NRAS", "TP53", "WT1", "BCOR"), ":", origin_variant_ids()),
        gene = c("KIT", "NRAS", "TP53", "WT1", "BCOR"),
        protein = paste0("p.", c("A", "B", "C", "D", "E")),
        cdna = paste0("c.", 1:5),
        transcript_id = paste0("ENST", 1:5),
        variant_type = "SNV",
        gene_function = "kinase",
        clinvar = "Pathogenic",
        cell_proportion = c(0.9, 0.8, 0.7, 0.6, 0.1),
        row.names = origin_variant_ids()
    )
    experiment <- obj$mae[["dna_variants"]]
    SummarizedExperiment::rowData(experiment) <- rowdata
    obj$mae[["dna_variants"]] <- experiment
    obj
}
run_dna_tab <- function(obj, code) {
    local_mocked_bindings(showNotification = function(ui, ...) invisible(NULL), .package = "shiny")
    suppressWarnings(suppressMessages(shiny::testServer(
        mod_analysis_DNA_server,
        args = list(ScIGMA_data = obj),
        {
            gargoyle::init(
                "dataLoaded", "dnaVariant_filtered", "dnaVariant_selected",
                "dna_clones_renamed", "compass_completed"
            )
            session$flushReact()
            code(environment())
        }
    )))
}

test_that("the DNA tab offers the options of the origin of the heatmap once COMPASS has run, and not after a purge", {
    # With COMPASS results
    run_dna_tab(dna_tab_object(), function(env) {
        with(env, {
            html <- as.character(output$heatmap_origin_controls$html)
            expect_match(html, "heatmap_show_origin", fixed = TRUE)
            expect_match(html, "heatmap_show_clone_native", fixed = TRUE)
            expect_match(html, "Show the native share of each cluster", fixed = TRUE)

            # Apply: the variants are chosen again, the COMPASS results are purged and the options go
            session$setInputs(heatmap_include_all_samples = TRUE, variant_selection_rows_selected = 1:4)
            session$setInputs(btn_filtrer = 1)
            expect_false(has_compass(ScIGMA_data))
            expect_error(output$heatmap_origin_controls, class = "shiny.silent.error")
        })
    })

    # Without: nothing, and the heatmap is drawn as before
    without <- dna_tab_object()
    S4Vectors::metadata(without$mae)$compass <- NULL
    run_dna_tab(without, function(env) {
        with(env, {
            expect_error(output$heatmap_origin_controls, class = "shiny.silent.error")

            # A file loaded after COMPASS ran in the session, or COMPASS results that come with the
            # object, are read when the data are loaded
            S4Vectors::metadata(ScIGMA_data$mae)$compass <- compass_metadata()
            gargoyle::trigger("dataLoaded")
            session$flushReact()
            expect_match(as.character(output$heatmap_origin_controls$html), "heatmap_show_origin", fixed = TRUE)
            S4Vectors::metadata(ScIGMA_data$mae)$compass <- NULL
            gargoyle::trigger("dataLoaded")
            session$flushReact()
            expect_error(output$heatmap_origin_controls, class = "shiny.silent.error")
        })
    })
})
