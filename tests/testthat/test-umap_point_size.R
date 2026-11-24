# The points of every UMAP are 40% smaller than they were (0.6 of the former size);
# the scatter plots that are not UMAPs keep theirs.

# The size of the points of a ggplot2 figure (first layer) and of the traces of a plotly one
gg_point_size <- function(p) p$layers[[1L]]$aes_params$size
plotly_marker_sizes <- function(widget) {
    traces <- jsonlite::fromJSON(widget_text(widget), simplifyVector = FALSE)$x$data
    unique(unlist(lapply(traces, function(trace) trace$marker$size)))
}
plotly_built_sizes <- function(p) {
    unique(unlist(lapply(plotly::plotly_build(p)$x$data, function(trace) trace$marker$size)))
}

test_that("the size of the points of a UMAP is 0.6 of the former size", {
    expect_equal(umap_point_scale, 0.6)
    expect_equal(umap_point_size(1.5), 0.9)
    expect_equal(umap_point_size(1.2), 0.72)
    expect_equal(umap_point_size(5), 3)
    expect_equal(umap_point_size(c(1.5, 5)), c(0.9, 3))
    # 40% below
    expect_equal(1 - umap_point_size(5) / 5, 0.4)
})

test_that("the UMAPs of the proteins have smaller points", {
    withr::local_pdf(tempfile(fileext = ".pdf"))
    obj <- origin_module_object()
    expect_equal(gg_point_size(generate_protein_umap(obj)), 0.9)
    expect_equal(gg_point_size(generate_protein_umap_markers(obj, c("P1", "P2"))), 0.72)
    expect_equal(gg_point_size(generate_protein_umap_gating(obj)), 0.9)
    expect_equal(gg_point_size(generate_protein_umap_clustering(obj)), 0.9)
})

test_that("the UMAPs of the DNA clones and genotypes have smaller points", {
    withr::local_pdf(tempfile(fileext = ".pdf"))
    obj <- origin_module_object()
    v1 <- origin_variant_ids()[1]
    expect_equal(gg_point_size(generate_multi_umap_dna_clones(obj)), 0.9)
    expect_equal(gg_point_size(generate_multi_umap_dna_clones(obj, show_origin = FALSE)), 0.9)
    expect_equal(gg_point_size(generate_multi_umap_dna_genotype(obj, v1)), 0.9) # with the origin
    expect_equal(gg_point_size(generate_multi_umap_dna_genotype(obj, v1, show_origin = FALSE)), 0.9)

    # The plotly UMAP of a genotype, shared with the multi-omics tab
    data <- genotype_umap_data(obj, v1, use_compass = TRUE, show_origin = TRUE)
    expect_equal(plotly_built_sizes(genotype_umap_plotly(data)), 3)
    expect_equal(plotly_built_sizes(genotype_umap_plotly(genotype_umap_data(obj, v1, TRUE, show_origin = FALSE))), 3)
})

test_that("the scatter plot of the gating is not a UMAP: its points keep their size", {
    obj <- origin_module_object()
    biplot <- generate_protein_biplot(obj, "P1", "P2", show_origin = FALSE)
    expect_equal(plotly_built_sizes(biplot), 5)
})

test_that("the UMAPs of the application have smaller points", {
    obj <- origin_module_object()
    S4Vectors::metadata(obj$mae)$variant_filter <- "filtered"
    flags <- c(
        "dnaVariant_filtered", "compass_completed", "umap_computed", "dataLoaded", "dnaVariant_selected",
        "dna_clones_renamed", "protein_normalized", "launch_umap", "clusters_computed", "gating_updated"
    )
    withCallingHandlers(
        shiny::testServer(
            mod_analysis_Protein_server,
            args = list(ScIGMA_data = obj),
            {
                do.call(gargoyle::init, as.list(flags))
                session$flushReact()
                # The general UMAP, interactive and for the download
                gargoyle::trigger("umap_computed")
                session$flushReact()
                expect_equal(plotly_marker_sizes(output$umap_plot_build), 3)
                withr::local_pdf(tempfile(fileext = ".pdf"))
                expect_equal(gg_point_size(ScIGMA_data$umaps$umap_protein_general), 0.9)

                # The markers: none chosen, then two
                session$setInputs(protein_umap_markers = "None", protein_umap_markers_bttn = 1)
                expect_equal(gg_point_size(ScIGMA_data$umaps$umap_protein_markers), 0.72)
                session$setInputs(protein_umap_markers = c("P1", "P2"), protein_umap_markers_bttn = 2)
                expect_equal(gg_point_size(ScIGMA_data$umaps$umap_protein_markers), 0.72)

                # The projection of the gates
                session$setInputs(umap_clones_to_project = c("g1", "g2"), project_clones_btn = 1)
                expect_equal(plotly_marker_sizes(output$umap_plot_biplot_clones), 3)
            }
        ),
        warning = function(w) {
            if (grepl("plotly_selected", conditionMessage(w), fixed = TRUE)) {
                invokeRestart("muffleWarning")
            }
        }
    )

    # The UMAP of the DNA clones in the multi-omics tab
    shiny::testServer(
        mod_analysis_multiomics_server,
        args = list(ScIGMA_data = origin_module_object()),
        {
            do.call(gargoyle::init, as.list(c(
                "umap_computed", "dnaVariant_selected", "dna_clones_renamed", "compass_completed",
                "clusters_computed", "gating_updated", "protein_normalized", "dataLoaded"
            )))
            session$flushReact()
            session$setInputs(ptnUMAP_DNA_acc_gtMtx_choice = TRUE, show_origin_clones = TRUE)
            expect_equal(plotly_marker_sizes(output$ptnUMAP_DNA_acc_dnaClones_plot), 3)
        }
    )
})
