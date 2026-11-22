# The figures of clones say how much of each clone rests on native genotypes.
# Clones: clone_01 = c1-c3 (75% native), clone_02 = c4-c6 (67%), clone_03 = c7-c8 (50%).

label_01 <- "clone_01 (n = 3; 75% native)"
label_02 <- "clone_02 (n = 3; 67% native)"
label_03 <- "clone_03 (n = 2; 50% native)"

test_that("the UMAP of the clones labels each clone and says where the clones come from", {
    withr::local_pdf(tempfile(fileext = ".pdf"))
    obj <- origin_figure_object()
    p <- generate_multi_umap_dna_clones(obj)
    expect_identical(p$data$dna_clones, c(rep(label_01, 3), rep(label_02, 3), rep(label_03, 2)))
    expect_identical(p$labels$caption, clone_source_caption(obj, TRUE))
    expect_match(p$labels$caption, "native 66%, imputed 28%, contradicted 6%", fixed = TRUE)
    # The colours stay those of the clones
    layer <- ggplot2::ggplot_build(p)$data[[1]]
    expect_identical(layer$colour, c(rep("#112233", 3), rep("#445566", 3), rep("#778899", 2)))
    expect_no_error(ggplot2::ggplotGrob(p))

    # Without the origin: the names of the clones, no caption
    plain <- generate_multi_umap_dna_clones(obj, show_origin = FALSE)
    expect_identical(unique(plain$data$dna_clones), c("clone_01", "clone_02", "clone_03"))
    expect_null(plain$labels$caption)

    # The native clones: built before COMPASS, from the cells with four native calls
    obj$dna.clones_pre_compass <- stats::setNames(
        factor(c("clone_01", "clone_01", "clone_02", "clone_02")), c("c1", "c3", "c4", "c7")
    )
    native <- generate_multi_umap_dna_clones(obj, use_compass = FALSE)
    expect_setequal(native$data$dna_clones, c("clone_01", "clone_02", "Missing"))
    expect_match(native$labels$caption, "native calls of the cells whose genotypes are all there", fixed = TRUE)
    expect_error(generate_multi_umap_dna_clones(compass_origin_object()), "UMAP not computed")
})

test_that("the barplots of the clones per cluster and per gate carry the labels and the caption", {
    withr::local_pdf(tempfile(fileext = ".pdf"))
    obj <- origin_figure_object()
    per_cluster <- generate_multi_barplot_clones_per_cluster(obj)
    data <- per_cluster$data
    pct <- function(cluster, clone) data$Percentage[data$Cluster == cluster & data$Clone == clone]
    # cluster 0 is c1-c4: clone_01 holds three cells, clone_02 one; cluster 1 is c5-c8
    expect_equal(pct("0", label_01), 75)
    expect_equal(pct("0", label_02), 25)
    expect_equal(pct("1", label_02), 50)
    expect_equal(pct("1", label_03), 50)
    expect_identical(levels(data$Clone), c(label_01, label_02, label_03, "Missing"))
    expect_identical(per_cluster$labels$caption, clone_source_caption(obj, TRUE, paste0("c", 1:8)))
    expect_no_error(ggplot2::ggplotGrob(per_cluster))

    per_gate <- generate_multi_barplot_clones_per_gate(obj)
    expect_true(all(levels(per_gate$data$Clone) %in% c(label_01, label_02, label_03, "Missing")))
    expect_match(per_gate$labels$caption, "Clones: COMPASS", fixed = TRUE)

    plain <- generate_multi_barplot_clones_per_cluster(obj, show_origin = FALSE)
    expect_identical(levels(plain$data$Clone), c("clone_01", "clone_02", "clone_03", "Missing"))
    expect_null(plain$labels$caption)
    expect_null(generate_multi_barplot_clones_per_gate(obj, show_origin = FALSE)$labels$caption)
})

test_that("the protein biplot names the clones with their native share", {
    obj <- origin_module_object()
    p <- plotly::plotly_build(generate_protein_biplot(
        obj, "P1", "P2",
        color_genotype = c("clone_01", "clone_02")
    ))
    traces <- vapply(p$x$data, function(trace) trace$name, character(1))
    expect_setequal(traces, c("Other", label_01, label_02))
    expect_match(p$x$layout$title$text, "Clones: COMPASS", fixed = TRUE)
    expect_match(p$x$layout$legend$title$text, "Clones", fixed = TRUE)
    # The colours of the clones are kept
    colours <- stats::setNames(
        vapply(p$x$data, function(trace) trace$marker$color[[1]], character(1)),
        traces
    )
    expect_identical(unname(colours[label_01]), "rgba(17,34,51,1)") # plotly writes #112233 this way

    plain <- plotly::plotly_build(generate_protein_biplot(
        obj, "P1", "P2",
        color_genotype = c("clone_01", "clone_02"), show_origin = FALSE
    ))
    expect_setequal(vapply(plain$x$data, function(trace) trace$name, character(1)), c("Other", "clone_01", "clone_02"))
    expect_false(grepl("Clones: COMPASS", plain$x$layout$title$text, fixed = TRUE))
})

test_that("the protein heatmap gives the native share of each clone and cell", {
    obj <- origin_module_object()
    ht <- generate_protein_heatmap(obj, mode = "cells")
    expect_identical(
        as.character(ht@column_title),
        c("clone_01\nn = 3; 75% native", "clone_02\nn = 3; 67% native", "clone_03\nn = 2; 50% native")
    )
    expect_identical(names(ht@top_annotation@anno_list), c("Clone", "Native (%)"))
    clones <- generate_protein_heatmap(obj, mode = "clones")
    expect_identical(names(clones@top_annotation@anno_list), c("Clone", "Cells", "Native (%)"))

    plain <- generate_protein_heatmap(obj, mode = "cells", show_origin = FALSE)
    expect_identical(as.character(plain@column_title), c("clone_01\nn = 3", "clone_02\nn = 3", "clone_03\nn = 2"))
    expect_identical(names(plain@top_annotation@anno_list), "Clone")
    expect_identical(
        names(generate_protein_heatmap(obj, mode = "clones", show_origin = FALSE)@top_annotation@anno_list),
        c("Clone", "Cells")
    )
    # Draws without error
    grDevices::pdf(NULL)
    withr::defer(grDevices::dev.off())
    expect_no_error(ComplexHeatmap::draw(ht))
    expect_no_error(ComplexHeatmap::draw(clones))
})

test_that("the CNV heatmap and lineplot name the clones with their native share", {
    obj <- origin_module_object(with_cnv = TRUE)
    ht <- generate_cnv_heatmap_filtered(obj)
    expect_identical(as.character(ht@row_title), c(label_01, label_02, label_03))
    plain <- generate_cnv_heatmap_filtered(obj, show_origin = FALSE)
    expect_identical(as.character(plain@row_title), c("clone_01", "clone_02", "clone_03"))

    line <- plotly::plotly_build(generate_cnv_lineplot_filtered(obj, clone = "clone_02", projection_type = "Position"))
    expect_match(line$x$layout$title$text, label_02, fixed = TRUE)
    plain_line <- plotly::plotly_build(generate_cnv_lineplot_filtered(
        obj, clone = "clone_02", projection_type = "Position", show_origin = FALSE
    ))
    expect_false(grepl("native", plain_line$x$layout$title$text, fixed = TRUE))

    # Without COMPASS results there is no support to give: the clones keep their names
    S4Vectors::metadata(obj$mae)$compass <- NULL
    expect_identical(
        as.character(generate_cnv_heatmap_filtered(obj)@row_title),
        c("clone_01", "clone_02", "clone_03")
    )
})

test_that("the CNV labels follow the clones that the CNV analysis keeps", {
    obj <- origin_module_object(with_cnv = TRUE)
    expect_identical(cnv_clone_labels(obj)[["clone_02"]], label_02)
    expect_identical(unname(cnv_clone_labels(obj, show_origin = FALSE)), c("clone_01", "clone_02", "clone_03"))

    # c4 leaves the analysis: clone_02 is c5 (3 native, 1 imputed) and c6 (1 native, 1 contradicted,
    # 2 imputed), so 4 native calls of 8
    active <- origin_clones()
    active["c4"] <- NA
    obj$cnv.active.clones <- active
    labels <- cnv_clone_labels(obj)
    expect_identical(labels[["clone_02"]], "clone_02 (n = 2; 50% native)")
    expect_identical(labels[["clone_01"]], label_01)

    # No clone of the analysis: the clones of the DNA
    obj$cnv.active.clones <- NULL
    expect_identical(cnv_clone_labels(obj)[["clone_02"]], label_02)
    obj$dna.clones <- NULL
    expect_null(cnv_clone_labels(obj))
})

test_that("the CNV tab offers the native share of the clones, on by default", {
    obj <- origin_module_object(with_cnv = TRUE)
    shiny::testServer(
        mod_analysis_CNV_server,
        args = list(ScIGMA_data = obj),
        {
            do.call(gargoyle::init, as.list(c(
                "dnaVariant_selected", "dataLoaded", "dna_clones_renamed", "CNV_filtered",
                "CNV_ploidy_computed", "CNV_ui_cnv_plot_parameters_rendered",
                "CNV_ui_cnv_plot_additionalParameters_rendered"
            )))
            session$flushReact()
            html <- as.character(output$cnv_processing$html)
            expect_match(html, 'id="[^"]*cnv_show_origin"[^>]*type="checkbox"[^>]*checked')
        }
    )
})

test_that("the protein tab names the clones of the biplot with their native share", {
    obj <- origin_module_object()
    S4Vectors::metadata(obj$mae)$variant_filter <- "filtered" # the tab waits for filtered variants
    protein_flags <- c(
        "dnaVariant_filtered", "compass_completed", "umap_computed", "dataLoaded", "dnaVariant_selected",
        "dna_clones_renamed", "protein_normalized", "launch_umap", "clusters_computed", "gating_updated"
    )
    # plotly warns that the gating plot has no registered selection event; unrelated to the clones
    withCallingHandlers(
        shiny::testServer(
            mod_analysis_Protein_server,
            args = list(ScIGMA_data = obj),
            {
                do.call(gargoyle::init, as.list(protein_flags))
                session$flushReact()
                expect_match(as.character(output$protein_main_ui$html), "biplot_show_origin", fixed = TRUE)
                session$setInputs(
                    xvar = "P1", yvar = "P2", logx = FALSE, logy = FALSE,
                    color_genotype = "clone_02", biplot_show_origin = TRUE
                )
                shown <- widget_text(output$biplot)
                expect_match(shown, "clone_02 (n = 3; 67% native)", fixed = TRUE)
                expect_false(grepl("clone_01", shown, fixed = TRUE)) # not selected: "Other"

                session$setInputs(biplot_show_origin = FALSE)
                plain <- widget_text(output$biplot)
                expect_false(grepl("native)", plain, fixed = TRUE))
                expect_match(plain, "clone_02", fixed = TRUE)
            }
        ),
        warning = function(w) {
            if (grepl("plotly_selected", conditionMessage(w), fixed = TRUE)) {
                invokeRestart("muffleWarning")
            }
        }
    )
})
