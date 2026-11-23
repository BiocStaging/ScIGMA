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
    expect_match(p$labels$caption, "native 66%, imputed 34%", fixed = TRUE)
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

    # c4 leaves the analysis: clone_02 is c5 (3 native, 1 imputed) and c6 (1 native, 3 imputed, one of
    # them a native call that the tree changes), so 4 native calls of 8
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

# Threshold of native support. At 50%, c6 (25% native) and c8 (0%) are below it. What stays:
# clone_01 = c1-c3 (n = 3, 75%), clone_02 = c4 and c5 (n = 2, 7 native calls of 8 = 88%, 87.5
# rounded to even), clone_03 = c7 (n = 1, 100%). Over the six cells: 20 native and 4 imputed calls
# of 24 (one of them a native call that the tree changes).
label_02_kept <- "clone_02 (n = 2; 88% native)"
label_03_kept <- "clone_03 (n = 1; 100% native)"

test_that("the UMAP of the clones leaves out the cells below the threshold, or greys them", {
    withr::local_pdf(tempfile(fileext = ".pdf"))
    obj <- origin_figure_object()

    removed <- generate_multi_umap_dna_clones(obj, min_native_pct = 50, below_threshold = "remove")
    expect_identical(rownames(removed$data), paste0("c", c(1:5, 7)))
    expect_setequal(removed$data$dna_clones, c(label_01, label_02_kept, label_03_kept))
    expect_match(removed$labels$caption, "native 83%", fixed = TRUE)
    expect_match(removed$labels$caption, "imputed 17% (24 calls)", fixed = TRUE)
    expect_match(removed$labels$caption, "Cells below 50% native genotype calls: left out (n = 2)", fixed = TRUE)

    greyed <- generate_multi_umap_dna_clones(obj, min_native_pct = 50) # "grey" is the default
    expect_identical(nrow(greyed$data), 8L)
    expect_identical(
        greyed$data$dna_clones[c(6, 8)],
        rep("Below 50% native (n = 2)", 2L)
    )
    expect_identical(greyed$data$dna_clones[7], label_03_kept)
    layer <- ggplot2::ggplot_build(greyed)$data[[1]]
    expect_identical(layer$colour[c(6, 8)], rep("#b0b0b0", 2L))
    expect_identical(layer$colour[1], "#112233") # the colours of the clones are kept
    expect_match(greyed$labels$caption, "greyed out (n = 2)", fixed = TRUE)
    expect_no_error(ggplot2::ggplotGrob(greyed))

    # Without the colours of the clones the grey is still the grey
    obj$dna_clone_colors <- NULL
    no_colours <- ggplot2::ggplot_build(generate_multi_umap_dna_clones(obj, min_native_pct = 50))$data[[1]]
    expect_identical(no_colours$colour[c(6, 8)], rep("#b0b0b0", 2L))

    # No threshold: the figure of before; the cells below a threshold of 0 do not exist
    expect_identical(
        generate_multi_umap_dna_clones(origin_figure_object(), min_native_pct = 0)$data$dna_clones,
        generate_multi_umap_dna_clones(origin_figure_object())$data$dna_clones
    )
    expect_error(generate_multi_umap_dna_clones(origin_figure_object(), min_native_pct = 101), "No cell has at least 101%")
    expect_error(generate_multi_umap_dna_clones(origin_figure_object(), below_threshold = "hide"), "arg")
})

test_that("the threshold says what it left out even when the origin is not shown, and spares the native clones", {
    withr::local_pdf(tempfile(fileext = ".pdf"))
    obj <- origin_figure_object()
    plain <- generate_multi_umap_dna_clones(obj, show_origin = FALSE, min_native_pct = 50, below_threshold = "remove")
    expect_identical(plain$labels$caption, "Cells below 50% native genotype calls: left out (n = 2)")
    expect_setequal(plain$data$dna_clones, c("clone_01", "clone_02", "clone_03"))
    expect_identical(nrow(plain$data), 6L)

    # The clones built from the native calls are native: nothing to leave out
    obj$dna.clones_pre_compass <- stats::setNames(
        factor(c("clone_01", "clone_01", "clone_02", "clone_02")), c("c1", "c3", "c4", "c7")
    )
    native <- generate_multi_umap_dna_clones(obj, use_compass = FALSE, min_native_pct = 100)
    expect_setequal(native$data$dna_clones, c("clone_01", "clone_02", "Missing"))
    expect_false(grepl("Cells below", native$labels$caption, fixed = TRUE))
    expect_identical(nrow(native$data), 8L)
})

test_that("the barplots of the clones leave out the cells below the threshold instead of counting them as missing", {
    withr::local_pdf(tempfile(fileext = ".pdf"))
    obj <- origin_figure_object()
    per_cluster <- generate_multi_barplot_clones_per_cluster(obj, min_native_pct = 50)
    data <- per_cluster$data
    pct <- function(cluster, clone) data$Percentage[data$Cluster == cluster & data$Clone == clone]
    # cluster 0 is c1-c4: three cells of clone_01 and c4; cluster 1 is c5 and c7 (c6 and c8 are out)
    expect_equal(pct("0", label_01), 75)
    expect_equal(pct("0", label_02_kept), 25)
    expect_equal(pct("1", label_02_kept), 50)
    expect_equal(pct("1", label_03_kept), 50)
    expect_identical(sum(data$Count), 6L)
    expect_false("Missing" %in% as.character(data$Clone))
    expect_match(per_cluster$labels$caption, "Cells below 50% native genotype calls: left out (n = 2)", fixed = TRUE)
    expect_match(per_cluster$labels$caption, "native 83%", fixed = TRUE)
    expect_no_error(ggplot2::ggplotGrob(per_cluster))

    per_gate <- generate_multi_barplot_clones_per_gate(obj, min_native_pct = 50)
    gate_data <- per_gate$data
    expect_identical(sum(gate_data$Count), 6L)
    expect_false("Missing" %in% as.character(gate_data$Clone))
    expect_setequal(as.character(gate_data$Clone), c(label_01, label_02_kept, label_03_kept))
    expect_match(per_gate$labels$caption, "left out (n = 2)", fixed = TRUE)

    expect_error(generate_multi_barplot_clones_per_cluster(obj, min_native_pct = 101), "No cell has at least")
    expect_error(generate_multi_barplot_clones_per_gate(obj, min_native_pct = 101), "No cell has at least")
    # Off: the figure of before
    expect_identical(
        generate_multi_barplot_clones_per_cluster(obj, min_native_pct = 0)$data,
        generate_multi_barplot_clones_per_cluster(obj)$data
    )
})

test_that("the protein heatmap leaves out the cells below the threshold and says so in its legend", {
    obj <- origin_module_object()
    # origin_module_object: the proteins of c1-c8; clones as above. At 50%, c6 and c8 are left out
    ht <- generate_protein_heatmap(obj, mode = "cells", min_native_pct = 50)
    expect_identical(sort(colnames(ht@matrix)), paste0("c", c(1:5, 7)))
    expect_identical(
        as.character(ht@column_title),
        c("clone_01\nn = 3; 75% native", "clone_02\nn = 2; 88% native", "clone_03\nn = 1; 100% native")
    )
    expect_identical(ht@matrix_legend_param$title, "z-score\nCells below 50% native:\nleft out (n = 2)")
    expect_identical(ht@name, "z-score")
    expect_identical(
        ht@top_annotation@anno_list[["Native (%)"]]@fun@var_env$value,
        c(100, 50, 75, 100, 75, 100)[match(colnames(ht@matrix), paste0("c", c(1, 2, 3, 4, 5, 7)))]
    )

    clones <- generate_protein_heatmap(obj, mode = "clones", min_native_pct = 50)
    expect_identical(colnames(clones@matrix), c("clone_01", "clone_02", "clone_03"))
    expect_identical(
        clones@top_annotation@anno_list[["Native (%)"]]@fun@var_env$value[match(c("clone_01", "clone_02", "clone_03"), colnames(clones@matrix))],
        c(75, 87.5, 100)
    )

    # The z-scores are those of the cells that stay in the full heatmap: the threshold only chooses cells
    full <- generate_protein_heatmap(obj, mode = "cells", cluster_within_clones = FALSE, cluster_proteins = FALSE)
    restricted <- generate_protein_heatmap(
        obj, mode = "cells", cluster_within_clones = FALSE, cluster_proteins = FALSE, min_native_pct = 50
    )
    expect_equal(restricted@matrix, full@matrix[, colnames(restricted@matrix)])

    plain <- generate_protein_heatmap(obj, mode = "cells", show_origin = FALSE, min_native_pct = 50)
    expect_identical(as.character(plain@column_title), c("clone_01\nn = 3", "clone_02\nn = 2", "clone_03\nn = 1"))
    expect_identical(plain@matrix_legend_param$title, "z-score\nCells below 50% native:\nleft out (n = 2)")
    expect_identical(generate_protein_heatmap(obj, mode = "cells")@matrix_legend_param$title, "z-score")
    expect_error(generate_protein_heatmap(obj, min_native_pct = 101), "No cell has at least 101%")
    grDevices::pdf(NULL)
    withr::defer(grDevices::dev.off())
    expect_no_error(ComplexHeatmap::draw(ht))
})

test_that("the protein biplot greys or leaves out the cells below the threshold", {
    obj <- origin_module_object()
    biplot <- function(...) {
        plotly::plotly_build(generate_protein_biplot(
            obj, "P1", "P2",
            color_genotype = c("clone_01", "clone_02", "clone_03"), ...
        ))
    }
    n_points <- function(p) vapply(p$x$data, function(trace) length(trace$x), integer(1))
    names_of <- function(p) vapply(p$x$data, function(trace) trace$name, character(1))

    greyed <- biplot(min_native_pct = 50)
    expect_identical(sort(names_of(greyed)), sort(c(label_01, label_02_kept, label_03_kept, "Below 50% native (n = 2)")))
    expect_identical(unname(n_points(greyed)[names_of(greyed) == "Below 50% native (n = 2)"]), 2L)
    expect_identical(sum(n_points(greyed)), 8L)
    grey_trace <- greyed$x$data[[which(names_of(greyed) == "Below 50% native (n = 2)")]]
    expect_identical(grey_trace$marker$color[[1]], "rgba(176,176,176,1)") # #b0b0b0
    expect_match(greyed$x$layout$title$text, "Cells below 50% native genotype calls: greyed out (n = 2)", fixed = TRUE)
    expect_match(greyed$x$layout$title$text, "<br>", fixed = TRUE)

    removed <- biplot(min_native_pct = 50, below_threshold = "remove")
    expect_identical(sum(n_points(removed)), 6L)
    expect_false(any(grepl("Below", names_of(removed), fixed = TRUE)))
    expect_match(removed$x$layout$title$text, "left out (n = 2)", fixed = TRUE)

    # Off: the clones of before
    expect_identical(sum(n_points(biplot())), 8L)
    expect_false(grepl("Cells below", biplot()$x$layout$title$text, fixed = TRUE))
    expect_error(
        generate_protein_biplot(obj, "P1", "P2", color_genotype = "clone_01", min_native_pct = 101),
        "No cell has at least 101%"
    )
})

test_that("the CNV heatmap and lineplot say how many cells the CNV analysis left out", {
    withr::local_pdf(tempfile(fileext = ".pdf"))
    obj <- origin_module_object(with_cnv = TRUE)
    obj$cnv.active.clones <- cnv_active_clones(obj, origin_clones(), 50) # c6 and c8 are left out
    expect_identical(cnv_native_note(obj), "Cells below 50% native genotype calls: left out (n = 2)")

    ht <- generate_cnv_heatmap_filtered(obj)
    expect_identical(
        ht@matrix_legend_param$title,
        paste(c("Ploidy", strwrap(cnv_native_note(obj), width = 26)), collapse = "\n")
    )
    expect_identical(ht@name, "Ploidy")
    # The clones are counted without the cells left out: clone_02 is c4 and c5
    expect_identical(as.character(ht@row_title), c(label_01, label_02_kept, label_03_kept))
    expect_no_error(ComplexHeatmap::draw(ht))

    line <- plotly::plotly_build(generate_cnv_lineplot_filtered(obj, clone = "clone_02", projection_type = "Position"))
    expect_match(line$x$layout$title$text, label_02_kept, fixed = TRUE)
    expect_match(line$x$layout$title$text, "left out (n = 2)", fixed = TRUE)

    # Nothing left out: the legend and the title are those of before
    obj$cnv.active.clones <- origin_clones()
    expect_identical(generate_cnv_heatmap_filtered(obj)@matrix_legend_param$title, "Ploidy")
    expect_false(grepl("left out", plotly::plotly_build(
        generate_cnv_lineplot_filtered(obj, clone = "clone_02", projection_type = "Position")
    )$x$layout$title$text, fixed = TRUE))
})

test_that("the CNV tab offers the minimum of native support once COMPASS has run, and applies it with the filters", {
    obj <- origin_module_object(with_cnv = TRUE)
    obj$is_cnv_filtered <- FALSE
    flags <- c(
        "dnaVariant_selected", "dataLoaded", "dna_clones_renamed", "CNV_filtered",
        "CNV_ploidy_computed", "CNV_ui_cnv_plot_parameters_rendered",
        "CNV_ui_cnv_plot_additionalParameters_rendered"
    )
    shiny::testServer(
        mod_analysis_CNV_server,
        args = list(ScIGMA_data = obj),
        {
            do.call(gargoyle::init, as.list(flags))
            session$flushReact()
            html <- as.character(output$cnv_processing$html)
            expect_match(html, "cnv_min_native_pct", fixed = TRUE)
        }
    )

    # Before COMPASS every genotype is native: the control is not there
    no_compass <- origin_module_object(with_cnv = TRUE)
    S4Vectors::metadata(no_compass$mae)$compass <- NULL
    shiny::testServer(
        mod_analysis_CNV_server,
        args = list(ScIGMA_data = no_compass),
        {
            do.call(gargoyle::init, as.list(flags))
            session$flushReact()
            expect_false(grepl("cnv_min_native_pct", as.character(output$cnv_processing$html), fixed = TRUE))
        }
    )
})

test_that("the protein tab offers the minimum of native support for the biplot and the heatmap", {
    obj <- origin_module_object()
    S4Vectors::metadata(obj$mae)$variant_filter <- "filtered"
    protein_flags <- c(
        "dnaVariant_filtered", "compass_completed", "umap_computed", "dataLoaded", "dnaVariant_selected",
        "dna_clones_renamed", "protein_normalized", "launch_umap", "clusters_computed", "gating_updated"
    )
    withCallingHandlers(
        shiny::testServer(
            mod_analysis_Protein_server,
            args = list(ScIGMA_data = obj),
            {
                do.call(gargoyle::init, as.list(protein_flags))
                session$flushReact()
                html <- as.character(output$protein_main_ui$html)
                expect_match(html, "biplot_min_native_pct", fixed = TRUE)
                expect_match(html, "biplot_below_native", fixed = TRUE)
                expect_match(html, "abundance_heatmap-min_native_pct", fixed = TRUE)

                session$setInputs(
                    xvar = "P1", yvar = "P2", logx = FALSE, logy = FALSE,
                    color_genotype = "clone_02", biplot_show_origin = TRUE,
                    biplot_min_native_pct = 50, biplot_below_native = "grey"
                )
                greyed <- widget_text(output$biplot)
                expect_match(greyed, "Below 50% native (n = 2)", fixed = TRUE)
                expect_match(greyed, "clone_02 (n = 2; 88% native)", fixed = TRUE)
                expect_match(greyed, "greyed out (n = 2)", fixed = TRUE)

                session$setInputs(biplot_below_native = "remove")
                removed <- widget_text(output$biplot)
                expect_false(grepl("Below 50% native", removed, fixed = TRUE))
                expect_match(removed, "left out (n = 2)", fixed = TRUE)

                session$setInputs(biplot_min_native_pct = 0)
                expect_false(grepl("left out|greyed out", widget_text(output$biplot)))
            }
        ),
        warning = function(w) {
            if (grepl("plotly_selected", conditionMessage(w), fixed = TRUE)) {
                invokeRestart("muffleWarning")
            }
        }
    )

    # The heatmap module reads the slider
    shiny::testServer(
        mod_protein_heatmap_server,
        args = list(ScIGMA_data = origin_module_object()),
        {
            do.call(gargoyle::init, as.list(c(
                "protein_normalized", "dnaVariant_filtered", "dnaVariant_selected",
                "dna_clones_renamed", "compass_completed"
            )))
            session$flushReact()
            expect_identical(ncol(heatmap_object()@matrix), 8L)
            session$setInputs(min_native_pct = 50)
            expect_identical(sort(colnames(heatmap_object()@matrix)), paste0("c", c(1:5, 7)))
            session$setInputs(min_native_pct = 100)
            expect_identical(sort(colnames(heatmap_object()@matrix)), c("c1", "c4", "c7"))
            session$setInputs(min_native_pct = NULL)
            expect_identical(ncol(heatmap_object()@matrix), 8L)
        }
    )
    ui <- as.character(mod_protein_heatmap_ui("h", compass = TRUE))
    expect_match(ui, "h-min_native_pct", fixed = TRUE)
    expect_false(grepl("min_native_pct", as.character(mod_protein_heatmap_ui("h")), fixed = TRUE))
})
