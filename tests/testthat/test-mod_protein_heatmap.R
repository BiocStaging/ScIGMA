# The protein heatmap, next to the ridge plot in the protein tab.

heatmap_flags <- c(
    "protein_normalized", "dnaVariant_filtered", "dnaVariant_selected",
    "dna_clones_renamed", "compass_completed"
)

test_that("the height follows the number of proteins and the mode", {
    expect_identical(protein_heatmap_height(10, "cells"), 420L) # the minimum
    expect_identical(protein_heatmap_height(45, "cells"), 16L * 45L + 230L)
    expect_identical(protein_heatmap_height(45, "clones"), 16L * 45L + 330L)
})

test_that("the controls keep the values they had before the interface was rebuilt", {
    html <- as.character(mod_protein_heatmap_ui("h", compass = TRUE))
    expect_match(html, 'value="cells"[^>]*checked')
    expect_match(html, 'id="h-clip"[^>]*value="3"')
    expect_match(html, 'id="h-max_cells"[^>]*value="2000"')
    expect_match(html, 'id="h-show_origin"[^>]*type="checkbox"[^>]*checked|checked[^>]*id="h-show_origin"') # on by default
    for (control in c("mode", "cluster_proteins", "cluster_within", "cluster_clones", "unassigned", "show_origin", "clip", "max_cells", "plot", "download")) {
        expect_match(html, paste0("h-", control), fixed = TRUE)
    }

    html <- as.character(mod_protein_heatmap_ui(
        "h",
        current = list(mode = "clones", clip = 2, unassigned = TRUE, cluster_clones = FALSE),
        compass = TRUE
    ))
    expect_match(html, 'value="clones"[^>]*checked')
    expect_no_match(html, 'value="cells"[^>]*checked')
    expect_match(html, 'id="h-clip"[^>]*value="2"')
    expect_match(html, 'id="h-unassigned"[^>]*type="checkbox"[^>]*checked|checked[^>]*id="h-unassigned"')
    expect_no_match(html, 'id="h-cluster_clones"[^>]*checked')

    off <- as.character(mod_protein_heatmap_ui("h", current = list(show_origin = FALSE), compass = TRUE))
    expect_no_match(off, 'id="h-show_origin"[^>]*checked')
})

test_that("the option of the native share is offered once COMPASS has run, and not before", {
    before <- as.character(mod_protein_heatmap_ui("h"))
    expect_false(grepl("h-show_origin", before, fixed = TRUE))
    expect_false(grepl("native", before, ignore.case = TRUE))
    for (control in c("mode", "cluster_proteins", "clip", "max_cells", "plot", "download")) {
        expect_match(before, paste0("h-", control), fixed = TRUE) # the other controls are there
    }
    expect_match(as.character(mod_protein_heatmap_ui("h", compass = TRUE)), "h-show_origin", fixed = TRUE)
})

test_that("without variant clusters the module says so and draws nothing", {
    obj <- protein_heatmap_object()
    obj$dna.clones <- NULL
    shiny::testServer(
        mod_protein_heatmap_server,
        args = list(ScIGMA_data = obj),
        {
            do.call(gargoyle::init, as.list(heatmap_flags))
            session$flushReact()
            expect_match(as.character(output$message$html), "no variant clusters yet")
            expect_error(heatmap_object(), class = "shiny.silent.error")
            expect_error(output$plot, class = "shiny.silent.error")
        }
    )
})

test_that("the heatmap follows the controls and the state of the analysis", {
    obj <- protein_heatmap_object()
    shiny::testServer(
        mod_protein_heatmap_server,
        args = list(ScIGMA_data = obj),
        {
            do.call(gargoyle::init, as.list(heatmap_flags))
            session$flushReact()

            # Default: one column per cell of a clone that can be shown
            expect_match(as.character(output$message$html), "clusters of the selected variants")
            ht <- heatmap_object()
            expect_s4_class(ht, "Heatmap")
            expect_identical(colnames(ht@matrix), paste0("cell", 1:11))
            expect_true(ht@row_dend_param$cluster)
            expect_true(ht@column_dend_param$cluster)

            # The plot is drawn
            expect_gt(output$plot$width, 0)
            expect_identical(output$plot$height, protein_heatmap_height(4, "cells"))

            session$setInputs(cluster_proteins = FALSE, cluster_within = FALSE)
            expect_false(heatmap_object()@row_dend_param$cluster)
            expect_false(heatmap_object()@column_dend_param$cluster)

            session$setInputs(unassigned = TRUE)
            expect_identical(ncol(heatmap_object()@matrix), 13L) # + the 2 unassigned cells

            # Pseudo-bulk mode, and its own clustering switch
            session$setInputs(mode = "clones")
            expect_identical(colnames(heatmap_object()@matrix), c("clone_02", "clone_01", "clone_03", "unassigned"))
            expect_identical(output$plot$height, protein_heatmap_height(4, "clones"))
            session$setInputs(cluster_clones = FALSE)
            expect_false(heatmap_object()@column_dend_param$cluster)
            session$setInputs(cluster_clones = TRUE)
            expect_true(heatmap_object()@column_dend_param$cluster)

            # The numbers wait for the end of the typing
            session$setInputs(clip = 1)
            expect_gt(max(abs(heatmap_object()@matrix)), 0)
            session$elapse(600)
            attr_breaks <- attr(heatmap_object()@matrix_color_mapping@col_fun, "breaks")
            expect_lte(max(abs(attr_breaks)), 1)

            # After COMPASS the clones are the COMPASS ones
            S4Vectors::metadata(obj$mae)$compass <- list(seed = 1L)
            gargoyle::trigger("compass_completed")
            session$flushReact()
            expect_match(as.character(output$message$html), "COMPASS clones")
        }
    )
})

test_that("the plot is taller with more proteins, and in the pseudo-bulk mode", {
    obj <- protein_heatmap_object(extra_proteins = 30L)
    shiny::testServer(
        mod_protein_heatmap_server,
        args = list(ScIGMA_data = obj),
        {
            do.call(gargoyle::init, as.list(heatmap_flags))
            session$flushReact()
            expect_identical(output$plot$height, 16L * 34L + 230L)
            session$setInputs(mode = "clones")
            expect_identical(output$plot$height, 16L * 34L + 330L)
        }
    )
})

test_that("the cells per clone bound is applied after the typing", {
    obj <- protein_heatmap_object()
    shiny::testServer(
        mod_protein_heatmap_server,
        args = list(ScIGMA_data = obj),
        {
            do.call(gargoyle::init, as.list(heatmap_flags))
            session$flushReact()
            session$setInputs(max_cells = 3)
            session$elapse(600)
            expect_identical(ncol(heatmap_object()@matrix), 7L) # 3 + 3 + 1
            expect_identical(
                as.character(heatmap_object()@column_title),
                c("clone_02\nn = 3 of 6", "clone_01\nn = 3 of 4", "clone_03\nn = 1")
            )
        }
    )
})

test_that("an input that cannot be used, or an error of the heatmap, is shown in place of the plot", {
    obj <- protein_heatmap_object()
    shiny::testServer(
        mod_protein_heatmap_server,
        args = list(ScIGMA_data = obj),
        {
            do.call(gargoyle::init, as.list(heatmap_flags))
            session$flushReact()
            session$setInputs(clip = 0)
            session$elapse(600)
            expect_error(heatmap_object(), "must be positive", class = "shiny.silent.error")

            # Cleared field (NA): the defaults are used
            session$setInputs(clip = NA, max_cells = NA)
            session$elapse(600)
            expect_s4_class(heatmap_object(), "Heatmap")
            session$setInputs(clip = 3)
            session$elapse(600)

            # A clone assignment that no protein cell shares: the error message is the plot
            obj$dna.clones <- stats::setNames(factor(rep("clone_01", 3)), c("x1", "x2", "x3"))
            gargoyle::trigger("dna_clones_renamed")
            session$flushReact()
            expect_s3_class(heatmap_object(), "error")
            expect_error(output$plot, class = "shiny.silent.error")
        }
    )
})

test_that("the heatmap can be downloaded as a PDF", {
    obj <- protein_heatmap_object()
    shiny::testServer(
        mod_protein_heatmap_server,
        args = list(ScIGMA_data = obj),
        {
            do.call(gargoyle::init, as.list(heatmap_flags))
            session$flushReact()
            path <- output$download
            expect_true(file.exists(path))
            expect_identical(rawToChar(readBin(path, "raw", 4L)), "%PDF")
            expect_gt(file.size(path), 2000)

            session$setInputs(mode = "clones")
            clones_path <- output$download
            expect_identical(rawToChar(readBin(clones_path, "raw", 4L)), "%PDF")
        }
    )
})

test_that("the protein tab offers the heatmap next to the ridge plot and keeps the choice", {
    obj <- protein_heatmap_object()
    S4Vectors::metadata(obj$mae)$variant_filter <- "filtered"
    # The gating plot of this module asks for plotly events that are not
    # registered outside a browser: that warning is not what is tested here
    muffle_plotly_events <- function(w) {
        if (grepl("plotly_selected", conditionMessage(w), fixed = TRUE)) {
            invokeRestart("muffleWarning")
        }
    }
    withCallingHandlers(shiny::testServer(
        mod_analysis_Protein_server,
        args = list(ScIGMA_data = obj),
        {
            gargoyle::init(
                "dnaVariant_filtered", "dataLoaded", "compass_completed", "umap_computed",
                "protein_normalized", "clusters_computed", "gating_updated", "launch_umap",
                "dnaVariant_selected", "dna_clones_renamed"
            )
            session$flushReact()
            html <- as.character(output$protein_main_ui$html)
            expect_match(html, "Protein abundance", fixed = TRUE)
            expect_no_match(html, "Protein ridge plot", fixed = TRUE)
            expect_match(html, "Ridge plot", fixed = TRUE)
            expect_match(html, "Heatmap (z-score)", fixed = TRUE)
            expect_match(html, "abundance_view", fixed = TRUE)
            expect_match(html, "abundance_heatmap-mode", fixed = TRUE)
            expect_match(html, "abundance_heatmap-plot", fixed = TRUE)
            expect_match(html, 'value="ridge"[^>]*checked')

            # The interface is rebuilt after a UMAP: the view and the controls stay
            session$setInputs(
                abundance_view = "heatmap",
                `abundance_heatmap-mode` = "clones",
                `abundance_heatmap-clip` = 2
            )
            gargoyle::trigger("umap_computed")
            session$flushReact()
            html <- as.character(output$protein_main_ui$html)
            expect_match(html, 'value="heatmap"[^>]*checked')
            expect_match(html, 'value="clones"[^>]*checked')
            expect_match(html, 'id="[^"]*abundance_heatmap-clip"[^>]*value="2"')

            # The normalization method and the cofactor stay as set (a normalization rebuilds the
            # interface too): rebuilt with the default, the buttons showed DSB after an NSP run
            expect_match(html, 'value="DSB"[^>]*checked')
            session$setInputs(protein_preprocess_normMethod = "asinh", protein_preprocess_asinhCofactor = 150)
            gargoyle::trigger("umap_computed")
            session$flushReact()
            html <- as.character(output$protein_main_ui$html)
            expect_match(html, 'value="asinh"[^>]*checked')
            expect_no_match(html, 'value="DSB"[^>]*checked')
            expect_match(html, 'id="[^"]*protein_preprocess_asinhCofactor"[^>]*value="150"')
        }
    ), warning = muffle_plotly_events)
})

test_that("after COMPASS the heatmap gives the native share of each clone as a strip, and the checkbox removes it", {
    obj <- origin_module_object()
    shiny::testServer(
        mod_protein_heatmap_server,
        args = list(ScIGMA_data = obj),
        {
            do.call(gargoyle::init, as.list(heatmap_flags))
            session$flushReact()
            expect_match(as.character(output$message$html), "COMPASS clones")
            # The title is the name and the size of the clone; the share is the strip
            expect_identical(as.character(heatmap_object()@column_title[1]), "clone_01\nn = 3")
            expect_true("Native (%)" %in% names(heatmap_object()@top_annotation@anno_list))

            session$setInputs(show_origin = FALSE)
            expect_identical(as.character(heatmap_object()@column_title[1]), "clone_01\nn = 3")
            expect_false("Native (%)" %in% names(heatmap_object()@top_annotation@anno_list))

            session$setInputs(show_origin = TRUE, mode = "clones")
            expect_true("Native (%)" %in% names(heatmap_object()@top_annotation@anno_list))
        }
    )
})
