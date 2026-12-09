# The multi-omics tab: its genotype figures use the builders of the API and show the origin.

multiomics_flags <- c(
    "umap_computed", "dnaVariant_selected", "dna_clones_renamed", "compass_completed",
    "clusters_computed", "gating_updated", "protein_normalized", "dataLoaded"
)
run_multiomics <- function(obj, code) {
    shiny::testServer(
        mod_analysis_multiomics_server,
        args = list(ScIGMA_data = obj),
        {
            do.call(gargoyle::init, as.list(multiomics_flags))
            session$flushReact()
            code(environment())
        }
    )
}
test_that("the genotypes per protein cluster come from the API figure, with or without the origin", {
    obj <- origin_module_object()
    run_multiomics(obj, function(env) {
        with(env, {
            session$setInputs(
                clusterPtn_DNA_compass_choice = TRUE,
                show_origin_cluster = TRUE,
                selected_clusters_multiomics = c("0", "1")
            )
            shown <- widget_text(output$plot_clust_variants)
            expect_match(shown, "WT | native", fixed = TRUE)
            expect_match(shown, "HET | imputed", fixed = TRUE)
            expect_false(grepl("contradicted", shown, fixed = TRUE))
            expect_match(shown, "Genotypes: COMPASS", fixed = TRUE)

            # One cluster only: one panel, titled with it
            session$setInputs(selected_clusters_multiomics = "1")
            one <- widget_text(output$plot_clust_variants)
            expect_match(one, "<b>Cluster 1</b>", fixed = TRUE)
            expect_false(grepl("<b>Cluster 0</b>", one, fixed = TRUE))

            # The origin off: the genotypes alone, no caption
            session$setInputs(show_origin_cluster = FALSE, selected_clusters_multiomics = c("0", "1"))
            plain <- widget_text(output$plot_clust_variants)
            expect_false(grepl("| native", plain, fixed = TRUE))
            expect_false(grepl("Genotypes: COMPASS", plain, fixed = TRUE))
            # The native calls: the caption says so
            session$setInputs(clusterPtn_DNA_compass_choice = FALSE, show_origin_cluster = TRUE)
            expect_match(widget_text(output$plot_clust_variants), "native calls (no imputation)", fixed = TRUE)
        })
    })
})

test_that("the genotypes in a gate are columns per genotype stacked by origin", {
    obj <- origin_module_object()
    run_multiomics(obj, function(env) {
        with(env, {
            session$setInputs(
                selected_biplot_pop = "G2",
                use_compass_biplot = TRUE,
                show_origin_biplot = TRUE
            )
            shown <- widget_text(output$biplot_dna_distribution_plot)
            expect_match(shown, "HET | imputed", fixed = TRUE)
            expect_match(shown, "HET | native", fixed = TRUE)
            # The axis names the protein change, then the cDNA change
            expect_match(shown, "p.Lys1Glu<br>c.1A>G", fixed = TRUE)
            expect_match(shown, "Genotypes: COMPASS", fixed = TRUE)

            session$setInputs(show_origin_biplot = FALSE)
            plain <- widget_text(output$biplot_dna_distribution_plot)
            expect_false(grepl("| imputed", plain, fixed = TRUE))
            expect_match(plain, "HET", fixed = TRUE)

            # The native calls of the gate: the missing genotypes appear, and there is no origin
            session$setInputs(use_compass_biplot = FALSE, show_origin_biplot = TRUE)
            native <- widget_text(output$biplot_dna_distribution_plot)
            expect_match(native, "Missing/ADO", fixed = TRUE) # c8 has no native call
            expect_false(grepl("| imputed", native, fixed = TRUE))
            expect_match(native, "native calls (no imputation)", fixed = TRUE)
        })
    })
})

test_that("the UMAP of a variant shows the origin as the symbol, and the switch removes it", {
    obj <- origin_module_object()
    run_multiomics(obj, function(env) {
        with(env, {
            label <- ScIGMA_data$variants.filtered$label[1]
            session$setInputs(
                ptnUMAP_DNA_acc = "DNA Variants",
                selected_variant = label,
                use_compass_variant = TRUE,
                show_origin_variant = TRUE
            )
            symbols_of <- function(widget) {
                traces <- jsonlite::fromJSON(widget_text(widget), simplifyVector = FALSE)$x$data
                sort(unique(unlist(lapply(traces, function(trace) trace$marker$symbol))))
            }
            widget <- output$ptnUMAP_DNA_acc_dnaVariants_plot
            expect_identical(symbols_of(widget), c("circle", "circle-open")) # native, imputed
            expect_match(widget_text(widget), "Genotypes: COMPASS", fixed = TRUE)

            session$setInputs(show_origin_variant = FALSE)
            plain <- output$ptnUMAP_DNA_acc_dnaVariants_plot
            expect_null(symbols_of(plain)) # one default symbol: the origin is not drawn
            expect_false(grepl("Genotypes: COMPASS", widget_text(plain), fixed = TRUE))
        })
    })
})

test_that("the tab offers the switches of the origin, only usable once COMPASS has run", {
    obj <- origin_module_object()
    run_multiomics(obj, function(env) {
        with(env, {
            html <- as.character(output$multiomics_main_ui$html)
            for (id in c("show_origin_variant", "show_origin_cluster", "show_origin_biplot", "show_origin_clones")) {
                expect_match(html, id, fixed = TRUE)
            }
            expect_false(grepl("pointer-events: none", html, fixed = TRUE)) # nothing is disabled
            # The threshold of native support of the clones, above the tabs
            expect_match(html, "min_native_pct", fixed = TRUE)
            expect_match(html, "below_native", fixed = TRUE)
            expect_lt(regexpr("min_native_pct", html, fixed = TRUE)[[1]], regexpr("multiomics_tabs", html, fixed = TRUE)[[1]])
            # The populations of the gates are offered by their names, not by the internal ids of the gates
            expect_match(html, 'value="G1"[^>]*>G1<')
            expect_match(html, 'value="G2"[^>]*>G2<')
            expect_false(grepl(">g1<", html, fixed = TRUE))
        })
    })

    # Without COMPASS results the switches of the origin are not there; those of the matrix are
    # there, disabled
    S4Vectors::metadata(obj$mae)$compass <- NULL
    run_multiomics(obj, function(env) {
        with(env, {
            html <- as.character(output$multiomics_main_ui$html)
            for (id in c("show_origin_variant", "show_origin_cluster", "show_origin_biplot", "show_origin_clones")) {
                expect_false(grepl(id, html, fixed = TRUE), info = id)
            }
            expect_false(grepl("native", html, ignore.case = TRUE))
            # Before COMPASS every genotype is native: no threshold to set
            expect_false(grepl("min_native_pct", html, fixed = TRUE))
            # The four switches of the matrix are disabled
            expect_length(regmatches(html, gregexpr("pointer-events: none", html, fixed = TRUE))[[1]], 4L)

            # COMPASS completes: the switches appear in the rebuilt tab
            S4Vectors::metadata(ScIGMA_data$mae)$compass <- list(target_variants = origin_variant_ids()[1:4], seed = 1L)
            gargoyle::trigger("compass_completed")
            session$flushReact()
            html <- as.character(output$multiomics_main_ui$html)
            for (id in c("show_origin_variant", "show_origin_cluster", "show_origin_biplot", "show_origin_clones")) {
                expect_match(html, id, fixed = TRUE)
            }
            expect_false(grepl("pointer-events: none", html, fixed = TRUE))
        })
    })
})

# Is the panel of the native support open in the tab?
native_panel_open <- function(html) {
    pattern <- '(?s)data-value="native_support".*?class="accordion-collapse collapse( show)?"'
    match <- regmatches(html, regexpr(pattern, html, perl = TRUE))
    stopifnot(length(match) == 1L)
    grepl('collapse show"$', match)
}

test_that("the native support of the clones is an accordion, closed at first, that keeps its state", {
    obj <- origin_module_object()
    run_multiomics(obj, function(env) {
        with(env, {
            html <- as.character(output$multiomics_main_ui$html)
            expect_match(html, "Clones: native support", fixed = TRUE)
            expect_false(native_panel_open(html))
            # The controls are inside the panel
            expect_lt(regexpr('data-value="native_support"', html, fixed = TRUE)[[1]], regexpr("min_native_pct", html, fixed = TRUE)[[1]])

            # Opened by the user, it stays open when the tab is rebuilt
            session$setInputs(native_support_accordion = "native_support")
            gargoyle::trigger("compass_completed")
            session$flushReact()
            expect_true(native_panel_open(as.character(output$multiomics_main_ui$html)))

            # Closed again, it stays closed
            session$setInputs(native_support_accordion = NULL)
            gargoyle::trigger("compass_completed")
            session$flushReact()
            expect_false(native_panel_open(as.character(output$multiomics_main_ui$html)))
        })
    })
})

test_that("the figures of clones give the native share of each clone, and the switch removes it", {
    obj <- origin_module_object()
    # The clones per cluster read the normalised proteins, as the app has them at this stage
    proteins <- obj$mae[["proteins"]]
    SummarizedExperiment::assay(proteins, "normalized") <- SummarizedExperiment::assay(proteins, "counts")
    obj$mae[["proteins"]] <- proteins
    run_multiomics(obj, function(env) {
        with(env, {
            # UMAP of the clones
            session$setInputs(ptnUMAP_DNA_acc_gtMtx_choice = TRUE, show_origin_clones = TRUE)
            umap <- widget_text(output$ptnUMAP_DNA_acc_dnaClones_plot)
            expect_match(umap, "clone_01 (n = 3; 75% native)", fixed = TRUE)
            expect_match(umap, "clone_03 (n = 2; 50% native)", fixed = TRUE)
            expect_match(umap, "Clones: COMPASS", fixed = TRUE)
            session$setInputs(show_origin_clones = FALSE)
            umap_plain <- widget_text(output$ptnUMAP_DNA_acc_dnaClones_plot)
            expect_false(grepl("native)", umap_plain, fixed = TRUE))
            expect_false(grepl("Clones: COMPASS", umap_plain, fixed = TRUE))

            # Clones per protein cluster
            session$setInputs(
                clusterPtn_DNA_compass_choice = TRUE,
                show_origin_cluster = TRUE,
                selected_clusters_multiomics = c("0", "1")
            )
            per_cluster <- widget_text(output$plot_clust_clones)
            expect_match(per_cluster, "clone_02 (n = 3; 67% native)", fixed = TRUE)
            expect_match(per_cluster, "Clones: COMPASS", fixed = TRUE)
            session$setInputs(show_origin_cluster = FALSE)
            expect_false(grepl("native)", widget_text(output$plot_clust_clones), fixed = TRUE))

            # Clones per gate
            session$setInputs(use_compass_biplot = TRUE, show_origin_biplot = TRUE)
            per_gate <- widget_text(output$biplot_dna_clone_distribution_plot)
            expect_match(per_gate, "clone_01 (n = 3; 75% native)", fixed = TRUE)
            session$setInputs(show_origin_biplot = FALSE)
            expect_false(grepl("native)", widget_text(output$biplot_dna_clone_distribution_plot), fixed = TRUE))
        })
    })
})

test_that("the figures of clones follow the threshold of native support", {
    obj <- origin_module_object()
    proteins <- obj$mae[["proteins"]]
    SummarizedExperiment::assay(proteins, "normalized") <- SummarizedExperiment::assay(proteins, "counts")
    obj$mae[["proteins"]] <- proteins
    run_multiomics(obj, function(env) {
        with(env, {
            session$setInputs(
                ptnUMAP_DNA_acc_gtMtx_choice = TRUE, show_origin_clones = TRUE,
                min_native_pct = 50, below_native = "grey"
            )
            # c6 and c8 are below 50%: greyed, and the clones are counted without them
            greyed <- widget_text(output$ptnUMAP_DNA_acc_dnaClones_plot)
            expect_match(greyed, "Below 50% native (n = 2)", fixed = TRUE)
            expect_match(greyed, "clone_02 (n = 2; 88% native)", fixed = TRUE)
            expect_match(greyed, "Cells below 50% native genotype calls: greyed out (n = 2)", fixed = TRUE)
            expect_match(greyed, "<br>", fixed = TRUE)

            session$setInputs(below_native = "remove")
            removed <- widget_text(output$ptnUMAP_DNA_acc_dnaClones_plot)
            expect_false(grepl("Below 50% native", removed, fixed = TRUE))
            expect_match(removed, "left out (n = 2)", fixed = TRUE)

            session$setInputs(min_native_pct = 0)
            expect_false(grepl("Cells below", widget_text(output$ptnUMAP_DNA_acc_dnaClones_plot), fixed = TRUE))

            # The barplots always leave the cells out, whatever the choice for the UMAP
            session$setInputs(
                min_native_pct = 50, below_native = "grey",
                clusterPtn_DNA_compass_choice = TRUE, show_origin_cluster = TRUE,
                selected_clusters_multiomics = c("0", "1"),
                use_compass_biplot = TRUE, show_origin_biplot = TRUE
            )
            per_cluster <- widget_text(output$plot_clust_clones)
            expect_match(per_cluster, "clone_02 (n = 2; 88% native)", fixed = TRUE)
            expect_match(per_cluster, "left out (n = 2)", fixed = TRUE)
            expect_false(grepl("Missing", per_cluster, fixed = TRUE)) # the cells left out are not missing
            per_gate <- widget_text(output$biplot_dna_clone_distribution_plot)
            expect_match(per_gate, "clone_03 (n = 1; 100% native)", fixed = TRUE)
            expect_match(per_gate, "left out (n = 2)", fixed = TRUE)
            expect_false(grepl("Missing", per_gate, fixed = TRUE))

            # With the origin hidden the figure still says what it left out
            session$setInputs(show_origin_cluster = FALSE)
            plain <- widget_text(output$plot_clust_clones)
            expect_false(grepl("native)", plain, fixed = TRUE))
            expect_match(plain, "left out (n = 2)", fixed = TRUE)

            # The slider stops at 100%: only the cells with no imputed call stay (c1, c4 and c7)
            session$setInputs(min_native_pct = 100, show_origin_cluster = TRUE)
            full <- widget_text(output$plot_clust_clones)
            expect_match(full, "clone_01 (n = 1; 100% native)", fixed = TRUE)
            expect_match(full, "left out (n = 5)", fixed = TRUE)
            # An out-of-range value is a threshold of 100%, a missing one no threshold
            session$setInputs(min_native_pct = 250)
            expect_match(widget_text(output$plot_clust_clones), "left out (n = 5)", fixed = TRUE)
            session$setInputs(min_native_pct = NULL)
            expect_false(grepl("left out", widget_text(output$plot_clust_clones), fixed = TRUE))
        })
    })
})
