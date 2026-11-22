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
# What a rendered plotly output holds, as text (JSON escapes "/" and the angle brackets)
widget_text <- function(widget) {
    text <- paste(unlist(widget), collapse = " ")
    text <- gsub("\\/", "/", text, fixed = TRUE)
    text <- gsub("\\u003c", "<", text, fixed = TRUE)
    text <- gsub("\\u003e", ">", text, fixed = TRUE)
    gsub("\\u0026", "&", text, fixed = TRUE)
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
            expect_match(shown, "HET | contradicted", fixed = TRUE)
            expect_match(shown, "Genotypes: COMPASS", fixed = TRUE)

            # One cluster only
            session$setInputs(selected_clusters_multiomics = "1")
            one <- widget_text(output$plot_clust_variants)
            expect_match(one, "<b>C1</b>", fixed = TRUE)
            expect_false(grepl("<b>C0</b>", one, fixed = TRUE))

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
            expect_match(shown, "HET | contradicted", fixed = TRUE)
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
            expect_identical(symbols_of(widget), c("circle", "circle-open", "triangle-up")) # native, imputed, contradicted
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
            for (id in c("show_origin_variant", "show_origin_cluster", "show_origin_biplot")) {
                expect_match(html, id, fixed = TRUE)
            }
            expect_false(grepl("pointer-events: none", html, fixed = TRUE)) # nothing is disabled
        })
    })

    # Without COMPASS results the switches are there but disabled, as those of the matrix
    S4Vectors::metadata(obj$mae)$compass <- NULL
    run_multiomics(obj, function(env) {
        with(env, {
            html <- as.character(output$multiomics_main_ui$html)
            expect_match(html, "show_origin_cluster", fixed = TRUE)
            # The four switches of the matrix and the three of the origin are disabled
            expect_length(regmatches(html, gregexpr("pointer-events: none", html, fixed = TRUE))[[1]], 7L)
        })
    })
})
