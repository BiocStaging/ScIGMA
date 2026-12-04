# The defaults of the variant filters are the same in the filter panel of the application, in the exported
# filter_annotate_variants() and in the internal filter_variant_ScIGMA_mae(): a script that keeps the defaults
# filters as the application does. The values are those of the reproducibility pipeline of the manuscript.

test_that("the defaults are those of the manuscript pipeline", {
    expect_identical(
        scigma_filter_defaults(),
        list(min_dp = 10, min_gq = 30, vaf_ref = 5, vaf_hom = 95, vaf_het = 30, min_cell_pt = 10, min_mut_cell_pt = 10)
    )
})

test_that("the exported and the internal filter functions default to the same thresholds", {
    defaults <- scigma_filter_defaults()
    exported <- formals(filter_annotate_variants)
    internal <- formals(filter_variant_ScIGMA_mae)
    for (name in names(defaults)) {
        expect_identical(eval(exported[[name]]), defaults[[name]], info = name)
        expect_identical(eval(internal[[gsub("_", ".", name, fixed = TRUE)]]), defaults[[name]], info = name)
    }
})

test_that("the filter panel of the application shows the same defaults", {
    data <- filter_test_object(filter_test_data())
    inputs <- c(
        min_dp = "minDp", min_gq = "minGq", vaf_ref = "vafRef", vaf_hom = "vafHom",
        vaf_het = "vafHet", min_cell_pt = "minCellPt", min_mut_cell_pt = "minMutCellPt"
    )
    suppressMessages(shiny::testServer(
        mod_analysis_overview_server,
        args = list(ScIGMA_data = data),
        {
            gargoyle::init("dataLoaded", "dnaVariant_filtered", "launch_umap")
            html <- output$preprocess$html
            for (name in names(inputs)) {
                id <- paste0("overview_preprocess_", inputs[[name]])
                tag <- regmatches(html, regexpr(paste0("<input id=\"[^\"]*", id, "\"[^>]*>"), html))
                expect_length(tag, 1L)
                value <- as.numeric(sub(".*value=\"([^\"]+)\".*", "\\1", tag))
                expect_identical(value, scigma_filter_defaults()[[name]], info = name)
            }
        }
    ))
})
