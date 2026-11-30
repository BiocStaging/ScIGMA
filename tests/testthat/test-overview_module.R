# Regression: the loading observer re-raised `stop(e$message)` from its error
# handler; an uncaught error in an observer ends the Shiny session.

test_that("a file that cannot be loaded does not end the session", {
    obj <- ScIGMA_object$new()
    suppressMessages(
        shiny::testServer(
            mod_analysis_overview_server,
            args = list(ScIGMA_data = obj),
            {
                # The pre-selection zone watches this flag, as in the application
                gargoyle::init("dataLoaded")
                session$setInputs(
                    file_h5file = list(
                        datapath = file.path(tempdir(), "does_not_exist.h5"),
                        name = "does_not_exist.h5"
                    ),
                    file_fileType = "DNA",
                    file_process = 1
                )
                expect_false(session$isClosed())
                expect_null(obj$mae)
            }
        )
    )
})

# Regression: an error in the filter step left the waiter on screen and, with
# no access to Ensembl, the step failed instead of completing without annotation.
test_that("the filter step completes, and says so, when the annotation service is unreachable", {
    data <- filter_test_object(filter_test_data())
    data$mae_raw <- data$mae
    notes <- list()
    run <- function() {
        shiny::testServer(
            mod_analysis_overview_server,
            args = list(ScIGMA_data = data),
            {
                gargoyle::init("dnaVariant_filtered", "launch_umap", "dataLoaded")
                session$setInputs(
                    overview_preprocess_minDp = 10,
                    overview_preprocess_minGq = 30,
                    overview_preprocess_vafRef = 5,
                    overview_preprocess_vafHom = 95,
                    overview_preprocess_vafHet = 30,
                    overview_preprocess_minCellPt = 50,
                    overview_preprocess_minMutCellPt = 1,
                    dna_variant_filtering = 1
                )
                expect_false(session$isClosed())
            }
        )
    }
    local_mocked_bindings(
        fetch_clinical_vep_annotations = function(...) scigma_vep_error("no internet"),
        .package = "ScIGMA"
    )
    local_mocked_bindings(
        showNotification = function(ui, ...) {
            notes[[length(notes) + 1L]] <<- c(list(text = ui), list(...))
            invisible(NULL)
        },
        .package = "shiny"
    )
    suppressWarnings(suppressMessages(run()))

    meta <- S4Vectors::metadata(data$mae)
    expect_identical(meta$variant_filter, "filtered")
    expect_identical(meta$vep_status, "unavailable")
    expect_lt(nrow(data$mae[["dna_variants"]]), 200L)
    expect_length(notes, 1L)
    expect_identical(notes[[1L]]$type, "warning")
    expect_null(notes[[1L]]$duration) # stays until dismissed
    expect_match(notes[[1L]]$text, "annotation.*unavailable.*no internet")
})

test_that("the filter step uses the pre-selection and records it", {
    data <- filter_test_object(filter_test_data(seed = 4))
    data$mae_raw <- data$mae
    chosen <- sprintf("v%03d", seq(10, 170, by = 2))
    local_mocked_bindings(
        fetch_clinical_vep_annotations = function(ids, ...) scigma_vep_error("no internet"),
        .package = "ScIGMA"
    )
    local_mocked_bindings(
        showNotification = function(ui, ...) invisible(NULL),
        .package = "shiny"
    )

    suppressWarnings(suppressMessages(shiny::testServer(
        mod_analysis_overview_server,
        args = list(ScIGMA_data = data),
        {
            gargoyle::init("dnaVariant_filtered", "launch_umap", "dataLoaded")
            session$setInputs(
                `variant_selection-whitelist_text` = paste(rev(chosen), collapse = "\n"),
                `variant_selection-add_whitelist` = 1,
                `variant_selection-keep_selected` = FALSE,
                overview_preprocess_minDp = 10,
                overview_preprocess_minGq = 30,
                overview_preprocess_vafRef = 5,
                overview_preprocess_vafHom = 95,
                overview_preprocess_vafHet = 30,
                overview_preprocess_minCellPt = 30,
                overview_preprocess_minMutCellPt = 5,
                dna_variant_filtering = 1
            )
        }
    )))

    meta <- S4Vectors::metadata(data$mae)
    expect_identical(meta$variant_filter, "filtered")
    expect_identical(meta$variant_preselection$n_selected, length(chosen))
    expect_false(meta$variant_preselection$keep_selected)
    kept <- rownames(data$mae[["dna_variants"]])
    expect_gt(length(kept), 5L)
    expect_lt(length(kept), length(chosen))
    expect_true(all(kept %in% chosen))
    # Only the chosen variants were annotated, here left unannotated
    expect_identical(
        SummarizedExperiment::rowData(data$mae[["dna_variants"]])$variant_id,
        paste0("Unmapped:", kept)
    )
    # The thresholds and the pre-selection are recorded for the reproducibility archive
    recorded <- data$analysis_params$variant_filtering$params
    expect_identical(c(recorded$min_cell_pt, recorded$min_mut_cell_pt, recorded$min_dp), c(30, 5, 10))
    expect_setequal(unlist(recorded$preselected_variants), chosen)
    expect_false(recorded$keep_selected)
    expect_match(recorded$annotation, "unavailable")
    expect_identical(recorded$n_variants, length(kept))
})

test_that("the pre-selection zone comes before the filtering thresholds", {
    data <- selection_test_object()
    suppressMessages(shiny::testServer(
        mod_analysis_overview_server,
        args = list(ScIGMA_data = data),
        {
            gargoyle::init("dataLoaded")
            html <- as.character(output$preprocess$html)
            zone <- regexpr("Pre-select variants", html, fixed = TRUE)
            thresholds <- regexpr("Filter Cells and DNA variants", html, fixed = TRUE)
            expect_gt(zone, 0)
            expect_lt(zone, thresholds)
            for (id in c("whitelist_file", "whitelist_text", "table", "keep_selected")) {
                expect_match(html, paste0("variant_selection-", id), fixed = TRUE)
            }
        }
    ))
})
