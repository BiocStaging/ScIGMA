# Regression: the loading observer re-raised `stop(e$message)` from its error
# handler; an uncaught error in an observer ends the Shiny session.

test_that("a file that cannot be loaded does not end the session", {
    obj <- ScIGMA_object$new()
    suppressMessages(
        shiny::testServer(
            mod_analysis_overview_server,
            args = list(ScIGMA_data = obj),
            {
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
