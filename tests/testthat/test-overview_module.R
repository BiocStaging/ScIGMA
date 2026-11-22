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
