# What the user sees while the proteins are normalized, and when the run is over

test_that("the progress waiter says the step and shows the steps that are done", {
    html <- gsub("[[:space:]]+", " ", as.character(step_progress_html(2L, 5L, "PCA (7 components)")))
    expect_match(html, "Step 2 of 5: PCA (7 components)", fixed = TRUE)
    # One step is done when the second runs
    expect_match(html, '<progress value="1" max="5"', fixed = TRUE)
    expect_match(as.character(step_progress_html(1L, 5L, "x")), '<progress value="0" max="5"', fixed = TRUE)
    expect_match(as.character(step_progress_html(5L, 5L, "x")), '<progress value="4" max="5"', fixed = TRUE)

    # Before the first step only the label is shown
    start <- as.character(step_progress_html(0L, 5L, "Starting"))
    expect_match(start, "Starting", fixed = TRUE)
    expect_no_match(start, "Step 0", fixed = TRUE)
    expect_match(start, '<progress value="0" max="5"', fixed = TRUE)
})

test_that("the summary gives the method that was applied, the size and what Seurat left out", {
    run <- function(obj, method) {
        seurat <- suppressWarnings(suppressMessages(protein_run_pca(obj, method, seed = 42L)))
        protein_run_summary(obj, method, seurat, seconds = 1.26)
    }
    clr <- run(protein_pca_object(), "CLR")
    expect_identical(
        clr$text,
        "Protein normalization done (CLR normalized): 8 proteins x 120 cells, 7 principal components, 1.3 s."
    )
    expect_false(clr$fallback)

    # DSB without empty droplets is CLR: said, and flagged
    fallback <- run(protein_pca_object(), "DSB")
    expect_true(fallback$fallback)
    expect_match(fallback$text, "(CLR normalized)", fixed = TRUE)
    expect_match(fallback$text, "DSB needs empty droplets and this file has none: CLR was applied.", fixed = TRUE)

    skip_if_not_installed("dsb")
    expect_false(run(protein_pca_object(with_empty_drops = TRUE), "DSB")$fallback)

    # A cell without any protein and a protein without any count are left out by Seurat
    obj <- protein_pca_object()
    counts <- SummarizedExperiment::assay(obj$mae[["proteins"]], "counts")
    counts[, 1] <- 0
    counts["AB1", ] <- 0
    SummarizedExperiment::assay(obj$mae[["proteins"]], "counts") <- counts
    left_out <- run(obj, "asinh")
    expect_match(left_out$text, "7 proteins x 119 cells", fixed = TRUE)
    expect_match(left_out$text, "Seurat left out 1 cell(s) and 1 protein(s)", fixed = TRUE)
    expect_false(left_out$fallback)
})

# The protein tab, run under testServer, with the notifications recorded
protein_tab_flags <- c(
    "dnaVariant_filtered", "dataLoaded", "compass_completed", "umap_computed",
    "protein_normalized", "clusters_computed", "gating_updated", "launch_umap",
    "dnaVariant_selected", "dna_clones_renamed"
)
run_protein_tab <- function(obj, code) {  # `code` receives the environment of the module server
    S4Vectors::metadata(obj$mae)$variant_filter <- "filtered"
    notifications <- list()
    get_notifications <- function() notifications
    testthat::local_mocked_bindings(
        showNotification = function(ui, ..., type = "default") {
            notifications[[length(notifications) + 1L]] <<- list(text = as.character(ui), type = type)
            invisible("id")
        },
        .package = "shiny"
    )
    # The gating plot asks for plotly events that are not registered outside a
    # browser, and Seurat (loess, neighbours) warns about the 18 cells of the
    # fixture: the warnings are not what is tested here
    muffle <- function(w) invokeRestart("muffleWarning")
    withCallingHandlers(
        shiny::testServer(
            mod_analysis_Protein_server,
            args = list(ScIGMA_data = obj),
            {
                do.call(gargoyle::init, as.list(protein_tab_flags))
                # The test code runs in this environment: the notifications are read from here
                assign("notifications", get_notifications, envir = environment())
                session$flushReact()
                code(environment())
            }
        ),
        warning = muffle,
        message = function(m) invokeRestart("muffleMessage")
    )
}
# Is the panel with this title open in the interface?
panel_is_open <- function(html, title) {
    pattern <- sprintf('(?s)data-value="%s".*?class="accordion-collapse collapse( show)?"', title)
    match <- regmatches(html, regexpr(pattern, html, perl = TRUE))
    stopifnot(length(match) == 1L)
    grepl('collapse show"$', match)
}

test_that("a normalization stores its result, says what it did and opens the abundance panel", {
    obj <- protein_heatmap_object()
    run_protein_tab(obj, function(env) {
        with(env, {
            html <- as.character(output$protein_main_ui$html)
            expect_false(panel_is_open(html, "Protein abundance"))
            expect_false(panel_is_open(html, "Protein bar plot"))
            expect_null(ScIGMA_data$seurat_object)

            session$setInputs(protein_preprocess_normMethod = "CLR")
            session$setInputs(protein_preprocess_run = 1)

            expect_false(is.null(ScIGMA_data$seurat_object))
            expect_identical(
                S4Vectors::metadata(ScIGMA_data$mae)$protein_normalize_method,
                "CLR normalized"
            )
            shown <- notifications()
            expect_length(shown, 1L)
            expect_identical(shown[[1]]$type, "message")
            expect_match(shown[[1]]$text, "Protein normalization done (CLR normalized)", fixed = TRUE)

            # The rebuilt interface shows the abundance of the proteins; the other panel stays closed
            session$flushReact()
            html <- as.character(output$protein_main_ui$html)
            expect_true(panel_is_open(html, "Protein abundance"))
            expect_false(panel_is_open(html, "Protein bar plot"))
        })
    })
})

test_that("an asinh normalization is recorded with its cofactor and the method stays selected", {
    obj <- protein_heatmap_object()
    run_protein_tab(obj, function(env) {
        with(env, {
            session$setInputs(protein_preprocess_normMethod = "asinh", protein_preprocess_asinhCofactor = 150)
            session$setInputs(protein_preprocess_run = 1)
            # The reproducibility archive gets the method and the cofactor of the run
            recorded <- ScIGMA_data$analysis_params$protein_normalization$params
            expect_identical(recorded$method_requested, "asinh")
            expect_equal(recorded$asinh_cofactor, 150)
            expect_identical(recorded$seed, ScIGMA_data$seed_log[["Protein PCA"]])
            # The interface rebuilt after the run still shows asinh, not the default DSB
            session$flushReact()
            html <- as.character(output$protein_main_ui$html)
            expect_match(html, 'value="asinh"[^>]*checked')
        })
    })
})

test_that("a marker renamed by the normalization stays among the UMAP markers", {
    obj <- protein_heatmap_object()
    # As in the 4-cell-lines file: an isotype control with a space, renamed "Mouse-IgG1k" by the normalization
    rownames(obj$mae[["proteins"]]) <- c("P1", "P2", "P3", "Mouse IgG1k")
    run_protein_tab(obj, function(env) {
        with(env, {
            html <- as.character(output$protein_main_ui$html)
            expect_match(html, 'value="Mouse IgG1k" selected')
            session$setInputs(umap_features = rownames(ScIGMA_data$mae[["proteins"]]))
            session$setInputs(protein_preprocess_normMethod = "CLR")
            session$setInputs(protein_preprocess_run = 1)
            session$flushReact()
            expect_identical(rownames(ScIGMA_data$mae[["proteins"]])[4], "Mouse-IgG1k")
            html <- as.character(output$protein_main_ui$html)
            for (marker in c("P1", "P2", "P3", "Mouse-IgG1k")) {
                expect_match(html, sprintf('value="%s" selected', marker), info = marker)
            }
        })
    })
})

test_that("the panels that the user opened stay open, and the abundance panel opens once", {
    obj <- protein_heatmap_object()
    run_protein_tab(obj, function(env) {
        with(env, {
            # The user opens the bar plot, then normalizes
            session$setInputs(acc_ptn = "Protein bar plot")
            session$setInputs(protein_preprocess_normMethod = "CLR")
            session$setInputs(protein_preprocess_run = 1)
            session$flushReact()
            html <- as.character(output$protein_main_ui$html)
            expect_true(panel_is_open(html, "Protein abundance"))
            expect_true(panel_is_open(html, "Protein bar plot"))

            # The user closes the abundance panel: a later rebuild does not open it again
            session$setInputs(acc_ptn = "Protein bar plot")
            gargoyle::trigger("umap_computed")
            session$flushReact()
            html <- as.character(output$protein_main_ui$html)
            expect_false(panel_is_open(html, "Protein abundance"))
            expect_true(panel_is_open(html, "Protein bar plot"))
        })
    })
})

test_that("DSB without empty droplets is reported as a warning that says CLR was applied", {
    obj <- protein_heatmap_object()
    run_protein_tab(obj, function(env) {
        with(env, {
            session$setInputs(protein_preprocess_normMethod = "DSB")
            session$setInputs(protein_preprocess_run = 1)
            shown <- notifications()
            expect_length(shown, 1L)
            expect_identical(shown[[1]]$type, "warning")
            expect_match(shown[[1]]$text, "(CLR normalized)", fixed = TRUE)
            expect_match(shown[[1]]$text, "CLR was applied", fixed = TRUE)
        })
    })
})

test_that("a normalization that fails is reported and does not end the session", {
    obj <- protein_heatmap_object()
    testthat::local_mocked_bindings(protein_run_pca = function(...) stop("boom"))
    run_protein_tab(obj, function(env) {
        with(env, {
            session$setInputs(protein_preprocess_normMethod = "CLR")
            expect_no_error(session$setInputs(protein_preprocess_run = 1))
            shown <- notifications()
            expect_length(shown, 1L)
            expect_identical(shown[[1]]$type, "error")
            expect_match(shown[[1]]$text, "Protein normalization failed: boom", fixed = TRUE)
            expect_null(ScIGMA_data$seurat_object)
            # Nothing was announced, nothing opened
            html <- as.character(output$protein_main_ui$html)
            expect_false(panel_is_open(html, "Protein abundance"))
        })
    })
})

test_that("the waiter is given the step that runs, from the first to the last", {
    obj <- protein_heatmap_object()
    original <- step_progress_html
    told <- list()
    testthat::local_mocked_bindings(
        step_progress_html = function(step, n_steps, label) {
            told[[length(told) + 1L]] <<- list(step = step, n_steps = n_steps, label = label)
            original(step, n_steps, label)
        }
    )
    run_protein_tab(obj, function(env) {
        with(env, {
            session$setInputs(protein_preprocess_normMethod = "CLR")
            session$setInputs(protein_preprocess_run = 1)
        })
    })
    # Before the first step, then the five steps of the PCA
    expect_identical(vapply(told, `[[`, integer(1), "step"), 0:5)
    expect_identical(unique(vapply(told, `[[`, integer(1), "n_steps")), 5L)
    expect_identical(told[[2]]$label, "CLR normalization")
    expect_identical(told[[6]]$label, "Neighbour graph")
})

test_that("the ridge plot of the tab shows the selected markers, the first 20 by default, at a height that follows them", {
    obj <- protein_heatmap_object(extra_proteins = 41L) # 45 antibodies, as in a reviewer's panel
    run_protein_tab(obj, function(env) {
        with(env, {
            html <- as.character(output$protein_main_ui$html)
            picker <- regmatches(html, regexpr('(?s)<select[^>]*id="proxy1-ridge_markers".*?</select>', html, perl = TRUE))
            expect_length(picker, 1L)
            expect_identical(lengths(regmatches(picker, gregexpr("<option ", picker))), 45L)
            expect_identical(lengths(regmatches(picker, gregexpr('selected>', picker))), 20L)

            expect_match(as.character(output$protein_ridge_container$html), "height:720px", fixed = TRUE)
            drawn <- output$protein_ridge
            expect_match(drawn, '"P1"', fixed = TRUE)
            expect_false(grepl('"X41"', drawn, fixed = TRUE))

            session$setInputs(ridge_markers = c("X41", "P2"))
            expect_match(as.character(output$protein_ridge_container$html), "height:400px", fixed = TRUE)
            drawn <- output$protein_ridge
            expect_match(drawn, '"X41"', fixed = TRUE)
            expect_false(grepl('"P1"', drawn, fixed = TRUE))
        })
    })
})
