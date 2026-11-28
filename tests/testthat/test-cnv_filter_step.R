# The "Filter" button of the CNV tab: it works with a few selected variants, and a
# failure is a notification, not the end of the session

cnv_flags <- c(
    "dnaVariant_selected", "dataLoaded", "dna_clones_renamed", "CNV_filtered", "compass_completed",
    "CNV_ploidy_computed", "CNV_ui_cnv_plot_parameters_rendered",
    "CNV_ui_cnv_plot_additionalParameters_rendered"
)
# `code` gets the environment of the module server; `notifications()` lists what was shown
run_cnv_tab <- function(obj, code) {
    notifications <- list()
    get_notifications <- function() notifications
    testthat::local_mocked_bindings(
        showNotification = function(ui, ..., type = "default") {
            notifications[[length(notifications) + 1L]] <<- list(text = as.character(ui), type = type)
            invisible("id")
        },
        .package = "shiny"
    )
    shiny::testServer(
        mod_analysis_CNV_server,
        args = list(ScIGMA_data = obj),
        {
            do.call(gargoyle::init, as.list(cnv_flags))
            assign("notifications", get_notifications, envir = environment())
            session$flushReact()
            code(environment())
        }
    )
}
press_filter <- function(session, completeness = 50, depth = 10, use_compass = FALSE, min_native_pct = 0) {
    session$setInputs(
        cnv_use_compass_imputed = use_compass,
        cnv_ampCompleteness = completeness,
        cnv_ampReadDepth = depth,
        cnv_min_native_pct = min_native_pct
    )
    # Each press is a new value of the button
    previous <- shiny::isolate(session$input$cnv_filter_button)
    session$setInputs(cnv_filter_button = if (is.null(previous)) 1 else previous + 1)
}

test_that("the CNV filter works with a single selected variant and keeps the cells of the panel", {
    obj <- origin_module_object(with_cnv = TRUE)
    obj$dna.clones_pre_compass <- origin_native_clones()
    # The user kept one variant: the filter used to stop on a single amplicon
    mae <- obj$mae
    mae[["dna_variants"]] <- mae[["dna_variants"]][1, ]
    obj$mae <- mae
    obj$cnv.active.clones <- NULL
    expect_false(isTRUE(obj$is_cnv_filtered))

    run_cnv_tab(obj, function(env) {
        with(env, {
            press_filter(session)
            expect_length(notifications(), 0L)
            expect_true(ScIGMA_data$is_cnv_filtered)
            # The 8 cells have 100 reads on each of the 8 amplicons of the panel
            expect_identical(ScIGMA_data$cnv_dp_filtered$cell_selection, paste0("c", 1:8))
            expect_identical(dim(ScIGMA_data$cnv_dp_filtered$filtered_cnv_mtx), c(8L, 8L))
            # Switch off: every cell keeps its native clone
            expect_identical(
                as.character(ScIGMA_data$cnv.active.clones),
                as.character(origin_native_clones())
            )
            expect_false(anyNA(ScIGMA_data$cnv.active.clones))
        })
    })
})

test_that("the switch 'Use COMPASS imputed clones' chooses the clones of the CNV analysis", {
    obj <- origin_module_object(with_origin = TRUE, with_cnv = TRUE)
    obj$dna.clones_pre_compass <- origin_native_clones()
    obj$cnv.active.clones <- NULL

    run_cnv_tab(obj, function(env) {
        with(env, {
            # What the CNV tab draws its COMPASS clones from
            compass_clones <- generate_dna_variant_heatmap(
                ScIGMA_data,
                ScIGMA_data$variants.filtered,
                heatmap_include_all_samples = FALSE,
                use_imputed = TRUE,
                show_origin = FALSE
            )$clones

            # Off, after COMPASS: the native clones, which the threshold of native calls leaves alone
            press_filter(session, use_compass = FALSE, min_native_pct = 50)
            expect_length(notifications(), 0L)
            active <- ScIGMA_data$cnv.active.clones
            expect_identical(names(active), names(origin_native_clones()))
            expect_identical(as.character(active), as.character(origin_native_clones()))
            expect_false(attr(active, "compass_clones"))
            expect_null(attr(active, "native_filter"))
            expect_false(any(grepl("native", cnv_clone_labels(ScIGMA_data), fixed = TRUE)))

            # On: the COMPASS clones, restricted to the cells with at least 50% native calls
            press_filter(session, use_compass = TRUE, min_native_pct = 50)
            active <- ScIGMA_data$cnv.active.clones
            expect_setequal(names(active), paste0("c", c(1:5, 7)))
            expect_identical(
                as.character(active),
                as.character(compass_clones[names(active)])
            )
            expect_null(attr(active, "compass_clones"))
            expect_identical(attr(active, "native_filter")$n_below, 2L)
            expect_match(cnv_clone_labels(ScIGMA_data)[[1]], "% native)", fixed = TRUE)
        })
    })
})

test_that("the switch off after COMPASS without native clones is reported", {
    obj <- origin_module_object(with_cnv = TRUE)
    obj$cnv.active.clones <- NULL
    expect_null(obj$dna.clones_pre_compass)
    run_cnv_tab(obj, function(env) {
        with(env, {
            expect_no_error(press_filter(session, use_compass = FALSE))
            shown <- notifications()
            expect_length(shown, 1L)
            expect_identical(shown[[1]]$type, "error")
            expect_match(shown[[1]]$text, "native genotypes are not available", fixed = TRUE)
            expect_false(isTRUE(ScIGMA_data$is_cnv_filtered))
            expect_null(ScIGMA_data$cnv.active.clones)
        })
    })
})

test_that("a CNV filter that fails is reported and leaves the previous results alone", {
    obj <- origin_module_object(with_cnv = TRUE)
    obj$dna.clones_pre_compass <- origin_native_clones()
    testthat::local_mocked_bindings(
        filter_cnv_matrix_by_completeness = function(...) stop("boom")
    )
    run_cnv_tab(obj, function(env) {
        with(env, {
            clones_before <- ScIGMA_data$cnv.active.clones
            expect_no_error(press_filter(session))
            shown <- notifications()
            expect_length(shown, 1L)
            expect_identical(shown[[1]]$type, "error")
            expect_match(shown[[1]]$text, "CNV filtering failed: boom", fixed = TRUE)
            expect_null(ScIGMA_data$cnv_dp_filtered)
            expect_false(isTRUE(ScIGMA_data$is_cnv_filtered))
            # The clones are set with the filtered data, not before
            expect_identical(ScIGMA_data$cnv.active.clones, clones_before)
        })
    })
})

test_that("a completeness that is not a number is reported, not a crash", {
    obj <- origin_module_object(with_cnv = TRUE)
    obj$dna.clones_pre_compass <- origin_native_clones()
    run_cnv_tab(obj, function(env) {
        with(env, {
            expect_no_error(press_filter(session, completeness = NA_real_))
            shown <- notifications()
            expect_length(shown, 1L)
            expect_match(shown[[1]]$text, "must each be a single number", fixed = TRUE)
            expect_false(isTRUE(ScIGMA_data$is_cnv_filtered))
        })
    })
})
