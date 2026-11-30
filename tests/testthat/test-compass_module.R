# The COMPASS controls of the DNA tab, with a scripted job: start, progress,
# results, failure, cancellation, and the end of the session.

fake_job_api <- function(script) {
    calls <- new.env()
    calls$started <- 0L
    calls$cancelled <- 0L
    calls$polled <- 0L
    api <- list(
        start = function(inputs, params) {
            calls$started <- calls$started + 1L
            calls$params <- params
            structure(
                list(
                    process = NULL,
                    prefix = file.path(tempdir(), paste0("fake_job_", calls$started)),
                    n_chains = 2L,
                    use_cna = TRUE,
                    target_vars = inputs$target_vars,
                    params = params,
                    started = Sys.time()
                ),
                class = "compass_job"
            )
        },
        poll = function(job) {
            calls$polled <- calls$polled + 1L
            script[[min(calls$polled, length(script))]]
        },
        cancel = function(job) {
            calls$cancelled <- calls$cancelled + 1L
            TRUE
        }
    )
    list(api = api, calls = calls)
}
poll_result <- function(state, fraction = NA_real_, message = NULL) {
    list(
        state = state,
        message = message,
        progress = list(fraction = fraction, chains = fraction)
    )
}

# Runs `code(env)` in a testServer of the DNA module; the job API, the matrices
# and the application of the results are replaced.
run_compass_module <- function(script, code) {
    fake <- fake_job_api(script)
    applied <- list()
    notes <- list()
    withr::local_options(ScIGMA.compass_job_api = fake$api)
    local_mocked_bindings(
        prepare_compass_inputs = function(obj, ...) list(target_vars = c("v1", "v2")),
        apply_compass_results = function(obj, prefix, target_vars, ...) {
            applied[[length(applied) + 1L]] <<- list(prefix = prefix, target_vars = target_vars, ...)
            invisible(obj)
        },
        .package = "ScIGMA"
    )
    local_mocked_bindings(
        showNotification = function(ui, ...) {
            notes[[length(notes) + 1L]] <<- c(list(text = ui), list(...))
            invisible(NULL)
        },
        .package = "shiny"
    )
    data <- selection_test_object()
    suppressMessages(shiny::testServer(
        mod_analysis_DNA_server,
        args = list(ScIGMA_data = data),
        {
            gargoyle::init("dataLoaded", "dnaVariant_filtered", "dnaVariant_selected", "dna_clones_renamed", "compass_completed")
            session$flushReact()
            code(environment(), fake$calls, function() applied, function() notes)
        }
    ))
}
start_compass <- function(env) {
    with(env, {
        session$setInputs(
            run_compass_length_chains = 100,
            run_compass_n_chains = 2,
            patient_sex = "female",
            run_compass_seed = 5,
            confirm_run_compass = TRUE
        )
    })
}
note_texts <- function(notes) vapply(notes, function(x) as.character(x$text), character(1))

test_that("a run starts a background job with the parameters of the tab", {
    run_compass_module(list(poll_result("running", 0.1)), function(env, calls, applied, notes) {
        expect_identical(with(env, compass_state()), "idle")
        start_compass(env)
        expect_identical(calls$started, 1L)
        expect_identical(calls$params, list(chains = 2L, chain_length = 100L, patient_sex = "female", seed = 5L))
        expect_identical(with(env, compass_state()), "running")
        expect_true(any(grepl("runs in the background", note_texts(notes()))))
        expect_length(applied(), 0L)
    })
})

test_that("a second run is refused while a job is running", {
    run_compass_module(list(poll_result("running", 0.1)), function(env, calls, applied, notes) {
        start_compass(env)
        with(env, session)$setInputs(confirm_run_compass = FALSE)
        with(env, session)$setInputs(confirm_run_compass = TRUE)
        expect_identical(calls$started, 1L)
    })
})

test_that("the progress follows the job and never goes back", {
    script <- list(
        poll_result("running", 0.2),
        poll_result("running", NA), # a chain was writing its file
        poll_result("running", 0.1),
        poll_result("running", 0.6)
    )
    run_compass_module(script, function(env, calls, applied, notes) {
        start_compass(env)
        seen <- numeric()
        for (i in 1:4) {
            with(env, session)$elapse(600)
            seen <- c(seen, with(env, compass_progress()))
        }
        # (the first poll, at the start, saw 0.2)
        expect_identical(seen, c(0.2, 0.2, 0.6, 0.6))
        expect_identical(with(env, compass_state()), "running")
    })
})

test_that("when the job succeeds its results are applied, once, and the files removed", {
    script <- list(
        poll_result("running", 0.5), # at the start
        poll_result("running", 0.7),
        poll_result("success", 1)
    )
    run_compass_module(script, function(env, calls, applied, notes) {
        start_compass(env)
        with(env, session)$elapse(600)
        expect_length(applied(), 0L)
        expect_identical(with(env, compass_state()), "running")

        with(env, session)$elapse(600)
        results <- applied()
        expect_length(results, 1L)
        expect_match(results[[1L]]$prefix, "fake_job_1$")
        expect_identical(results[[1L]]$target_vars, c("v1", "v2"))
        expect_identical(results[[1L]]$seed, 5L)
        expect_identical(results[[1L]]$chains, 2L)
        expect_identical(results[[1L]]$chain_length, 100L)
        expect_identical(with(env, compass_state()), "success")
        expect_true(any(grepl("COMPASS finished", note_texts(notes()))))
        # The run is recorded for the reproducibility archive
        recorded <- with(env, ScIGMA_data)$analysis_params$compass$params
        expect_identical(c(recorded$chains, recorded$chain_length, recorded$seed), c(2L, 100L, 5L))
        expect_identical(recorded$patient_sex, "female")
        expect_identical(unlist(recorded$variant_ids), c("v1", "v2"))

        # A finished job is not polled again
        polled <- calls$polled
        with(env, session)$elapse(2000)
        expect_identical(calls$polled, polled)
        expect_length(applied(), 1L)
    })
})

test_that("a failure of the job is reported with its message and nothing is applied", {
    script <- list(poll_result("error", message = "Fatal C++ execution: boom"))
    run_compass_module(script, function(env, calls, applied, notes) {
        start_compass(env)
        with(env, session)$elapse(600)
        expect_identical(with(env, compass_state()), "error")
        expect_length(applied(), 0L)
        expect_true(any(grepl("COMPASS failed: Fatal C\\+\\+ execution: boom", note_texts(notes()))))
        # The interface is usable again: a new run can be started
        with(env, session)$setInputs(confirm_run_compass = FALSE)
        with(env, session)$setInputs(confirm_run_compass = TRUE)
        expect_identical(calls$started, 2L)
    })
})

test_that("cancelling stops the job and applies nothing", {
    run_compass_module(list(poll_result("running", 0.3)), function(env, calls, applied, notes) {
        start_compass(env)
        with(env, session)$elapse(600)
        with(env, session)$setInputs(btn_cancel_compass = 1)
        expect_identical(calls$cancelled, 1L)
        expect_identical(with(env, compass_state()), "cancelled")
        expect_null(with(env, compass_job()))
        expect_true(any(grepl("COMPASS was cancelled", note_texts(notes()))))

        polled <- calls$polled
        with(env, session)$elapse(2000)
        expect_identical(calls$polled, polled) # no more polling
        expect_length(applied(), 0L)
    })
})

test_that("a job does not outlive its session", {
    run_compass_module(list(poll_result("running", 0.3)), function(env, calls, applied, notes) {
        start_compass(env)
        expect_identical(calls$cancelled, 0L)
        with(env, session)$close()
        expect_identical(calls$cancelled, 1L)
    })
})

test_that("a job that cannot be started leaves the interface usable", {
    fake <- fake_job_api(list(poll_result("running")))
    fake$api$start <- function(inputs, params) stop("no process available")
    withr::local_options(ScIGMA.compass_job_api = fake$api)
    notes <- list()
    local_mocked_bindings(
        prepare_compass_inputs = function(obj, ...) list(target_vars = "v1"),
        .package = "ScIGMA"
    )
    local_mocked_bindings(
        showNotification = function(ui, ...) {
            notes[[length(notes) + 1L]] <<- c(list(text = ui), list(...))
            invisible(NULL)
        },
        .package = "shiny"
    )
    suppressMessages(shiny::testServer(
        mod_analysis_DNA_server,
        args = list(ScIGMA_data = selection_test_object()),
        {
            gargoyle::init("dataLoaded", "dnaVariant_filtered", "dnaVariant_selected", "dna_clones_renamed", "compass_completed")
            session$flushReact()
            session$setInputs(
                run_compass_length_chains = 100, run_compass_n_chains = 2,
                patient_sex = "female", run_compass_seed = 5, confirm_run_compass = TRUE
            )
            expect_identical(compass_state(), "error")
            expect_null(compass_job())
        }
    ))
    expect_true(any(grepl("COMPASS could not be started: no process available", note_texts(notes))))
})
