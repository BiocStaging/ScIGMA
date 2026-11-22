# Regression: an error in the loading or filtering observers either ended the
# Shiny session (stop(e$message) in the loader) or left the full-screen waiter on
# screen forever (the filter observer called remove_modal_spinner() but never
# hid its waiter), while the error notification disappeared after 10 s.

recording_waiter <- function() {
    events <- character()
    list(
        show = function() events <<- c(events, "show"),
        hide = function() events <<- c(events, "hide"),
        events = function() events
    )
}
recording_notifier <- function() {
    notes <- list()
    list(
        notify = function(text, type = NULL, duration = "default") {
            notes[[length(notes) + 1L]] <<- list(text = text, type = type, duration = duration)
            invisible(NULL)
        },
        notes = function() notes
    )
}

test_that("a successful step returns its value and hides the waiter", {
    w <- recording_waiter()
    n <- recording_notifier()
    value <- scigma_run_step(w, "Step", 40 + 2, notify = n$notify)
    expect_identical(value, 42)
    expect_identical(w$events(), c("show", "hide"))
    expect_length(n$notes(), 0L)
})

test_that("assignments made in the step are visible to the caller", {
    w <- recording_waiter()
    caller <- function() {
        scigma_run_step(w, "Step", {
            produced <- "kept"
            TRUE
        })
        produced
    }
    expect_identical(caller(), "kept")
})

test_that("a failing step returns NULL, hides the waiter and notifies persistently", {
    w <- recording_waiter()
    n <- recording_notifier()
    expect_message(
        value <- scigma_run_step(
            w,
            "Loading the H5 file",
            stop("the original message"),
            notify = n$notify
        ),
        "Loading the H5 file failed: the original message"
    )
    expect_null(value)
    expect_identical(w$events(), c("show", "hide"))
    expect_length(n$notes(), 1L)
    note <- n$notes()[[1L]]
    expect_identical(note$text, "Loading the H5 file failed: the original message")
    expect_identical(note$type, "error")
    expect_null(note$duration)
})

test_that("the console log keeps the call that failed and the call stack", {
    w <- recording_waiter()
    n <- recording_notifier()
    failing_inner_function <- function() stop("deep failure")
    outer_function <- function() failing_inner_function()
    log <- testthat::capture_messages(
        scigma_run_step(w, "Step", outer_function(), notify = n$notify)
    )
    log <- paste(log, collapse = "")
    expect_match(log, "call: failing_inner_function\\(\\)")
    expect_match(log, "outer_function\\(\\)")
    expect_match(log, "call stack")
})

test_that("req()/validate() conditions are passed on without a notification", {
    w <- recording_waiter()
    n <- recording_notifier()
    silent <- structure(
        class = c("shiny.silent.error", "validation", "error", "condition"),
        list(message = "", call = NULL)
    )
    expect_error(
        scigma_run_step(w, "Step", stop(silent), notify = n$notify),
        class = "shiny.silent.error"
    )
    expect_identical(w$events(), c("show", "hide"))
    expect_length(n$notes(), 0L)
})

test_that("warnings are not treated as failures", {
    w <- recording_waiter()
    n <- recording_notifier()
    expect_warning(
        value <- scigma_run_step(w, "Step", {
            warning("only a warning")
            "done"
        }, notify = n$notify),
        "only a warning"
    )
    expect_identical(value, "done")
    expect_length(n$notes(), 0L)
})
