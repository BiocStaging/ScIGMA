#' Run one step of the workflow behind a waiter and report its failures
#'
#' @description
#' Shows `waiter`, evaluates `expr`, and hides the waiter whatever happens. A
#' failure does not end the Shiny session (an uncaught error in an observer
#' does) and does not leave the overlay on screen: the original message is shown
#' in a notification that stays until it is dismissed, and the call that raised
#' it and a condensed call stack are written to the console, where the
#' `stop(e$message)` pattern used to lose them.
#'
#' Conditions of class `shiny.silent.error` (raised by `req()` and
#' `validate()`) are not failures: they are passed on unchanged.
#'
#' @param waiter A `waiter::Waiter` (anything with `show()` and `hide()`).
#' @param label Character. What the step does, e.g. "Loading the H5 file".
#' @param expr Expression evaluated in the calling environment: assignments made
#'   in `expr` are visible to the caller.
#' @param notify Function showing a message to the user, called as
#'   `notify(text, type = "error", duration = NULL)`; injectable for tests.
#'
#' @return The value of `expr`, or `NULL` if it failed (callers stop with
#'   `req(!is.null(result))`).
#' @noRd
scigma_run_step <- function(
    waiter,
    label,
    expr,
    notify = shiny::showNotification
) {
    waiter$show()
    on.exit(waiter$hide(), add = TRUE)

    log_failure <- function(e) {
        if (inherits(e, "shiny.silent.error")) {
            return(invisible(NULL))
        }
        one_line <- function(x) {
            substr(paste(deparse(x, nlines = 1L), collapse = " "), 1L, 120L)
        }
        frames <- vapply(
            utils::tail(sys.calls(), 15L),
            one_line,
            character(1)
        )
        message(
            "[ScIGMA] ", label, " failed: ", conditionMessage(e),
            "\n  call: ", one_line(conditionCall(e)),
            "\n  call stack (outermost first):\n    ",
            paste(frames, collapse = "\n    ")
        )
    }

    # The calling handler sits inside tryCatch so that it runs where the error
    # is signalled, before the stack is unwound.
    # A single handler: handlers of one tryCatch() are nested, so a condition
    # re-raised from a first handler would be caught by the next one.
    tryCatch(
        withCallingHandlers(expr, error = log_failure),
        error = function(e) {
            if (inherits(e, "shiny.silent.error")) {
                stop(e)
            }
            notify(
                paste0(label, " failed: ", conditionMessage(e)),
                type = "error",
                duration = NULL
            )
            NULL
        }
    )
}

#' Content of a waiter that reports the step of a workflow
#'
#' @description
#' A spinner, "Step k of n: label" and a bar of the steps that are done (the step
#' in progress is not counted: the bar is empty before the first step ends and
#' full only when the last one has).
#'
#' @param step Integer. The step in progress (`0` before the first: the label
#'   is then shown alone).
#' @param n_steps Integer. Number of steps.
#' @param label Character. What the step does.
#'
#' @return A `shiny::tagList` for `Waiter$new(html = )` or `Waiter$update(html = )`.
#' @noRd
step_progress_html <- function(step, n_steps, label) {
    done <- max(step - 1L, 0L)
    shiny::tagList(
        waiter::spin_loaders(1, color = "black"),
        shiny::div(
            style = "margin-top: 1rem; color: black; text-align: center;",
            shiny::p(
                style = "margin-bottom: 0.25rem;",
                if (step > 0L) {
                    sprintf("Step %d of %d: %s", step, n_steps, label)
                } else {
                    label
                }
            ),
            shiny::tags$progress(
                value = done,
                max = n_steps,
                style = "width: 16rem;"
            )
        )
    )
}
