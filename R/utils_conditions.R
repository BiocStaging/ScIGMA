#' Evaluate an expression and drop only the expected warnings and messages
#'
#' A warning (a message) is dropped when its text matches one of the regular
#' expressions of `warnings` (`messages`); every other condition reaches the
#' caller. Unlike `suppressWarnings()`, a warning that was not foreseen is still
#' shown.
#'
#' @param expr Expression to evaluate.
#' @param warnings,messages Regular expressions (character vectors).
#' @return The value of `expr`.
#' @noRd
muffle_conditions <- function(expr, warnings = character(0), messages = character(0)) {
    matches <- function(text, patterns) {
        length(patterns) > 0L && any(vapply(patterns, grepl, logical(1L), x = text))
    }
    withCallingHandlers(
        expr,
        warning = function(w) {
            if (matches(conditionMessage(w), warnings)) {
                invokeRestart("muffleWarning")
            }
        },
        message = function(m) {
            if (matches(conditionMessage(m), messages)) {
                invokeRestart("muffleMessage")
            }
        }
    )
}

#' Regular expression of a message of R in the language of the session
#'
#' R translates its messages, so a pattern written in English fails in another
#' language. The text is taken from the translation catalogue of the session,
#' its special characters are escaped, and each `%d` matches an integer.
#'
#' @param template Message as written in the R sources.
#' @param domain Translation domain: `"R"` for the C code of R, `"R-stats"` for
#'   the R code of the stats package, and so on.
#' @param plural Plural form of the message, or `NULL`. With a plural form, both
#'   forms are returned.
#' @return Character vector of regular expressions.
#' @noRd
translated_pattern <- function(template, domain, plural = NULL) {
    texts <- if (is.null(plural)) {
        gettext(template, domain = domain)
    } else {
        c(ngettext(1L, template, plural, domain = domain), ngettext(2L, template, plural, domain = domain))
    }
    texts <- gsub("([][{}()+*^$|\\\\?.])", "\\\\\\1", unique(texts))
    gsub("%d", "[0-9]+", texts, fixed = TRUE)
}

#' Warnings of `as.numeric()` and `as.integer()` on values that are not numbers
#' @noRd
coercion_warnings <- function() {
    c(
        translated_pattern("NAs introduced by coercion", "R"),
        translated_pattern("NAs introduced by coercion to integer range", "R")
    )
}

#' Warnings of `stats::kmeans()` when it stops before convergence
#' @noRd
kmeans_convergence_warnings <- function() {
    c(
        translated_pattern("did not converge in %d iteration", "R-stats", plural = "did not converge in %d iterations"),
        translated_pattern("Quick-TRANSfer stage steps exceeded maximum (= %d)", "R-stats")
    )
}
