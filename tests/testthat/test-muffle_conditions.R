# muffle_conditions() drops only the conditions it is told about; the patterns of
# R's own messages follow the language of the session.

test_that("an expected warning is dropped, another one reaches the caller", {
    value <- muffle_conditions({
        warning("expected thing happened")
        42
    }, warnings = "expected thing")
    expect_identical(value, 42)
    expect_warning(
        muffle_conditions(warning("something else"), warnings = "expected thing"),
        "something else"
    )
    expect_warning(muffle_conditions(warning("no pattern given")), "no pattern given")
})

test_that("messages are dropped by pattern, or all of them with '.'", {
    expect_message(
        muffle_conditions({
            message("progress 1/3")
            message("other news")
        }, messages = "^progress"),
        "other news"
    )
    expect_silent(muffle_conditions({
        message("a")
        message("b")
    }, messages = "."))
    # A warning is not a message
    expect_warning(muffle_conditions(warning("w"), messages = "."), "w")
})

test_that("the patterns escape the special characters of the message and match the integers", {
    pattern <- translated_pattern("Quick-TRANSfer stage steps exceeded maximum (= %d)", "R-stats")
    expect_true(grepl(pattern, gettextf("Quick-TRANSfer stage steps exceeded maximum (= %d)", 12L, domain = "R-stats")))
    expect_false(grepl(pattern, "Quick-TRANSfer stage steps exceeded maximum = 12"))
    expect_length(translated_pattern("did not converge in %d iteration", "R-stats",
                                     plural = "did not converge in %d iterations"), 2L)
})

test_that("coercion and kmeans warnings are dropped, in English and in French", {
    check <- function() {
        expect_identical(muffle_conditions(as.numeric(c("1", "a")), warnings = coercion_warnings()), c(1, NA))
        expect_identical(muffle_conditions(as.integer("1e20"), warnings = coercion_warnings()), NA_integer_)
        x <- c(1, 2, 3, 10, 11, 12, 30, 31)
        expect_warning(stats::kmeans(x, centers = 3, iter.max = 1L, algorithm = "Lloyd"))
        expect_no_warning(muffle_conditions(
            stats::kmeans(x, centers = 3, iter.max = 1L, algorithm = "Lloyd"),
            warnings = kmeans_convergence_warnings()
        ))
    }
    withr::with_language("en", check())
    french <- withr::with_language("fr", gettext("NAs introduced by coercion", domain = "R"))
    skip_if(identical(french, "NAs introduced by coercion"), "no French translation of R installed")
    withr::with_language("fr", check())
})

test_that("the helpers that read numbers from text no longer warn", {
    expect_no_warning(expect_identical(native_pct_value("abc"), 0))
    expect_no_warning(expect_identical(as.character(recode_genotype(c("0", "x", NA))), c("WT", "Missing/ADO", "Missing/ADO")))
})
