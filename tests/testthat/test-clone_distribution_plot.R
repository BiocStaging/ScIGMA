# The clone distributions of the multi-omics tab (per cluster, per gate): the labels of grouped bars overlapped
# when written horizontally on two lines; they are written vertically, on one line, above each bar.

clone_distribution_data <- function() {
    d <- data.frame(
        Cluster = factor(rep(c("0", "1"), times = c(3, 2))),
        Clone = c("clone_01", "clone_02", "clone_03", "clone_01", "clone_03"),
        Count = c(448, 45, 19, 25, 312)
    )
    d$Percentage <- stats::ave(d$Count, d$Cluster, FUN = function(x) 100 * x / sum(x))
    d
}

test_that("the clone distribution writes one vertical label per bar, with the percentage and the count", {
    d <- clone_distribution_data()
    built <- plotly::plotly_build(clone_distribution_barplot(d, "Cluster", list(), "Clones: native calls"))
    traces <- built$x$data
    expect_identical(sort(vapply(traces, function(trace) trace$name, character(1))), c("clone_01", "clone_02", "clone_03"))
    for (trace in traces) {
        expect_identical(trace$textangle, -90)
        expect_true(all(as.vector(trace$textposition) == "outside"))
        expect_false(any(grepl("<br>", trace$text, fixed = TRUE))) # one line
    }
    one <- traces[[which(vapply(traces, function(trace) trace$name, character(1)) == "clone_01")]]
    # Known answer: clone_01 is 448 of the 512 cells of cluster 0 (87.5 %) and 25 of the 337 of cluster 1 (7.4 %)
    expect_identical(as.character(one$text), c("87.5% (n=448)", "7.4% (n=25)"))
    expect_match(one$hovertext[1], "Clone:</b> clone_01", fixed = TRUE)
    expect_match(one$hovertext[1], "Cluster:</b> 0", fixed = TRUE)
    expect_identical(built$x$layout$barmode, "group")
    expect_identical(max(unlist(built$x$layout$yaxis$tickvals)), 100)
    expect_match(built$x$layout$title$text, "Clones: native calls", fixed = TRUE)
})

test_that("the gates use the same figure, with the gates on the x axis", {
    d <- clone_distribution_data()
    names(d)[names(d) == "Cluster"] <- "Gate"
    built <- plotly::plotly_build(clone_distribution_barplot(d, "Gate", list(), tick_angle = 45))
    expect_identical(built$x$layout$xaxis$tickangle, 45)
    expect_match(built$x$data[[1]]$hovertext[1], "Gate:</b>", fixed = TRUE)
})

test_that("both clone distributions of the multi-omics tab use this figure", {
    body <- paste(deparse(mod_analysis_multiomics_server), collapse = "\n")
    expect_identical(lengths(regmatches(body, gregexpr("clone_distribution_barplot(", body, fixed = TRUE))), 2L)
})
