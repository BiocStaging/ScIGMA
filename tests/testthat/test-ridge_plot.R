# The ridge plot with many antibodies: a selection of markers (the first 20 by default) and a height that
# follows their number. A panel of 45 antibodies, as reported by a reviewer, is simulated.

ridge_test_object <- function(n_markers = 45L, n_cells = 120L, seed = 11L) {
    set.seed(seed)
    markers <- sprintf("M%02d", seq_len(n_markers))
    cells <- sprintf("cell%03d", seq_len(n_cells))
    counts <- matrix(stats::rpois(n_markers * n_cells, lambda = 20), n_markers, n_cells, dimnames = list(markers, cells))
    proteins <- SummarizedExperiment::SummarizedExperiment(assays = list(counts = counts))
    ScIGMA_object$new(mae = MultiAssayExperiment::MultiAssayExperiment(list(proteins = proteins)))
}

ridge_markers_drawn <- function(p) {
    built <- plotly::plotly_build(p)
    as.character(built$x$layout$yaxis$ticktext)
}

test_that("the markers of the ridge plot: the first 20 by default, the selection in its order otherwise", {
    available <- sprintf("M%02d", 1:45)
    expect_identical(ridge_plot_markers(available), available[1:20])
    expect_identical(ridge_plot_markers(available[1:7]), available[1:7])
    expect_identical(ridge_plot_markers(available, c("M45", "M02", "M45")), c("M45", "M02"))
    expect_identical(ridge_plot_markers(available, character()), available[1:20])
    expect_error(ridge_plot_markers(available, c("M02", "CD999")), "Unknown protein markers: CD999")
})

test_that("the height grows by 30 pixels per marker, from 400 pixels", {
    expect_identical(ridge_plot_height(1), 400L)
    expect_identical(ridge_plot_height(9), 400L)
    expect_identical(ridge_plot_height(20), 720L)
    expect_identical(ridge_plot_height(45), 1470L)
})

test_that("with 45 antibodies the ridge plot draws 20 by default and any selection on demand", {
    obj <- ridge_test_object()
    by_default <- generate_protein_ridgeplot(obj)
    expect_setequal(ridge_markers_drawn(by_default), sprintf("M%02d", 1:20))
    expect_identical(plotly::plotly_build(by_default)$x$layout$height, 720L)

    all_of_them <- generate_protein_ridgeplot(obj, markers = sprintf("M%02d", 1:45))
    expect_setequal(ridge_markers_drawn(all_of_them), sprintf("M%02d", 1:45))
    expect_identical(plotly::plotly_build(all_of_them)$x$layout$height, 1470L)

    chosen <- generate_protein_ridgeplot(obj, markers = c("M45", "M03", "M10"))
    drawn <- ridge_markers_drawn(chosen)
    expect_setequal(drawn, c("M45", "M03", "M10"))
    expect_identical(drawn[length(drawn)], "M45") # the first marker asked for is at the top

    expect_error(generate_protein_ridgeplot(obj, markers = "CD3"), "Unknown protein markers")
})
