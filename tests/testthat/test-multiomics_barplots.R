# Barplots of the DNA clones per protein cluster and per gate: the cells that
# have no clone are shown as "Missing". Assigning "Missing" into the factor of
# the clones gave a warning when it was not a level, and left such cells as NA.

test_that("the cells without clone are labelled Missing, as the last level, without warning", {
    clones <- stats::setNames(
        factor(c("clone_02", "clone_01", "clone_02"), levels = c("clone_01", "clone_02")),
        c("a", "b", "c")
    )
    expect_no_warning(labels <- clone_labels_with_missing(clones, c("a", "b", "x", "c", "y")))
    expect_identical(as.character(labels), c("clone_02", "clone_01", "Missing", "clone_02", "Missing"))
    expect_identical(levels(labels), c("clone_01", "clone_02", "Missing"))

    # Every cell has a clone: same labels, no value changes, "Missing" still last
    expect_no_warning(all_known <- clone_labels_with_missing(clones, c("c", "b")))
    expect_identical(as.character(all_known), c("clone_02", "clone_01"))
    expect_identical(levels(all_known), c("clone_01", "clone_02", "Missing"))

    # A clone named "Missing" is not duplicated; plain character input works
    expect_identical(
        levels(clone_labels_with_missing(c(a = "x", b = "Missing", c = "w"), c("a", "z"))),
        c("w", "x", "Missing")
    )
    expect_identical(
        as.character(clone_labels_with_missing(c(a = "x", b = "w"), c("a", "z"))),
        c("x", "Missing")
    )
})

test_that("the clones per cluster barplot counts the cells without clone as Missing", {
    obj <- barplot_test_object()
    expect_no_warning(plot <- generate_multi_barplot_clones_per_cluster(obj))
    data <- plot$data
    value <- function(cluster, clone) {
        data$Percentage[data$Cluster == cluster & data$Clone == clone]
    }
    expect_false(anyNA(data$Clone))
    # Cluster 0: cells 1-4 clone_01, 5-6 clone_02; cluster 1: 7-8 clone_01, 9 clone_02, 10-12 none
    expect_equal(value("0", "clone_01"), 4 / 6 * 100)
    expect_equal(value("0", "clone_02"), 2 / 6 * 100)
    expect_length(value("0", "Missing"), 0L)
    expect_equal(value("1", "clone_01"), 2 / 6 * 100)
    expect_equal(value("1", "clone_02"), 1 / 6 * 100)
    expect_equal(value("1", "Missing"), 3 / 6 * 100)
    expect_equal(as.numeric(tapply(data$Percentage, data$Cluster, sum)), c(100, 100))
    expect_identical(levels(data$Clone), c("clone_01", "clone_02", "Missing"))
})

test_that("with a clone for every cell the clones per cluster barplot is unchanged", {
    obj <- barplot_test_object()
    cells <- paste0("cell", 1:12)
    obj$dna.clones <- stats::setNames(
        factor(rep(c("clone_01", "clone_02"), 6), levels = c("clone_01", "clone_02")),
        cells
    )
    expect_no_warning(plot <- generate_multi_barplot_clones_per_cluster(obj))
    expect_identical(sort(unique(as.character(plot$data$Clone))), c("clone_01", "clone_02"))
    expect_equal(plot$data$Percentage, rep(50, 4))
})

test_that("the clones per gate barplot counts the cells without clone as Missing", {
    obj <- barplot_test_object()
    # Cells 7 and 8 are in both gates: the last gate defined wins
    obj$protein_gates <- list(G1 = paste0("cell", 1:8), G2 = paste0("cell", 7:12))
    expect_no_warning(plot <- generate_multi_barplot_clones_per_gate(obj))
    data <- plot$data
    value <- function(gate, clone) {
        data$Percentage[data$Gate == gate & data$Clone == clone]
    }
    expect_false(anyNA(data$Clone))
    expect_equal(value("G1", "clone_01"), 4 / 6 * 100)
    expect_equal(value("G1", "clone_02"), 2 / 6 * 100)
    expect_equal(value("G2", "clone_01"), 2 / 6 * 100)
    expect_equal(value("G2", "clone_02"), 1 / 6 * 100)
    expect_equal(value("G2", "Missing"), 3 / 6 * 100)
})
