# Heatmap of the z-scored protein abundance per DNA clone.

# The z-scores that the heatmap must show, computed apart from the package code:
# base-R scale() over all the cells, no variation -> 0, bounded to +-clip.
expected_zscores <- function(obj, clip = 3) {
    counts <- SummarizedExperiment::assay(obj$mae[["proteins"]], "counts")
    zscores <- t(scale(t(counts)))
    zscores[is.nan(zscores)] <- 0
    attr(zscores, "scaled:center") <- NULL
    attr(zscores, "scaled:scale") <- NULL
    pmax(pmin(zscores, clip), -clip)
}
draw_heatmap <- function(ht) {
    grDevices::pdf(NULL)
    withr::defer(grDevices::dev.off())
    ComplexHeatmap::draw(ht)
}
tiny_protein_object <- function(counts) {
    cells <- colnames(counts)
    mae <- MultiAssayExperiment::MultiAssayExperiment(
        experiments = list(
            proteins = SummarizedExperiment::SummarizedExperiment(
                assays = list(counts = counts)
            )
        ),
        colData = S4Vectors::DataFrame(row.names = cells)
    )
    ScIGMA_object$new(mae = mae, filetype = "DNA & Protein")
}

test_that("the z-score of a protein is centred, scaled, and 0 when it does not vary", {
    counts <- rbind(
        A = c(1, 2, 3, 4), # mean 2.5, sd sqrt(5/3)
        B = c(0, 0, 0, 100), # mean 25, sd 50
        C = c(10, 10, 10, 10), # no variation
        D = c(0.1, 0.1, 0.1, 0.1) # no variation, not exactly representable
    )
    colnames(counts) <- paste0("c", 1:4)
    obj <- tiny_protein_object(counts)

    zscores <- protein_zscore_matrix(obj)
    expect_equal(zscores["A", ], c(-1.5, -0.5, 0.5, 1.5) / sqrt(5 / 3), ignore_attr = TRUE)
    expect_equal(zscores["B", ], c(-0.5, -0.5, -0.5, 1.5), ignore_attr = TRUE)
    expect_identical(unname(zscores["C", ]), rep(0, 4))
    expect_identical(unname(zscores["D", ]), rep(0, 4))
    expect_identical(dimnames(zscores), dimnames(counts))

    # Mean 0 and standard deviation 1 for every protein that varies
    expect_equal(rowMeans(zscores[c("A", "B"), ]), c(A = 0, B = 0))
    expect_equal(apply(zscores[c("A", "B"), ], 1, stats::sd), c(A = 1, B = 1))

    # Bounds
    clipped <- protein_zscore_matrix(obj, clip = 1)
    expect_equal(clipped["B", ], c(-0.5, -0.5, -0.5, 1), ignore_attr = TRUE)
    expect_equal(
        clipped["A", ],
        c(-1, -0.5 / sqrt(5 / 3), 0.5 / sqrt(5 / 3), 1),
        ignore_attr = TRUE
    )
    expect_lte(max(abs(clipped)), 1)
})

test_that("missing values stay missing and do not move the other z-scores", {
    counts <- rbind(A = c(1, 2, 3, NA), B = c(5, 5, NA, 5))
    colnames(counts) <- paste0("c", 1:4)
    zscores <- protein_zscore_matrix(tiny_protein_object(counts))
    expect_equal(zscores["A", 1:3], c(-1, 0, 1), ignore_attr = TRUE) # mean 2, sd 1
    expect_true(is.na(zscores["A", 4]))
    expect_identical(unname(zscores["B", ]), c(0, 0, NA, 0))
})

test_that("the normalized assay is used when it exists, and an unknown assay is refused", {
    obj <- protein_heatmap_object(with_normalized = TRUE)
    expect_identical(protein_assay_name(obj), "normalized")
    expect_identical(protein_assay_name(protein_heatmap_object()), "counts")

    normalized <- SummarizedExperiment::assay(obj$mae[["proteins"]], "normalized")
    expect_equal(
        protein_zscore_matrix(obj)["P1", ],
        unname(scale(normalized["P1", ]))[, 1],
        ignore_attr = TRUE
    )
    expect_error(protein_zscore_matrix(obj, assay = "dsb"), "no assay 'dsb'")
    expect_error(protein_zscore_matrix(ScIGMA_object$new()), "no protein data")
})

test_that("the pseudo-bulk heatmap shows the mean z-score of each clone, largest clone first", {
    obj <- protein_heatmap_object()
    zscores <- expected_zscores(obj)

    ht <- generate_protein_heatmap(obj, mode = "clones")
    expect_s4_class(ht, "Heatmap")
    # "small", "unassigned" and the cells without clone are not shown
    expect_identical(colnames(ht@matrix), c("clone_02", "clone_01", "clone_03"))
    expect_identical(rownames(ht@matrix), paste0("P", 1:4))
    expect_equal(ht@matrix[, "clone_02"], rowMeans(zscores[, 1:6]))
    expect_equal(ht@matrix[, "clone_01"], rowMeans(zscores[, 7:10]))
    expect_equal(ht@matrix[, "clone_03"], zscores[, 11])
    expect_identical(unname(ht@matrix["P3", ]), rep(0, 3))

    # The z-score is taken over all the cells, shown or not: hiding a clone does
    # not change the values of the others
    fewer <- generate_protein_heatmap(obj, mode = "clones", exclude = c("small", "clone_01"))
    expect_identical(colnames(fewer@matrix), c("clone_02", "clone_03"))
    expect_equal(fewer@matrix[, "clone_02"], ht@matrix[, "clone_02"])

    # Unassigned cells come last, whatever their number; "small" is shown on request
    with_unassigned <- generate_protein_heatmap(obj, mode = "clones", include_unassigned = TRUE)
    expect_identical(
        colnames(with_unassigned@matrix),
        c("clone_02", "clone_01", "clone_03", "unassigned")
    )
    expect_equal(with_unassigned@matrix[, "unassigned"], rowMeans(zscores[, 12:13]))
    everything <- generate_protein_heatmap(
        obj,
        mode = "clones", include_unassigned = TRUE, exclude = NULL
    )
    expect_identical(
        colnames(everything@matrix),
        c("clone_02", "clone_01", "small", "clone_03", "unassigned")
    )
    expect_equal(everything@matrix[, "small"], rowMeans(zscores[, 14:15]))
})

test_that("the clones are clustered from three clones on, and the proteins on request", {
    obj <- protein_heatmap_object()
    three <- generate_protein_heatmap(obj, mode = "clones")
    expect_true(three@column_dend_param$cluster)
    expect_true(three@row_dend_param$cluster)
    expect_setequal(ComplexHeatmap::column_order(draw_heatmap(three)), 1:3)

    expect_false(generate_protein_heatmap(obj, mode = "clones", cluster_clones = FALSE)@column_dend_param$cluster)
    unclustered <- generate_protein_heatmap(obj, mode = "clones", cluster_proteins = FALSE)
    expect_false(unclustered@row_dend_param$cluster)
    expect_equal(ComplexHeatmap::row_order(draw_heatmap(unclustered)), 1:4)

    # Two clones cannot be clustered meaningfully
    two <- generate_protein_heatmap(obj, mode = "clones", exclude = c("small", "clone_03"))
    expect_identical(ncol(two@matrix), 2L)
    expect_false(two@column_dend_param$cluster)
    expect_no_error(draw_heatmap(two))
})

test_that("the cell heatmap groups the cells by clone and clusters them inside each clone", {
    obj <- protein_heatmap_object()
    zscores <- expected_zscores(obj)

    ht <- generate_protein_heatmap(obj, mode = "cells")
    expect_identical(colnames(ht@matrix), paste0("cell", 1:11))
    expect_equal(ht@matrix, zscores[, 1:11])
    expect_identical(
        as.character(ht@column_title),
        c("clone_02\nn = 6", "clone_01\nn = 4", "clone_03\nn = 1")
    )

    order <- ComplexHeatmap::column_order(draw_heatmap(ht))
    expect_identical(names(order), c("clone_02", "clone_01", "clone_03"))
    expect_setequal(order$clone_02, 1:6)
    expect_setequal(order$clone_01, 7:10)
    expect_identical(order$clone_03, 11L)
    # clone_02 holds two interleaved profiles (cells 1, 3, 5 and 2, 4, 6): the
    # clustering puts each profile in one block
    profile <- ifelse(order$clone_02 %% 2 == 1, "odd", "even")
    expect_length(rle(profile)$lengths, 2L)

    # Without clustering inside the clones the cells keep their order
    flat <- generate_protein_heatmap(obj, mode = "cells", cluster_within_clones = FALSE)
    expect_identical(ComplexHeatmap::column_order(draw_heatmap(flat))$clone_02, 1:6)
})

test_that("a large clone is subsampled with a logged seed, reproducibly, without touching the RNG", {
    obj <- protein_heatmap_object()
    expect_length(obj$seed_log, 0L)
    unsampled <- generate_protein_heatmap(obj, mode = "cells")
    expect_length(obj$seed_log, 0L) # nothing to log when nothing is subsampled
    expect_equal(ncol(unsampled@matrix), 11L)

    first <- generate_protein_heatmap(obj, mode = "cells", max_cells_per_clone = 3, seed = 5)
    expect_identical(obj$seed_log[["Protein heatmap subsampling"]], 5L)
    expect_identical(
        as.character(first@column_title),
        c("clone_02\nn = 3 of 6", "clone_01\nn = 3 of 4", "clone_03\nn = 1")
    )
    shown <- colnames(first@matrix)
    expect_length(shown, 7L)
    expect_length(intersect(shown, paste0("cell", 1:6)), 3L)
    expect_length(intersect(shown, paste0("cell", 7:10)), 3L)
    expect_true("cell11" %in% shown)
    # The cells keep their original order
    expect_identical(shown, shown[order(as.integer(sub("cell", "", shown)))])
    expect_identical(
        colnames(generate_protein_heatmap(obj, mode = "cells", max_cells_per_clone = 3, seed = 5)@matrix),
        shown
    )

    # The z-scores are those of the whole population, not of the subsample
    expect_equal(first@matrix, expected_zscores(obj)[, shown])

    # The random state of the session is left as it was
    set.seed(10)
    expected_draw <- stats::runif(1)
    set.seed(10)
    generate_protein_heatmap(obj, mode = "cells", max_cells_per_clone = 3, seed = 7)
    expect_identical(stats::runif(1), expected_draw)

    # The pseudo-bulk mode uses every cell
    expect_equal(
        generate_protein_heatmap(obj, mode = "clones", max_cells_per_clone = 3)@matrix[, "clone_02"],
        rowMeans(expected_zscores(obj)[, 1:6])
    )
})

test_that("the scale of the colours follows the bound and the observed means", {
    obj <- protein_heatmap_object()
    cells <- generate_protein_heatmap(obj, mode = "cells", clip = 1.5)
    breaks <- function(ht) attr(ht@matrix_color_mapping@col_fun, "breaks")
    expect_lte(max(abs(cells@matrix)), 1.5)
    expect_equal(breaks(cells), c(-1.5, 0, 1.5))

    # Pseudo-bulk: symmetric, up to the largest mean, rounded up to 0.1
    clones <- generate_protein_heatmap(obj, mode = "clones")
    limit <- ceiling(max(abs(clones@matrix)) * 10) / 10
    expect_equal(breaks(clones), c(-limit, 0, limit))
    expect_gte(limit, max(abs(clones@matrix)))
    expect_lt(limit, max(abs(clones@matrix)) + 0.1 + 1e-9)
})

test_that("the legend has no tick beyond the colour scale", {
    expect_identical(protein_heatmap_legend_ticks(3), as.numeric(-3:3))
    expect_identical(protein_heatmap_legend_ticks(1.9), c(-1.5, -1, -0.5, 0, 0.5, 1, 1.5))
    expect_identical(protein_heatmap_legend_ticks(0.6), c(-0.5, -0.25, 0, 0.25, 0.5))
    expect_identical(protein_heatmap_legend_ticks(10), as.numeric(seq(-10, 10, by = 2)))
    for (limit in c(0.1, 0.9, 1.5, 2.5, 4.2, 7)) {
        ticks <- protein_heatmap_legend_ticks(limit)
        expect_lte(max(abs(ticks)), limit)
        expect_equal(ticks, -rev(ticks))
        expect_true(0 %in% ticks)
    }

    obj <- protein_heatmap_object()
    cells <- generate_protein_heatmap(obj, mode = "cells", clip = 3)
    expect_identical(cells@matrix_legend_param$at, as.numeric(-3:3))
    clones <- generate_protein_heatmap(obj, mode = "clones")
    limit <- max(attr(clones@matrix_color_mapping@col_fun, "breaks"))
    expect_lte(max(abs(clones@matrix_legend_param$at)), limit)
})

test_that("the clone colours come from the object, with a default for the others", {
    obj <- protein_heatmap_object()
    colors <- protein_heatmap_clone_colors(obj, c("clone_02", "clone_01", "unassigned"))
    expect_identical(colors, c(clone_02 = "#112233", clone_01 = "#445566", unassigned = "#aaaaaa"))

    obj$dna_clone_colors <- NULL
    default <- protein_heatmap_clone_colors(obj, c("clone_02", "clone_09", "unassigned"))
    expect_identical(names(default), c("clone_02", "clone_09", "unassigned"))
    expect_true(all(grepl("^#[0-9A-Fa-f]{6,8}$", default)))
    expect_identical(default[["unassigned"]], "#bdbdbd")
    expect_no_error(draw_heatmap(generate_protein_heatmap(obj, mode = "cells")))
    expect_no_error(draw_heatmap(generate_protein_heatmap(obj, mode = "clones")))
})

test_that("a heatmap that cannot be built says why", {
    obj <- protein_heatmap_object()

    no_clones <- protein_heatmap_object()
    no_clones$dna.clones <- NULL
    expect_error(generate_protein_heatmap(no_clones), "Missing clonal assignment")

    # No cell of the protein data has a clone that can be shown
    only_small <- protein_heatmap_object()
    only_small$dna.clones <- stats::setNames(
        factor(rep("small", 3)),
        c("cell1", "cell2", "cell3")
    )
    expect_error(generate_protein_heatmap(only_small), "No cell with protein data")

    foreign <- protein_heatmap_object()
    foreign$dna.clones <- stats::setNames(factor(rep("clone_02", 3)), c("x1", "x2", "x3"))
    expect_error(generate_protein_heatmap(foreign), "No cell with protein data")

    expect_error(generate_protein_heatmap(obj, clip = 0), "positive number")
    expect_error(generate_protein_heatmap(obj, clip = c(1, 2)), "positive number")
    expect_error(generate_protein_heatmap(obj, max_cells_per_clone = 0), "at least 1")
    expect_error(generate_protein_heatmap(obj, mode = "genes"), "should be one of")

    # Missing values cannot be clustered
    with_na <- protein_heatmap_object()
    counts <- SummarizedExperiment::assay(with_na$mae[["proteins"]], "counts")
    counts["P1", "cell1"] <- NA
    SummarizedExperiment::assay(with_na$mae[["proteins"]], "counts") <- counts
    expect_error(generate_protein_heatmap(with_na, mode = "cells"), "missing values")
    # The mean of a clone ignores them
    pseudo_bulk <- generate_protein_heatmap(with_na, mode = "clones")
    expect_false(anyNA(pseudo_bulk@matrix))
    z_without_cell1 <- protein_zscore_matrix(with_na, clip = 3)["P1", 2:6]
    expect_equal(pseudo_bulk@matrix["P1", "clone_02"], mean(z_without_cell1))
})

test_that("a heatmap of many cells is rasterised and still draws", {
    skip_on_cran()
    n_cells <- 1500
    cells <- paste0("cell", seq_len(n_cells))
    set.seed(3)
    counts <- matrix(stats::rpois(5 * n_cells, 50), nrow = 5, dimnames = list(paste0("P", 1:5), cells))
    obj <- tiny_protein_object(counts)
    obj$dna.clones <- stats::setNames(
        factor(rep(c("clone_02", "clone_01"), c(1000, 500))),
        cells
    )
    ht <- generate_protein_heatmap(obj, mode = "cells")
    expect_identical(ncol(ht@matrix), as.integer(n_cells))
    expect_no_error(draw_heatmap(ht))
})
