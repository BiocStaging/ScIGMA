# The cells and the amplicons that the CNV analysis keeps, from the read counts of
# all the amplicons of the panel

# 5 amplicons x 4 cells. Reads above 10 per cell:
#   c1: 5 of 5 (100 %), c2: 4 of 5 (80 %), c3: 3 of 5 (60 %), c4: 1 of 5 (20 %)
# Counts equal to 10 do not count (c2, amp5), a missing count is not complete (c3, amp4).
# Mean read count of an amplicon over the cells that are kept: see each test.
cnv_completeness_object <- function() {
    cells <- paste0("c", 1:4)
    counts <- matrix(
        c(
            50L, 50L, 50L, 50L, 50L, # c1
            50L, 50L, 50L, 50L, 10L, # c2: amp5 is exactly at the depth
            50L, 50L, 50L, NA, 3L, #   c3: amp4 missing, amp5 low
            50L, 3L, 3L, 3L, 3L #     c4
        ),
        nrow = 5,
        dimnames = list(paste0("amp", 1:5), cells)
    )
    # Four DNA variants, three of them on the same amplicon
    variant_ids <- paste0("chr1:", c(100, 110, 120, 500), ":A/G")
    variants <- SingleCellExperiment::SingleCellExperiment(
        assays = list(gt = matrix(0L, nrow = 4, ncol = 4, dimnames = list(variant_ids, cells))),
        rowData = S4Vectors::DataFrame(
            amplicon = c("amp1", "amp1", "amp1", "amp2"),
            row.names = variant_ids
        )
    )
    amplicons <- SummarizedExperiment::SummarizedExperiment(
        assays = list(counts = counts),
        rowData = S4Vectors::DataFrame(dna_id = rownames(counts), row.names = rownames(counts))
    )
    mae <- MultiAssayExperiment::MultiAssayExperiment(
        experiments = list(dna_variants = variants, amplicons = amplicons),
        colData = S4Vectors::DataFrame(row.names = cells)
    )
    ScIGMA_object$new(mae = mae, mae_raw = mae)
}
cells_kept <- function(obj, completeness, depth = 10, mean_read = 0) {
    filter_cnv_matrix_by_completeness(
        obj,
        amp_completeness = completeness,
        amp_readDepth = depth,
        amp_meanCellRead = mean_read
    )$cell_selection
}

test_that("a cell is kept when enough of the amplicons of the panel exceed the read depth", {
    obj <- cnv_completeness_object()
    expect_identical(cells_kept(obj, 100), "c1")
    expect_identical(cells_kept(obj, 80), c("c1", "c2")) # 80 % is kept: the boundary is included
    expect_identical(cells_kept(obj, 60), c("c1", "c2", "c3"))
    expect_identical(cells_kept(obj, 20), c("c1", "c2", "c3", "c4"))
    expect_identical(cells_kept(obj, 0), c("c1", "c2", "c3", "c4"))
    # Above 49 reads: c1 on 5 amplicons, c2 on 4 (80 %), c3 on 3 (the missing count is not one), c4 on 1
    expect_identical(cells_kept(obj, 100, depth = 49), "c1")
    expect_identical(cells_kept(obj, 80, depth = 49), c("c1", "c2"))
    # Above 2 reads: c1, c2 and c4 on all 5 amplicons, c3 on 4 (amp4 is missing)
    expect_identical(cells_kept(obj, 100, depth = 2), c("c1", "c2", "c4"))
    expect_identical(cells_kept(obj, 80, depth = 2), c("c1", "c2", "c3", "c4"))
})

test_that("a count at the minimum depth is not complete, and a missing count is not either", {
    obj <- cnv_completeness_object()
    # c2 reads exactly 10 on amp5: above 9 it is complete (100 %), above 10 it is not (80 %)
    expect_identical(cells_kept(obj, 100, depth = 9), c("c1", "c2")) # c3: amp4 missing, c4 low
    expect_identical(cells_kept(obj, 100, depth = 10), "c1")
    # c3 has NA on amp4: 3 of 5 complete at depth 10, and 4 of 5 would not be counted for the NA
    expect_false("c3" %in% cells_kept(obj, 80))
})

test_that("the cells do not depend on the variants that were kept", {
    obj <- cnv_completeness_object()
    expected <- cells_kept(obj, 60)
    with_variants <- function(keep) {
        mae <- obj$mae
        mae[["dna_variants"]] <- mae[["dna_variants"]][keep, ]
        ScIGMA_object$new(mae = mae, mae_raw = mae)
    }
    # One variant (a single amplicon), the three variants of one amplicon, the four
    # variants, none: the panel decides, not the variants. The first two layouts
    # stopped the analysis with "contrasts can be applied only to factors with 2 or more levels"
    for (keep in list(1L, 1:3, 1:4, 4L, integer(0))) {
        expect_identical(cells_kept(with_variants(keep), 60), expected)
    }
    # No amplicon is annotated on the variants
    mae <- obj$mae
    variants <- mae[["dna_variants"]]
    SummarizedExperiment::rowData(variants)$amplicon <- NA_character_
    mae[["dna_variants"]] <- variants
    expect_identical(cells_kept(ScIGMA_object$new(mae = mae, mae_raw = mae), 60), expected)
})

test_that("the amplicons are filtered on their mean read count over the kept cells", {
    obj <- cnv_completeness_object()
    # Kept at 60 %: c1, c2, c3. Mean over them: amp1-amp3 50; amp4 (50, 50, NA) 50; amp5 (50, 10, 3) 21
    result <- filter_cnv_matrix_by_completeness(obj, 60, 10, 30)
    expect_identical(result$cell_selection, c("c1", "c2", "c3"))
    expect_identical(result$amplicon_selection, paste0("amp", 1:4))
    expect_identical(rownames(result$filtered_cnv_mtx), paste0("amp", 1:4))
    expect_identical(colnames(result$filtered_cnv_mtx), c("c1", "c2", "c3"))
    expect_equal(unname(as.matrix(result$filtered_cnv_mtx)["amp1", ]), c(50, 50, 50))
    expect_identical(unname(result$amplicon_meanCellRead_summary["TRUE"]), 4L)
    expect_identical(unname(result$amplicon_meanCellRead_summary["FALSE"]), 1L)
    # The limit is included: amp1-amp4 have a mean of exactly 50, amp5 of 21
    expect_identical(filter_cnv_matrix_by_completeness(obj, 60, 10, 50)$amplicon_selection, paste0("amp", 1:4))
    expect_identical(filter_cnv_matrix_by_completeness(obj, 60, 10, 50.5)$amplicon_selection, character(0))
    # A lower limit keeps amp5 (mean 21)
    expect_identical(filter_cnv_matrix_by_completeness(obj, 60, 10, 20)$amplicon_selection, paste0("amp", 1:5))
})

test_that("no cell passing gives a warning and an empty result", {
    obj <- cnv_completeness_object()
    expect_warning(
        result <- filter_cnv_matrix_by_completeness(obj, 100, 60, 0),
        "No cells passed the amplicon completeness filter"
    )
    expect_identical(result$cell_selection, character(0))
    expect_identical(dim(result$filtered_cnv_mtx), c(0L, 0L))
})

test_that("an input that is not a number, or a panel without amplicon, is refused clearly", {
    obj <- cnv_completeness_object()
    expect_error(filter_cnv_matrix_by_completeness(obj, NA_real_, 10, 10), "must each be a single number")
    expect_error(filter_cnv_matrix_by_completeness(obj, 50, NULL, 10), "must each be a single number")
    expect_error(filter_cnv_matrix_by_completeness(obj, c(50, 60), 10, 10), "must each be a single number")
    expect_error(filter_cnv_matrix_by_completeness(obj, "50", 10, 10), "must each be a single number")

    empty <- obj
    empty$mae[["amplicons"]] <- empty$mae[["amplicons"]][0, ]
    expect_error(filter_cnv_matrix_by_completeness(empty, 50, 10, 10), "has no amplicon")
})
