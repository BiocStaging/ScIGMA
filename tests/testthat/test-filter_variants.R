# filter_variant_ScIGMA_mae() used to realize the whole genotype matrix (about 39
# bytes per genotype: 13 GB at 6,000 cells x 55,000 variants) and now reads the
# cells block by block. The filtering is element-wise, so the result must be
# exactly the one of the previous implementation, which is kept below as the
# reference.

# Its defaults follow the defaults of the package (scigma_filter_defaults()), so that a call with the defaults
# is compared with the same thresholds.
reference_filter_variants <- function(
    obj,
    min.dp = scigma_filter_defaults()$min_dp,
    min.gq = scigma_filter_defaults()$min_gq,
    vaf.ref = scigma_filter_defaults()$vaf_ref,
    vaf.hom = scigma_filter_defaults()$vaf_hom,
    vaf.het = scigma_filter_defaults()$vaf_het,
    min.cell.pt = scigma_filter_defaults()$min_cell_pt,
    min.mut.cell.pt = scigma_filter_defaults()$min_mut_cell_pt
) {
    vaf_mtx <- SummarizedExperiment::assay(obj$mae[["dna_variants"]], "vaf")
    gt_mtx <- SummarizedExperiment::assay(obj$mae[["dna_variants"]], "gt")
    dp_mtx <- SummarizedExperiment::assay(obj$mae[["dna_variants"]], "dp")
    gq_mtx <- SummarizedExperiment::assay(obj$mae[["dna_variants"]], "gq")

    dp_tf <- dp_mtx < min.dp
    gq_tf <- gq_mtx < min.gq
    vaf_ref_tf <- (vaf_mtx > vaf.ref) & (gt_mtx == 0L)
    vaf_hom_tf <- (vaf_mtx < vaf.hom) & (gt_mtx == 2L)
    vaf_het_tf <- (vaf_mtx < vaf.het) & (gt_mtx == 1L)
    keep_mask <- !(dp_tf | gq_tf | vaf_ref_tf | vaf_hom_tf | vaf_het_tf)
    gt_mtx[!keep_mask] <- 3L
    vaf_mtx[gt_mtx == 3L] <- -1

    num_variants <- nrow(gt_mtx)
    num_cells <- ncol(gt_mtx)
    gt_mtx_realized <- DelayedArray::realize(gt_mtx)
    cell_cover_per_variant <- DelayedMatrixStats::rowSums2(gt_mtx_realized != 3L)
    mut_cells_per_variant <- DelayedMatrixStats::rowSums2(
        (gt_mtx_realized == 1L) | (gt_mtx_realized == 2L)
    )
    variant_keep_tf <- (cell_cover_per_variant > num_cells * (min.cell.pt / 100)) &
        (mut_cells_per_variant > num_cells * (min.mut.cell.pt / 100))
    cell_keep_tf <- DelayedMatrixStats::colSums2(gt_mtx_realized != 3L) >
        num_variants * (min.cell.pt / 100)

    mae_filtered <- obj$mae[, cell_keep_tf, drop = FALSE]
    mae_filtered[["dna_variants"]] <- mae_filtered[["dna_variants"]][
        variant_keep_tf, , drop = FALSE
    ]
    SummarizedExperiment::assay(mae_filtered[["dna_variants"]], "vaf") <-
        vaf_mtx[variant_keep_tf, cell_keep_tf, drop = FALSE]
    SummarizedExperiment::assay(mae_filtered[["dna_variants"]], "gt") <-
        gt_mtx[variant_keep_tf, cell_keep_tf, drop = FALSE]
    ScIGMA_object$new(mae = mae_filtered)
}

# Same variants, same cells and same filtered genotypes and frequencies as the
# reference; returns the number of variants and cells kept.
expect_same_filtering <- function(obj, block_cells = NULL, ...) {
    expected <- reference_filter_variants(obj, ...)$mae[["dna_variants"]]
    actual <- suppressMessages(
        filter_variant_ScIGMA_mae(obj, ..., block_cells = block_cells)
    )$mae[["dna_variants"]]

    expect_identical(rownames(actual), rownames(expected))
    expect_identical(colnames(actual), colnames(expected))
    for (layer in c("vaf", "gt", "dp", "gq")) {
        expect_identical(
            as.matrix(SummarizedExperiment::assay(actual, layer)),
            as.matrix(SummarizedExperiment::assay(expected, layer)),
            label = layer
        )
    }
    c(variants = nrow(actual), cells = ncol(actual))
}

test_that("the call filters give known answers on the thresholds", {
    calls <- mask_variant_calls(
        dp = matrix(c(9L, 10L, 10L, 20L, 20L, 20L, 20L, 20L, 20L), 1),
        gq = matrix(c(40L, 30L, 29L, 40L, 40L, 40L, 40L, 40L, 40L), 1),
        vaf = matrix(c(50, 5, 50, 5.1, 95, 94, 35, 34, 50), 1),
        gt = matrix(c(1L, 0L, 1L, 0L, 2L, 2L, 1L, 1L, 3L), 1),
        min.dp = 10, min.gq = 30, vaf.ref = 5, vaf.hom = 95, vaf.het = 35
    )
    # low depth | pass (vaf == vaf.ref) | low quality | vaf > vaf.ref for a
    # reference call | pass (vaf == vaf.hom) | vaf < vaf.hom for a homozygous
    # call | pass (vaf == vaf.het) | vaf < vaf.het for a heterozygous call |
    # genotype already missing
    expect_identical(calls$gt, matrix(c(3L, 0L, 3L, 3L, 2L, 3L, 1L, 3L, 3L), 1))
    expect_identical(calls$vaf, matrix(c(-1, 5, -1, -1, 95, -1, 35, -1, -1), 1))
})

test_that("the block size follows the memory budget, in multiples of 64 cells, at least 128", {
    # 1000 MB / (150 bytes x variants), rounded down to a multiple of 64
    expect_identical(resolve_filter_block_cells(NULL, 55438), 128L) # 120 cells: floor of 128
    expect_identical(resolve_filter_block_cells(NULL, 27719), 192L) # 240 cells
    expect_identical(resolve_filter_block_cells(NULL, 200), 33280L) # 33,333 cells
    expect_identical(resolve_filter_block_cells(100, 5), 100L)
    withr::local_options(ScIGMA.filter_block_mb = 2000)
    expect_identical(resolve_filter_block_cells(NULL, 27719), 448L) # 481 cells
    expect_error(resolve_filter_block_cells(0, 5), "positive")
    expect_error(resolve_filter_block_cells(c(1, 2), 5), "single")
})

test_that("in-memory data: one block gives the result of the reference", {
    # Strict prevalence thresholds, so that the synthetic data lose cells as well as variants and the comparison
    # covers both filters (with the defaults of the package every synthetic cell passes)
    kept <- expect_same_filtering(
        filter_test_object(filter_test_data()),
        min.cell.pt = 50, min.mut.cell.pt = 1, vaf.het = 35
    )
    expect_gt(kept[["variants"]], 5)
    expect_lt(kept[["variants"]], 190)
    expect_gt(kept[["cells"]], 50)
    expect_lt(kept[["cells"]], 300)
})

test_that("blocks that do not divide the cells give the result of the reference", {
    obj <- filter_test_object(filter_test_data())
    thresholds <- list(
        min.dp = 8, min.gq = 25, vaf.ref = 6, vaf.hom = 90, vaf.het = 25,
        min.cell.pt = 30, min.mut.cell.pt = 10
    )
    for (block in c(1, 7, 64, 100, 299, 300, 1000)) {
        kept <- do.call(
            expect_same_filtering,
            c(list(obj, block_cells = block), thresholds)
        )
        expect_gt(kept[["variants"]], 5)
    }
})

test_that("HDF5-backed data give the result of the reference", {
    obj <- filter_test_object(filter_test_data(seed = 2), backing = "hdf5")
    expect_s4_class(
        SummarizedExperiment::assay(obj$mae[["dna_variants"]], "gt"),
        "DelayedMatrix"
    )
    kept <- expect_same_filtering(obj, block_cells = 100)
    expect_gt(kept[["variants"]], 5)
    expect_same_filtering(obj, min.cell.pt = 20, min.mut.cell.pt = 5)
})

test_that("nothing is kept when no call passes", {
    obj <- filter_test_object(filter_test_data(n_variants = 40, n_cells = 70))
    kept <- expect_same_filtering(obj, block_cells = 64, min.dp = 1000)
    expect_identical(kept, c(variants = 0L, cells = 0L))
})

test_that("the filtered genotypes and frequencies are DelayedMatrix objects with the same names", {
    obj <- filter_test_object(filter_test_data(n_variants = 50, n_cells = 100))
    filtered <- suppressMessages(filter_variant_ScIGMA_mae(obj, min.cell.pt = 30))
    experiment <- filtered$mae[["dna_variants"]]
    for (layer in c("vaf", "gt", "dp", "gq")) {
        assay <- SummarizedExperiment::assay(experiment, layer)
        expect_s4_class(assay, "DelayedMatrix")
        expect_identical(dimnames(assay), list(rownames(experiment), colnames(experiment)))
    }
    expect_type(as.matrix(SummarizedExperiment::assay(experiment, "gt")), "integer")
    expect_type(as.matrix(SummarizedExperiment::assay(experiment, "vaf")), "double")
})

# ---- Pre-selection of the variants ------------------------------------------

# The object restricted to some rows: what the reference sees of a selection
subset_filter_object <- function(obj, rows) {
    mae <- obj$mae
    mae[["dna_variants"]] <- mae[["dna_variants"]][rows, , drop = FALSE]
    ScIGMA_object$new(mae = mae)
}

test_that("a pre-selection gives what the reference gives on those variants alone", {
    data <- filter_test_data(seed = 4)
    for (backing in c("memory", "hdf5")) {
        obj <- filter_test_object(data, backing = backing)
        chosen <- sprintf("v%03d", seq(10, 170, by = 2))
        rows <- match(chosen, rownames(obj$mae[["dna_variants"]]))
        expected <- reference_filter_variants(
            subset_filter_object(obj, rows),
            min.cell.pt = 30,
            min.mut.cell.pt = 5
        )$mae[["dna_variants"]]
        # Order and duplicates of the request do not matter
        request <- c(rev(chosen), chosen[1:3])

        actual <- suppressMessages(filter_variant_ScIGMA_mae(
            obj, variants = request, min.cell.pt = 30, min.mut.cell.pt = 5,
            block_cells = 64
        ))$mae[["dna_variants"]]

        expect_gt(nrow(actual), 5)
        expect_lt(nrow(actual), length(chosen))
        expect_identical(rownames(actual), rownames(expected))
        expect_identical(colnames(actual), colnames(expected))
        for (layer in c("vaf", "gt", "dp", "gq")) {
            expect_identical(
                as.matrix(SummarizedExperiment::assay(actual, layer)),
                as.matrix(SummarizedExperiment::assay(expected, layer)),
                label = paste(backing, layer)
            )
        }
    }
})

test_that("keep_selected keeps the chosen variants whatever their prevalence, and nothing else changes", {
    data <- filter_test_data(seed = 4)
    obj <- filter_test_object(data)
    # v001 is never genotyped and v002 never has enough depth
    chosen <- c("v001", "v002", sprintf("v%03d", 20:60))
    rows <- match(chosen, rownames(obj$mae[["dna_variants"]]))

    default <- suppressMessages(filter_variant_ScIGMA_mae(obj, variants = chosen))
    forced <- suppressMessages(filter_variant_ScIGMA_mae(
        obj, variants = chosen, keep_selected = TRUE
    ))

    expect_false(any(c("v001", "v002") %in% rownames(default$mae[["dna_variants"]])))
    forced_experiment <- forced$mae[["dna_variants"]]
    expect_identical(rownames(forced_experiment), chosen) # all of them, in the order of the table
    # The cells do not depend on keep_selected
    expect_identical(colnames(forced_experiment), colnames(default$mae[["dna_variants"]]))

    forced_gt <- as.matrix(SummarizedExperiment::assay(forced_experiment, "gt"))
    forced_vaf <- as.matrix(SummarizedExperiment::assay(forced_experiment, "vaf"))
    expect_true(all(forced_gt["v001", ] == 3L)) # never genotyped: missing everywhere
    expect_true(all(forced_vaf["v001", ] == -1))
    # The quality filters of the genotypes still apply to the kept variants
    cells <- match(colnames(forced_experiment), colnames(obj$mae[["dna_variants"]]))
    defaults <- scigma_filter_defaults()
    expected <- mask_variant_calls(
        dp = data$dp[rows, cells], gq = data$gq[rows, cells],
        vaf = data$vaf[rows, cells], gt = data$gt[rows, cells],
        min.dp = defaults$min_dp, min.gq = defaults$min_gq, vaf.ref = defaults$vaf_ref,
        vaf.hom = defaults$vaf_hom, vaf.het = defaults$vaf_het
    )
    expect_identical(unname(forced_gt), unname(expected$gt))
    expect_identical(unname(forced_vaf), unname(expected$vaf))

    # Without a selection keep_selected has nothing to keep
    all_default <- suppressMessages(filter_variant_ScIGMA_mae(obj))
    all_forced <- suppressMessages(filter_variant_ScIGMA_mae(obj, keep_selected = TRUE))
    expect_identical(
        rownames(all_forced$mae[["dna_variants"]]),
        rownames(all_default$mae[["dna_variants"]])
    )
})

test_that("the selection is recorded, and an unusable selection is refused", {
    obj <- filter_test_object(filter_test_data(seed = 4))
    chosen <- sprintf("v%03d", 30:80)
    filtered <- suppressMessages(filter_variant_ScIGMA_mae(
        obj, variants = rev(chosen), keep_selected = TRUE
    ))
    record <- S4Vectors::metadata(filtered$mae)$variant_preselection
    expect_identical(record$n_selected, length(chosen))
    expect_identical(record$n_kept, length(chosen))
    expect_true(record$keep_selected)
    expect_identical(record$ids, chosen) # in the order of the table

    # No selection, no record
    expect_null(S4Vectors::metadata(
        suppressMessages(filter_variant_ScIGMA_mae(obj))$mae
    )$variant_preselection)

    expect_error(
        filter_variant_ScIGMA_mae(obj, variants = c("v001", "nope", "chr9:1:A/C")),
        "Unknown variants in the selection \\(2\\): nope, chr9:1:A/C"
    )
    expect_error(filter_variant_ScIGMA_mae(obj, variants = character()), "empty")
})
