test_that("COMPASS regions follow the genomic order and match the region matrix", {
    obj <- synthetic_scigma_object()
    inputs <- suppressMessages(prepare_compass_inputs(obj))

    expected_regions <- c(
        "1_NRAS", "2_DNMT3A", "3_A_ORPHAN_1", "4_KIT", "11_WT1", "12_KRAS", "X_BCOR"
    )
    expect_identical(inputs$region_names, expected_regions)
    expect_identical(inputs$region_names, rownames(inputs$region_matrix))
    expect_identical(
        inputs$region_chromosomes,
        c("1", "2", "3", "4", "11", "12", "X")
    )

    # variants point to the (0-based) region of their amplicon: KIT, NRAS, BCOR
    expect_identical(inputs$locus_regions, c(3L, 0L, 6L))
    expect_identical(inputs$locus_chromosomes, c("4", "1", "X"))

    # a region is the mean of its amplicons (integer part), cells are unchanged
    counts <- SummarizedExperiment::assay(obj$mae[["amplicons"]], "counts")
    expect_identical(
        unname(inputs$region_matrix["1_NRAS", ]),
        as.integer((counts["A_NRAS_1", ] + counts["A_NRAS_2", ]) / 2)
    )
    expect_identical(colnames(inputs$region_matrix), colnames(counts))
})

test_that("an amplicon without a gene forms its own region", {
    obj <- synthetic_scigma_object()
    inputs <- suppressMessages(prepare_compass_inputs(obj))
    expect_true("3_A_ORPHAN_1" %in% inputs$region_names)
    expect_false(any(grepl("Unknown", inputs$region_names)))
})
