# What is exported says where each COMPASS genotype comes from. Answers computed by hand
# from the fixture: per cell (c1 to c8) the native calls are 4, 2, 3, 4, 3, 1, 4, 0, the imputed
# ones 0, 2, 0, 0, 1, 2, 0, 4 and the contradicted ones 0, 0, 1, 0, 0, 1, 0, 0 (21, 9 and 2 of 32).

test_that("the cell table gives the counts of each origin and the share of native calls of each cell", {
    obj <- compass_origin_object()
    table <- genotype_origin_cell_table(obj)
    expect_identical(
        colnames(table),
        c("Cell_Barcode", "Genotypes_Native", "Genotypes_Imputed", "Genotypes_Contradicted", "Pct_Native")
    )
    expect_identical(table$Cell_Barcode, paste0("c", 1:8))
    expect_identical(table$Genotypes_Native, c(4L, 2L, 3L, 4L, 3L, 1L, 4L, 0L))
    expect_identical(table$Genotypes_Imputed, c(0L, 2L, 0L, 0L, 1L, 2L, 0L, 4L))
    expect_identical(table$Genotypes_Contradicted, c(0L, 0L, 1L, 0L, 0L, 1L, 0L, 0L))
    expect_equal(table$Pct_Native, c(100, 50, 75, 100, 75, 25, 100, 0))

    # The same numbers as the summary of the API
    by_cell <- summarise_genotype_origin(obj, by = "cell")
    expect_identical(table$Genotypes_Native, as.integer(by_cell$N_Native))
    expect_identical(table$Genotypes_Imputed, as.integer(by_cell$N_Imputed))
    expect_identical(table$Genotypes_Contradicted, as.integer(by_cell$N_Contradicted))
    expect_equal(table$Pct_Native, by_cell$Pct_Native)

    # The cells asked for, in their order; a doublet, or a cell COMPASS did not see, has none
    asked <- genotype_origin_cell_table(obj, c("c6", "d1", "c1", "unknown"))
    expect_identical(asked$Cell_Barcode, c("c6", "d1", "c1", "unknown"))
    expect_identical(asked$Genotypes_Native, c(1L, NA, 4L, NA))
    expect_equal(asked$Pct_Native, c(25, NA, 100, NA))
    expect_identical(rownames(asked), as.character(1:4))
})

test_that("the CSV of the origin gives words for the variants that COMPASS was given", {
    obj <- compass_origin_object()
    labelled <- genotype_origin_labelled_matrix(obj)
    expect_identical(dim(labelled), c(4L, 8L))
    expect_identical(rownames(labelled), origin_variant_ids()[1:4])
    expect_identical(colnames(labelled), paste0("c", 1:8))
    expect_true(is.character(labelled))
    expect_identical(labelled[origin_variant_ids()[1], "c6"], "contradicted") # native WT, tree HET
    expect_identical(labelled[origin_variant_ids()[1], "c5"], "imputed") # flagged by the filter mask
    expect_identical(labelled[origin_variant_ids()[4], "c8"], "imputed")
    expect_identical(labelled[origin_variant_ids()[1], "c1"], "native")
    expect_identical(sort(unique(as.vector(labelled))), c("contradicted", "imputed", "native"))
    expect_identical(
        as.vector(table(factor(as.vector(labelled), levels = c("native", "imputed", "contradicted")))),
        c(21L, 9L, 2L)
    )
    # The same cells as the matrix of the COMPASS genotypes
    expect_identical(
        colnames(labelled),
        colnames(SummarizedExperiment::assay(obj$mae[["dna_variants"]], "compass_imputed"))
    )
})

test_that("the assay of the origin follows the rows and the cells of the export, with 0 where nothing was inferred", {
    obj <- compass_origin_object()
    all_variants <- rownames(SummarizedExperiment::assay(obj$mae[["dna_variants"]], "compass_imputed"))
    cells <- c(paste0("c", 1:8), "d1")
    codes <- genotype_origin_export_matrix(obj, cells, all_variants, row_names = paste0("V", seq_along(all_variants)))
    expect_identical(dim(codes), c(5L, 9L))
    expect_identical(rownames(codes), paste0("V", 1:5))
    expect_identical(colnames(codes), cells)
    expect_true(is.integer(codes))
    expect_identical(unname(codes[1:4, 1:8]), unname(expected_origin()))
    expect_true(all(codes[5, ] == 0L)) # the variant that COMPASS was not given
    expect_true(all(codes[, "d1"] == 0L)) # a doublet
    expect_identical(codes[1, "c6"], 3L) # contradicted
    # The names of the rows are the variants when none is given
    expect_identical(rownames(genotype_origin_export_matrix(obj, cells, all_variants)), all_variants)
    expect_error(genotype_origin_export_matrix(obj, cells, c(all_variants, "chrX:1:A/G")), "Unknown variants")
})

test_that("the support of the clones is exported with the cells and the shares of each clone", {
    obj <- compass_origin_object()
    support <- clone_native_support_table(obj, origin_clones())
    expect_identical(support$Clone, c("clone_01", "clone_02", "clone_03"))
    expect_identical(support$N_Cells, c(3L, 3L, 2L))
    expect_equal(support$Pct_Native, c(75, 100 * 8 / 12, 50))
    expect_identical(support, summarise_genotype_origin(obj, by = "clone", clones = origin_clones()))
})

test_that("the run information defines the origins, gives the codes and the totals, and is empty before COMPASS", {
    obj <- compass_origin_object()
    info <- genotype_origin_info(obj)
    expect_identical(info$codes, genotype_origin_levels)
    expect_identical(names(info$definitions), c("not inferred", "native", "imputed", "contradicted"))
    expect_identical(info$overall$N_Calls, 32L)
    lines <- genotype_origin_run_info_lines(info)
    expect_identical(lines[1], "Genotype origin (COMPASS genotypes):")
    expect_true("  Codes: 0 = not inferred, 1 = native, 2 = imputed, 3 = contradicted." %in% lines)
    expect_true(any(grepl("^  imputed: no usable native call .*FILTER_MASK.*COMPASS had seen the read counts\\.$", lines)))
    expect_true(any(grepl("^  contradicted: a usable native call that COMPASS changes\\.$", lines)))
    expect_true(any(grepl("same reads", lines, fixed = TRUE)))
    expect_identical(
        lines[length(lines)],
        "  Inferred calls: 32 (native 65.6%, imputed 28.1%, contradicted 6.2%)."
    )

    none <- compass_origin_object()
    S4Vectors::metadata(none$mae)$compass <- NULL
    expect_null(genotype_origin_info(none))
    expect_null(genotype_origin_run_info_lines(NULL))
})
