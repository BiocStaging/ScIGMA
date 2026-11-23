# Origin of the COMPASS genotypes: native, imputed, not inferred.
# See the table in helper-synthetic.R for the cells of the fixture.

NATIVE <- 1L
IMPUTED <- 2L
LEGACY_CONTRADICTED <- 3L # the code that objects saved before 0.99.7 may hold

test_that("each combination of native call, mask and COMPASS genotype has its origin", {
    compass <- matrix(c(0, 1, 2, 0, 1, 2, 0, 1, 2, 0, 3, NA), nrow = 1)
    # native: confirmed (x3), a usable native call that the tree changes (x3: imputed), missing
    # (3 and NA), missing again, then COMPASS gives nothing
    native <- matrix(c(0, 1, 2, 1, 2, 0, 3, NA, 3, 0, 0, 0), nrow = 1)
    origin <- compute_genotype_origin(native, NULL, compass)
    expect_identical(
        as.integer(origin),
        c(NATIVE, NATIVE, NATIVE, IMPUTED, IMPUTED, IMPUTED, IMPUTED, IMPUTED, IMPUTED, NATIVE, 0L, 0L)
    )
    expect_type(origin, "integer")

    # A call that the filter mask flags is not usable, whether it agrees with COMPASS or not
    flagged <- matrix(c(0, 1, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0), nrow = 1) # cells 2 and 10
    flagged_origin <- compute_genotype_origin(native, flagged, compass)
    expect_identical(as.integer(flagged_origin)[c(2, 10)], c(IMPUTED, IMPUTED))
    expect_identical(as.integer(flagged_origin)[-c(2, 10)], as.integer(origin)[-c(2, 10)])

    # NA in the mask is not a flag; a logical mask is read as 0/1
    expect_identical(
        compute_genotype_origin(native, matrix(NA, nrow = 1, ncol = 12), compass),
        origin
    )
    expect_identical(
        as.integer(compute_genotype_origin(native, matrix(c(TRUE, rep(FALSE, 11)), nrow = 1), compass))[1],
        IMPUTED
    )
})

test_that("the origin keeps the dimnames of the COMPASS genotypes and refuses mismatched matrices", {
    compass <- matrix(c(0L, 1L, 2L, 0L), nrow = 2, dimnames = list(c("a", "b"), c("x", "y")))
    native <- matrix(c(0L, 1L, 2L, 1L), nrow = 2)
    origin <- compute_genotype_origin(native, NULL, compass)
    expect_identical(dimnames(origin), dimnames(compass))
    expect_identical(unname(origin), matrix(c(NATIVE, NATIVE, NATIVE, IMPUTED), nrow = 2))
    expect_error(compute_genotype_origin(native[1, , drop = FALSE], NULL, compass), "same dimensions")
    expect_error(compute_genotype_origin(native, native[, 1, drop = FALSE], compass), "same dimensions")
})

test_that("the origin of the fixture is the hand-computed one, from the MAE", {
    obj <- compass_origin_object()
    origin <- compute_compass_origin(obj$mae)
    expect_identical(origin, expected_origin())
    expect_identical(dim(origin), c(4L, 8L)) # no doublet, no non-target variant
    expect_identical(sum(origin == NATIVE), 21L)
    expect_identical(sum(origin == IMPUTED), 11L) # 9 without a usable native call, 2 that the tree changes
    expect_false(any(origin == LEGACY_CONTRADICTED))

    # Delayed (HDF5-like) native matrices give the same result
    mae <- obj$mae
    experiment <- mae[["dna_variants"]]
    SummarizedExperiment::assay(experiment, "gt") <- DelayedArray::DelayedArray(
        SummarizedExperiment::assay(experiment, "gt")
    )
    SummarizedExperiment::assay(experiment, "variant_filter_mask") <- DelayedArray::DelayedArray(
        SummarizedExperiment::assay(experiment, "variant_filter_mask")
    )
    mae[["dna_variants"]] <- experiment
    expect_identical(compute_compass_origin(mae), origin)

    # No filter mask in the experiment: the flagged call of c5 becomes native
    no_mask <- obj$mae
    experiment <- no_mask[["dna_variants"]]
    SummarizedExperiment::assay(experiment, "variant_filter_mask") <- NULL
    no_mask[["dna_variants"]] <- experiment
    expected_no_mask <- expected_origin()
    expected_no_mask["chr1:100:A/G", "c5"] <- NATIVE
    expect_identical(compute_compass_origin(no_mask), expected_no_mask)
})

test_that("objects saved before the targets were recorded are read through the rows that COMPASS filled", {
    obj <- compass_origin_object()
    S4Vectors::metadata(obj$mae)$compass$target_variants <- NULL
    expect_identical(compute_compass_origin(obj$mae), expected_origin())
})

test_that("has_compass needs both the metadata and the imputed assay", {
    obj <- compass_origin_object()
    expect_true(has_compass(obj))
    expect_true(has_compass(obj$mae)) # a MAE is accepted too

    purged <- compass_origin_object()
    S4Vectors::metadata(purged$mae)$compass <- NULL # the assay outlives the purge of the metadata
    expect_true("compass_imputed" %in% SummarizedExperiment::assayNames(purged$mae[["dna_variants"]]))
    expect_false(has_compass(purged))

    no_assay <- compass_origin_object()
    experiment <- no_assay$mae[["dna_variants"]]
    SummarizedExperiment::assay(experiment, "compass_imputed") <- NULL
    no_assay$mae[["dna_variants"]] <- experiment
    expect_false(has_compass(no_assay))

    expect_false(has_compass(ScIGMA_object$new()))
})

test_that("the stored origin and the one computed on the fly are the same", {
    stored <- compass_origin_object(with_origin = TRUE)
    on_the_fly <- compass_origin_object(with_origin = FALSE)
    expect_false(is.null(S4Vectors::metadata(stored$mae)$compass$origin))
    expect_null(S4Vectors::metadata(on_the_fly$mae)$compass$origin)
    expect_identical(get_genotype_origin(stored), expected_origin())
    expect_identical(get_genotype_origin(on_the_fly), expected_origin())
})

test_that("an origin stored before the merge of contradicted into imputed is read as imputed", {
    # What apply_compass_results() stored until 0.99.6: code 3 where a usable native call is changed
    # by the tree (c3-v2 and c6-v1 in the fixture)
    then <- expected_origin()
    then["chr1:200:C/T", "c3"] <- LEGACY_CONTRADICTED
    then["chr1:100:A/G", "c6"] <- LEGACY_CONTRADICTED
    expect_identical(fold_contradicted_origin(then), expected_origin())

    mae <- compass_origin_object(with_origin = TRUE)$mae
    compass <- S4Vectors::metadata(mae)$compass
    compass$origin <- then
    S4Vectors::metadata(mae)$compass <- compass
    saved_then <- ScIGMA_object$new(mae = mae, filetype = "DNA")
    saved_then$dna.clones <- origin_clones()

    expect_identical(get_genotype_origin(saved_then), expected_origin())
    expect_identical(
        summarise_genotype_origin(saved_then, by = "clone"),
        summarise_genotype_origin(compass_origin_object(), by = "clone")
    )
    # The stored matrix itself is left alone
    expect_true(any(S4Vectors::metadata(saved_then$mae)$compass$origin == LEGACY_CONTRADICTED))
})

test_that("the origin can be read for chosen variants and cells", {
    obj <- compass_origin_object()
    ids <- origin_variant_ids()

    chosen <- get_genotype_origin(obj, variants = ids[c(3, 1)], cells = c("c6", "c1", "nobody"))
    expect_identical(dimnames(chosen), list(ids[c(3, 1)], c("c6", "c1"))) # unknown barcodes dropped
    expect_identical(chosen[ids[1], ], c(c6 = IMPUTED, c1 = NATIVE))

    # A variant that exists but that COMPASS was not given: not inferred
    not_given <- get_genotype_origin(obj, variants = ids[5])
    expect_identical(unname(not_given), matrix(0L, nrow = 1, ncol = 8))
    expect_identical(colnames(not_given), paste0("c", 1:8))

    expect_error(get_genotype_origin(obj, variants = c(ids[1], "chr9:1:A/C")), "Unknown variants: chr9:1:A/C")
    expect_error(get_genotype_origin(ScIGMA_object$new()), "COMPASS has not been run")
})

test_that("the summaries count the calls as computed by hand", {
    obj <- compass_origin_object()

    overall <- summarise_genotype_origin(obj)
    expect_identical(nrow(overall), 1L)
    expect_identical(c(overall$N_Calls, overall$N_Native, overall$N_Imputed), c(32L, 21L, 11L))
    expect_equal(c(overall$Pct_Native, overall$Pct_Imputed), 100 * c(21, 11) / 32)
    expect_false(any(grepl("Contradicted", names(overall))))

    per_variant <- summarise_genotype_origin(obj, by = "variant")
    expect_identical(per_variant$Variant_ID, origin_variant_ids()[1:4])
    expect_identical(per_variant$N_Native, c(4L, 5L, 6L, 6L))
    expect_identical(per_variant$N_Imputed, c(4L, 3L, 2L, 2L))

    per_cell <- summarise_genotype_origin(obj, by = "cell")
    expect_identical(per_cell$Barcode, paste0("c", 1:8))
    expect_identical(per_cell$N_Calls, rep(4L, 8))
    expect_equal(per_cell$Pct_Native, c(100, 50, 75, 100, 75, 25, 100, 0))
    expect_equal(per_cell$Pct_Imputed, c(0, 50, 25, 0, 25, 75, 0, 100))

    # Every row sums to its calls, whatever the level
    for (by in c("variant", "cell", "clone", "clone_variant")) {
        table <- summarise_genotype_origin(obj, by = by)
        expect_identical(table$N_Native + table$N_Imputed, table$N_Calls)
    }
})

test_that("the clone summaries pool the calls of the cells of each clone", {
    obj <- compass_origin_object()
    per_clone <- summarise_genotype_origin(obj, by = "clone")
    expect_identical(per_clone$Clone, c("clone_01", "clone_02", "clone_03"))
    expect_identical(per_clone$N_Cells, c(3L, 3L, 2L))
    expect_identical(per_clone$N_Calls, c(12L, 12L, 8L))
    expect_identical(per_clone$N_Native, c(9L, 8L, 4L))
    expect_identical(per_clone$N_Imputed, c(3L, 4L, 4L))
    expect_equal(per_clone$Pct_Native, c(75, 100 * 8 / 12, 50))
    # Cells whose four calls are all native: c1 | c4 | c7
    expect_equal(per_clone$Pct_Cells_Fully_Native, c(100 / 3, 100 / 3, 50))

    per_clone_variant <- summarise_genotype_origin(obj, by = "clone_variant")
    expect_identical(nrow(per_clone_variant), 12L)
    row <- per_clone_variant[per_clone_variant$Clone == "clone_01" & per_clone_variant$Variant_ID == origin_variant_ids()[2], ]
    expect_identical(c(row$N_Cells, row$N_Native, row$N_Imputed), c(3L, 1L, 2L)) # c1 N, c2 I, c3 I (changed by the tree)

    # A cell without clone is left out of the clones; clones can be given for a MAE
    partial <- origin_clones()[-8]
    without_c8 <- summarise_genotype_origin(obj, by = "clone", clones = partial)
    expect_identical(without_c8$N_Cells, c(3L, 3L, 1L))
    expect_identical(without_c8$N_Imputed[3], 0L)
    from_mae <- summarise_genotype_origin(obj$mae, by = "clone", clones = origin_clones())
    expect_identical(from_mae, per_clone)
    expect_error(summarise_genotype_origin(obj$mae, by = "clone"), "No clones")

    # Renamed clones: the summary follows the names that are there now
    renamed <- origin_clones()
    levels(renamed) <- c("tumour", "subclone", "rare")
    expect_identical(summarise_genotype_origin(obj, by = "clone", clones = renamed)$Clone, c("tumour", "subclone", "rare"))
})

test_that("cells can be selected on the share of native calls, boundary included", {
    obj <- compass_origin_object()
    expect_identical(native_supported_cells(obj, 0), paste0("c", 1:8))
    expect_identical(native_supported_cells(obj, NULL), paste0("c", 1:8))
    expect_identical(native_supported_cells(obj, 50), paste0("c", c(1, 2, 3, 4, 5, 7)))
    expect_identical(native_supported_cells(obj, 75), paste0("c", c(1, 3, 4, 5, 7)))
    expect_identical(native_supported_cells(obj, 100), paste0("c", c(1, 4, 7)))
    expect_identical(native_supported_cells(obj, 1), paste0("c", 1:7)) # c8 has no native call
    expect_length(native_supported_cells(obj, 100.1), 0L)
})

test_that("nothing is summarised without COMPASS results", {
    expect_error(summarise_genotype_origin(ScIGMA_object$new()), "COMPASS has not been run")
})

test_that("calls that COMPASS did not infer are left out of the counts and percentages", {
    obj <- compass_origin_object(with_origin = TRUE)
    stored <- S4Vectors::metadata(obj$mae)$compass$origin
    stored[1, "c1"] <- 0L # COMPASS gave no genotype for this call
    S4Vectors::metadata(obj$mae)$compass$origin <- stored

    per_cell <- summarise_genotype_origin(obj, by = "cell")
    expect_identical(per_cell$N_Calls[1], 3L)
    expect_equal(per_cell$Pct_Native[1], 100) # 3 native out of 3 inferred calls, not out of 4 variants
    expect_identical(summarise_genotype_origin(obj)$N_Calls, 31L)
    expect_identical(summarise_genotype_origin(obj, by = "variant")$N_Calls[1], 7L)
    # c1 stays fully native although one of its calls is not inferred
    expect_equal(summarise_genotype_origin(obj, by = "clone")$Pct_Cells_Fully_Native[1], 100 / 3)

    # A cell with no inferred call has no percentage and is never selected by a threshold
    stored[, "c8"] <- 0L
    S4Vectors::metadata(obj$mae)$compass$origin <- stored
    expect_true(is.na(summarise_genotype_origin(obj, by = "cell")$Pct_Native[8]))
    expect_false("c8" %in% native_supported_cells(obj, 1))
    expect_true("c8" %in% native_supported_cells(obj, 0))
})
