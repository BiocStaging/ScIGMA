# The clones that a figure uses: COMPASS clones for the COMPASS genotypes, the
# clones built from the native calls otherwise.

test_that("the COMPASS clones go with the COMPASS genotypes and the native clones with the native calls", {
    obj <- compass_origin_object()
    native_clones <- stats::setNames(factor(c("clone_01", "clone_02", "clone_01", "clone_02")), c("c1", "c3", "c4", "c7"))
    obj$dna.clones_pre_compass <- native_clones

    expect_identical(select_dna_clones(obj, use_compass = TRUE), origin_clones())
    expect_identical(select_dna_clones(obj, use_compass = FALSE), native_clones)
    # NULL while the interface is rebuilt asks for the native clones
    expect_identical(select_dna_clones(obj, use_compass = NULL), native_clones)
})

test_that("without COMPASS results the clones are the same, whatever the figure asks for", {
    obj <- compass_origin_object()
    S4Vectors::metadata(obj$mae)$compass <- NULL # no results (the assay may still be there)
    obj$dna.clones_pre_compass <- NULL
    obj$dna.clones <- origin_clones()
    expect_identical(select_dna_clones(obj, TRUE), origin_clones())
    expect_identical(select_dna_clones(obj, FALSE), origin_clones())

    obj$dna.clones_pre_compass <- origin_clones()[1:3]
    expect_identical(select_dna_clones(obj, TRUE), origin_clones()[1:3])
})

test_that("after COMPASS the native clones that are gone are not replaced by the COMPASS ones", {
    obj <- compass_origin_object()
    obj$dna.clones_pre_compass <- NULL
    expect_null(select_dna_clones(obj, use_compass = FALSE))
    expect_identical(select_dna_clones(obj, use_compass = TRUE), origin_clones())
    expect_null(select_dna_clones(ScIGMA_object$new()))
})

# Shares of native calls of the singlets of the fixture: c1 100, c2 50, c3 75, c4 100,
# c5 75, c6 25, c7 100, c8 0 (%)
test_that("the cells below the threshold of native support are left out of the clones, boundary included", {
    obj <- compass_origin_object()
    clones <- origin_clones()

    # Nothing to restrict: no threshold, no COMPASS clones, no COMPASS results
    for (min_pct in list(0, NULL, NA, -5)) {
        none <- restrict_clones_by_native_support(obj, clones, TRUE, min_pct)
        expect_false(none$active)
        expect_identical(none$clones, clones)
        expect_identical(none$kept, clones)
        expect_length(none$below, 0L)
    }
    expect_false(restrict_clones_by_native_support(obj, clones, use_compass = FALSE, min_native_pct = 80)$active)
    expect_null(restrict_clones_by_native_support(obj, NULL, TRUE, 80)$clones)
    no_results <- compass_origin_object() # a second object: R6 objects are references
    S4Vectors::metadata(no_results$mae)$compass <- NULL
    expect_false(restrict_clones_by_native_support(no_results, clones, TRUE, 80)$active)

    # 50%: c6 (25) and c8 (0) go; c2 (50) stays, the boundary is included
    half <- restrict_clones_by_native_support(obj, clones, TRUE, 50)
    expect_true(half$active)
    expect_identical(sort(half$below), c("c6", "c8"))
    expect_identical(names(half$clones), paste0("c", c(1:5, 7)))
    expect_identical(as.character(half$clones), c(rep("clone_01", 3), "clone_02", "clone_02", "clone_03"))
    expect_identical(levels(half$clones), c("clone_01", "clone_02", "clone_03"))
    expect_identical(half$clones, half$kept)

    # 80%: only the cells that are 100% native stay (75 < 80); the clones keep their names
    high <- restrict_clones_by_native_support(obj, clones, TRUE, 80)
    expect_identical(sort(high$below), paste0("c", c(2, 3, 5, 6, 8)))
    expect_identical(names(high$kept), c("c1", "c4", "c7"))
    expect_identical(as.character(high$kept), c("clone_01", "clone_02", "clone_03"))

    # A clone that loses all its cells leaves the levels (it cannot be chosen any more)
    gone <- restrict_clones_by_native_support(obj, clones, TRUE, 76)
    expect_identical(sort(gone$below), paste0("c", c(2, 3, 5, 6, 8)))
    only_clone_03 <- clones
    only_clone_03[paste0("c", 1:6)] <- NA
    expect_identical(
        levels(restrict_clones_by_native_support(obj, only_clone_03, TRUE, 50)$kept),
        "clone_03"
    )

    # Every cell is below the threshold
    all_below <- restrict_clones_by_native_support(obj, clones, TRUE, 100.5)
    expect_length(all_below$below, 8L)
    expect_length(all_below$kept, 0L)
    expect_match(native_support_message(all_below), "No cell has at least 100.5% native", fixed = TRUE)
    expect_null(native_support_message(half))
    expect_null(native_support_message(restrict_clones_by_native_support(obj, clones, TRUE, 0)))

    # The cells with no clone are not counted as below the threshold
    partial <- clones
    partial["c8"] <- NA
    expect_identical(sort(restrict_clones_by_native_support(obj, partial, TRUE, 50)$below), "c6")
})

test_that("the cells below the threshold can be greyed out instead, and the clones are counted without them", {
    obj <- compass_origin_object()
    grey <- restrict_clones_by_native_support(obj, origin_clones(), TRUE, 50, below_threshold = "grey")
    expect_identical(sort(grey$below), c("c6", "c8"))
    expect_identical(names(grey$clones), paste0("c", 1:8))
    expect_identical(
        as.character(grey$clones),
        c(rep("clone_01", 3), "clone_02", "clone_02", below_native_level, "clone_03", below_native_level)
    )
    expect_identical(levels(grey$clones), c("clone_01", "clone_02", "clone_03", below_native_level))
    # The sizes and shares of the clones leave them out: clone_02 is c4 and c5, 7 native calls of 8
    expect_identical(names(grey$kept), paste0("c", c(1:5, 7)))
    expect_identical(
        clone_support_labels(obj, grey$kept)[["clone_02"]],
        "clone_02 (n = 2; 88% native)" # 87.5 rounds to even
    )
    expect_identical(native_threshold_label(grey), "Below 50% native (n = 2)")
    expect_identical(native_threshold_note(grey), "Cells below 50% native genotype calls: greyed out (n = 2)")
    expect_identical(
        native_threshold_note(restrict_clones_by_native_support(obj, origin_clones(), TRUE, 50)),
        "Cells below 50% native genotype calls: left out (n = 2)"
    )
    expect_null(native_threshold_note(restrict_clones_by_native_support(obj, origin_clones(), TRUE, 0)))
    expect_error(restrict_clones_by_native_support(obj, origin_clones(), TRUE, 50, below_threshold = "hide"), "arg")
})
