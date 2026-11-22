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
