test_that("reset_analysis() keeps load-time metadata and drops analysis results", {
    obj <- synthetic_scigma_object()

    # results of an analysis
    S4Vectors::metadata(obj$mae)$compass <- list(seed = 1L)
    S4Vectors::metadata(obj$mae)$protein_normalize_method <- "NSP normalized"
    obj$dna.clones <- factor(c("clone_01", "clone_02"))
    obj$seed_log[["COMPASS"]] <- 1L

    obj$reset_analysis()

    metadata <- S4Vectors::metadata(obj$mae)
    expect_null(metadata$compass)
    expect_null(metadata$protein_normalize_method)
    expect_identical(metadata$genome_version, "hg38")
    expect_identical(metadata$name, "synthetic")
    expect_identical(metadata$empty_drops_mtx, matrix(1:4, nrow = 2))
    expect_null(obj$dna.clones)
    expect_identical(obj$seed_log, list())
})
