# The PCA of the proteins: there are about as many components as proteins, which
# the approximate SVD (irlba) cannot do reliably ("did not converge - results
# might be invalid"). The exact SVD of the scaled matrix is used instead.

run_protein_pca <- function(obj, norm_method, seed = 42L) {
    warnings <- character()
    seurat <- withCallingHandlers(
        suppressMessages(protein_run_pca(obj, norm_method = norm_method, seed = seed)),
        warning = function(w) {
            warnings <<- c(warnings, conditionMessage(w))
            invokeRestart("muffleWarning")
        }
    )
    list(seurat = seurat, warnings = warnings)
}
# The decomposition that the PCA must give, with base R
exact_embeddings <- function(seurat) {
    scaled <- Seurat::GetAssayData(seurat, assay = "RNA", layer = "scale.data")
    decomposition <- svd(t(scaled))
    list(
        scaled = scaled,
        embeddings = decomposition$u %*% diag(decomposition$d),
        sdev = decomposition$d / sqrt(ncol(scaled) - 1)
    )
}

test_that("the PCA is the exact SVD of the scaled matrix, and does not warn about convergence", {
    run <- run_protein_pca(protein_pca_object(), "CLR")
    pca <- Seurat::Embeddings(run$seurat, "pca")
    expected <- exact_embeddings(run$seurat)

    expect_false(any(grepl("singular values|converge", run$warnings)))
    expect_identical(ncol(pca), 7L) # 8 proteins, one component fewer
    # CLR makes the proteins of a cell sum to a constant: the matrix has rank 7,
    # the case where the approximate SVD asked for components that do not exist
    expect_equal(expected$sdev[8], 0, tolerance = 1e-6)
    expect_identical(nrow(pca), 120L)
    # Same components, whatever the sign of each
    expect_equal(abs(unname(pca)), abs(expected$embeddings[, 1:7]), tolerance = 1e-6)
    expect_equal(
        unname(Seurat::Stdev(run$seurat, "pca"))[1:7],
        expected$sdev[1:7],
        tolerance = 1e-6
    )
    expect_equal(
        as.numeric(crossprod(pca[, 1], pca[, 2])),
        0,
        tolerance = 1e-6
    ) # orthogonal components
})

test_that("the PCA does not depend on the seed", {
    obj <- protein_pca_object()
    first <- Seurat::Embeddings(run_protein_pca(obj, "CLR", seed = 1L)$seurat, "pca")
    second <- Seurat::Embeddings(run_protein_pca(obj, "CLR", seed = 2L)$seurat, "pca")
    expect_identical(first, second)
})

test_that("a matrix that is not centered (DSB) is decomposed as it is, not centered", {
    skip_if_not_installed("dsb")
    run <- run_protein_pca(protein_pca_object(with_empty_drops = TRUE), "DSB")
    pca <- Seurat::Embeddings(run$seurat, "pca")
    expected <- exact_embeddings(run$seurat)

    # The premise of the test: the scaled DSB matrix is not centered
    expect_gt(max(abs(rowMeans(expected$scaled))), 1e-3)
    expect_false(any(grepl("singular values|converge", run$warnings)))
    expect_equal(abs(unname(pca)), abs(expected$embeddings[, 1:7]), tolerance = 1e-6)

    # A centered PCA would give other components
    centered <- stats::prcomp(t(expected$scaled), center = TRUE)$x[, 1:7]
    expect_gt(max(abs(abs(unname(pca)) - abs(unname(centered)))), 1e-3)
})
