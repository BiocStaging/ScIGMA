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

# What protein_run_pca() tells a progress bar: each of the 5 steps once, in order,
# with the method that is really applied
record_progress <- function(obj, norm_method, ...) {
    calls <- list()
    # Seurat and dsb warn about the tiny synthetic data; the warnings are not what is tested here
    seurat <- suppressWarnings(suppressMessages(protein_run_pca(
        obj,
        norm_method = norm_method,
        seed = 42L,
        progress = function(step, n_steps, label) {
            calls[[length(calls) + 1L]] <<- list(step = step, n_steps = n_steps, label = label)
        },
        ...
    )))
    list(
        seurat = seurat,
        steps = vapply(calls, `[[`, integer(1), "step"),
        n_steps = vapply(calls, `[[`, integer(1), "n_steps"),
        labels = vapply(calls, `[[`, character(1), "label")
    )
}

test_that("the progress function gets the 5 steps in order and does not change the result", {
    recorded <- record_progress(protein_pca_object(), "CLR")
    expect_identical(recorded$steps, 1:5)
    expect_identical(recorded$n_steps, rep(5L, 5L))
    expect_identical(
        recorded$labels,
        c(
            "CLR normalization",
            "Creating the Seurat object",
            "Variable features and scaling",
            "PCA (7 components)", # 8 proteins, one component fewer
            "Neighbour graph"
        )
    )
    plain <- suppressWarnings(suppressMessages(protein_run_pca(protein_pca_object(), "CLR", seed = 42L)))
    expect_identical(
        Seurat::Embeddings(recorded$seurat, "pca"),
        Seurat::Embeddings(plain, "pca")
    )
})

test_that("the first step names the method that is applied, including the fall back on CLR", {
    expect_identical(record_progress(protein_pca_object(), "asinh")$labels[1], "asinh normalization (cofactor 5)")
    expect_identical(
        record_progress(protein_pca_object(), "asinh", asinh_cofactor = 3)$labels[1],
        "asinh normalization (cofactor 3)"
    )
    expect_identical(record_progress(protein_pca_object(), "NSP")$labels[1], "NSP normalization")

    # DSB without empty droplets: CLR is applied, and the step says so
    no_drops <- protein_pca_object()
    fallback <- record_progress(no_drops, "DSB")
    expect_identical(fallback$labels[1], "No empty droplets for DSB: CLR normalization instead")
    expect_identical(S4Vectors::metadata(no_drops$mae)$protein_normalize_method, "CLR normalized")

    skip_if_not_installed("dsb")
    with_drops <- protein_pca_object(with_empty_drops = TRUE)
    dsb <- record_progress(with_drops, "DSB")
    expect_identical(dsb$labels[1], "DSB normalization (empty droplets as background)")
    expect_identical(S4Vectors::metadata(with_drops$mae)$protein_normalize_method, "DSB normalized")
})

test_that("an unknown method is refused before any step is reported", {
    calls <- 0L
    expect_error(
        suppressWarnings(suppressMessages(protein_run_pca(
            protein_pca_object(),
            "unknown",
            progress = function(...) calls <<- calls + 1L
        ))),
        "Unknown normalization method"
    )
    expect_identical(calls, 0L)
})
