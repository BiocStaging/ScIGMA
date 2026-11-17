test_that("scigma_seed() resolves argument, option and default in that order", {
    withr::local_options(ScIGMA.seed = NULL)
    expect_identical(scigma_seed(), 42L)

    withr::local_options(ScIGMA.seed = 7)
    expect_identical(scigma_seed(), 7L)
    expect_identical(scigma_seed(3), 3L)
})

test_that("scigma_seed() rejects invalid seeds", {
    for (bad in list(-1, 1.5, NA_real_, c(1, 2), "a", 2^31)) {
        expect_error(scigma_seed(bad), "single non-negative integer")
    }
})

test_that("scigma_local_seed() seeds the draws and restores the session RNG", {
    draw <- function(seed) {
        scigma_local_seed(seed)
        stats::runif(3)
    }
    set.seed(123)
    before <- .Random.seed

    a <- draw(5)
    b <- draw(5)
    c <- draw(6)

    expect_identical(a, b)
    expect_false(identical(a, c))
    expect_identical(.Random.seed, before)
})

test_that("NSP normalization is reproducible and leaves the session RNG untouched", {
    counts <- synthetic_protein_counts()
    run <- function(seed) {
        utils::capture.output(
            res <- suppressMessages(suppressWarnings(
                NSP$new(random_state = seed)$transform(counts)
            ))
        )
        res
    }
    set.seed(99)
    before <- .Random.seed

    a <- run(11)
    b <- run(11)
    c <- run(12)

    expect_identical(a, b)
    expect_false(identical(a, c))
    expect_identical(.Random.seed, before)
})

test_that("compute_umap_metrics() is reproducible for a given seed", {
    set.seed(3)
    cells <- paste0("cell", 1:200)
    high <- matrix(stats::rnorm(200 * 5), 200, 5, dimnames = list(cells, NULL))
    low <- matrix(stats::rnorm(200 * 2), 200, 2, dimnames = list(cells, NULL))

    m1 <- compute_umap_metrics(high, low, k = 10, sample_size = 60, seed = 5)
    m2 <- compute_umap_metrics(high, low, k = 10, sample_size = 60, seed = 5)
    m3 <- compute_umap_metrics(high, low, k = 10, sample_size = 60, seed = 6)

    expect_identical(m1, m2)
    expect_false(identical(m1, m3))
})

test_that("COMPASS runs are reproducible for a given seed and ignore R's RNG", {
    inputs <- synthetic_compass_inputs()
    run <- function(seed) {
        prefix <- tempfile("compass_")
        utils::capture.output(
            out <- suppressMessages(do.call(
                run_compass_mcmc,
                c(
                    inputs,
                    list(
                        output_prefix = prefix,
                        chains = 2L,
                        chain_length = 30L,
                        seed = seed
                    )
                )
            ))
        )
        list(prefix = prefix, result = out)
    }
    read_outputs <- function(run) {
        suffixes <- c(
            "_tree.gv",
            "_cellAssignments.tsv",
            "_cellAssignmentProbs.tsv",
            "_nodes_genotypes.tsv"
        )
        lapply(paste0(run$prefix, suffixes), readLines)
    }

    set.seed(10)
    before <- .Random.seed

    a <- run(1L)
    b <- run(1L)

    expect_identical(attr(a$result, "seed"), 1L)
    expect_identical(read_outputs(a), read_outputs(b))
    expect_identical(.Random.seed, before)
})
