# Two clones with a known copy number: clone B has 1.5x more reads per cell than the
# reference clone (a depth difference only), is copy-neutral (CN 2) on the first
# 108 amplicons and has a gain (CN 3) on the last 12.
simulate_cnv_clones <- function(seed = 1, n_amp = 120, cells_per_clone = 400) {
    set.seed(seed)
    copy_number <- list(ref = rep(2, n_amp), B = c(rep(2, 108), rep(3, 12)))
    efficiency <- stats::rlnorm(n_amp, 0, 0.6)
    depth <- c(ref = 1, B = 1.5)
    simulate_clone <- function(clone) {
        mu <- outer(
            efficiency * copy_number[[clone]] / 2,
            stats::rlnorm(cells_per_clone, log(30 * depth[[clone]]), 0.3)
        )
        matrix(stats::rpois(length(mu), mu), nrow = n_amp)
    }
    counts <- cbind(simulate_clone("ref"), simulate_clone("B"))
    rownames(counts) <- sprintf("amp%03d", seq_len(n_amp))
    colnames(counts) <- sprintf("cell%04d", seq_len(ncol(counts)))
    clones <- stats::setNames(
        factor(rep(c("ref", "B"), each = cells_per_clone)),
        colnames(counts)
    )
    list(counts = counts, clones = clones)
}

profile_of <- function(sim, counts = sim$counts, diploid_ref = "ref") {
    process_cnv_to_clonal_profile(
        list(filtered_cnv_mtx = counts),
        sim$clones,
        diploid_ref = diploid_ref,
        exclude_clone = "small"
    )
}

test_that("a clone-level depth difference is not read as a copy-number change", {
    sim <- simulate_cnv_clones()
    profile <- profile_of(sim)

    expect_identical(colnames(profile), c("B", "ref"))
    expect_equal(unname(profile[, "ref"]), rep(2, 120))
    expect_equal(stats::median(profile[1:108, "B"]), 2, tolerance = 0.05)
    expect_equal(mean(profile[109:120, "B"]), 3, tolerance = 0.05)
})

test_that("an amplicon without reads in the reference clone has an undefined ratio", {
    sim <- simulate_cnv_clones()
    counts <- sim$counts
    counts["amp001", sim$clones == "ref"] <- 0L
    profile <- profile_of(sim, counts)

    expect_true(all(is.na(profile["amp001", ])))
    expect_false(anyNA(profile[-1, ]))
})

test_that("cells that cannot be scaled are excluded with a warning", {
    sim <- simulate_cnv_clones()
    counts <- sim$counts
    counts[, "cell0500"] <- 0L

    expect_warning(
        profile <- profile_of(sim, counts),
        "null size factor"
    )
    expect_equal(stats::median(profile[1:108, "B"]), 2, tolerance = 0.05)
})

test_that("a reference clone without cells is an error", {
    sim <- simulate_cnv_clones()
    expect_error(profile_of(sim, diploid_ref = "absent"), "no cell")
})
