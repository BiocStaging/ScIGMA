# The masking experiment (validation_masking_task(), R/fct_validation.R) with a fake
# COMPASS. Fixture: 12 cells in three groups, 3 variants
#   c1-c4   0 0 0
#   c5-c8   1 0 0
#   c9-c12  1 1 2
# Known: every call but v3 of c12. Confident: every known call but v1 of c1.
# Confident calls: v1 WT 3 (c2-c4), HET 8; v2 WT 8, HET 4; v3 WT 8, HOM 3 (c9-c11):
# 34 calls, WT 19, HET 12, HOM 3.

masking_fixture <- function() {
    variants <- c("v1", "v2", "v3")
    cells <- paste0("c", 1:12)
    profile <- rbind(c(0L, 0L, 0L), c(1L, 0L, 0L), c(1L, 1L, 2L))
    native <- t(profile[rep(1:3, each = 4L), ])
    dimnames(native) <- list(variants, cells)
    ref <- ifelse(native == 0L, 20L, ifelse(native == 1L, 10L, 0L))
    alt <- ifelse(native == 0L, 0L, ifelse(native == 1L, 10L, 20L))
    storage.mode(ref) <- "integer"
    storage.mode(alt) <- "integer"
    region <- matrix(100L, 2L, 12L, dimnames = list(c("r1", "r2"), cells))
    known <- matrix(TRUE, 3L, 12L, dimnames = dimnames(native))
    known["v3", "c12"] <- FALSE
    confident <- known
    confident["v1", "c1"] <- FALSE
    list(
        inputs = list(
            target_vars = variants,
            variant_matrices = list(REF = ref, ALT = alt, GT = native),
            region_matrix = region,
            use_cna = TRUE
        ),
        native = native,
        known = known,
        confident = confident
    )
}

# A fake COMPASS: keeps what it receives, answers with `answer(cells)` (variants x cells)
# and flags `doublets`
fake_runner <- function(answer, doublets = character(0)) {
    seen <- new.env()
    runner <- function(inputs, seed, chains, chain_length, patient_sex) {
        seen$inputs <- inputs
        seen$seed <- seed
        cells <- colnames(inputs$variant_matrices$REF)
        genotype <- answer(cells)
        genotype[, intersect(doublets, cells)] <- NA_integer_
        list(genotype = genotype, doublet = stats::setNames(cells %in% doublets, cells))
    }
    list(run = runner, seen = seen)
}
oracle <- function(fixture) function(cells) fixture$native[, cells, drop = FALSE]
all_wild_type <- function(fixture) {
    function(cells) {
        matrix(0L, nrow(fixture$native), length(cells), dimnames = list(rownames(fixture$native), cells))
    }
}
run_task <- function(fixture, runner, fraction, cells = colnames(fixture$native), mask_seed = 1L, bootstrap = NULL) {
    validation_masking_task(
        inputs = fixture$inputs,
        native = fixture$native,
        known = fixture$known,
        confident = fixture$confident,
        cells = cells,
        fraction = fraction,
        mask_seed = mask_seed,
        mcmc_seed = 42L,
        baselines = list(knn_k = 3L, knn_min_shared = 1L, profiles_min_share = 0.02),
        bootstrap = bootstrap,
        runner = runner$run
    )
}
# Entries that reached COMPASS without reads (every read of the fixture is non-zero)
hidden_of <- function(seen) {
    seen$inputs$variant_matrices$REF == 0L & seen$inputs$variant_matrices$ALT == 0L
}

test_that("a hidden genotype reaches COMPASS without its reads and its native call", {
    fixture <- masking_fixture()
    runner <- fake_runner(oracle(fixture))
    cells <- paste0("c", 1:10)
    result <- run_task(fixture, runner, fraction = 0.5, cells = cells)
    seen <- runner$seen$inputs
    expect_identical(colnames(seen$variant_matrices$REF), cells)
    expect_identical(colnames(seen$region_matrix), cells)
    hidden <- hidden_of(runner$seen)
    # Half of the 30 known genotypes of c1-c10 (all known)
    expect_identical(sum(hidden), 15L)
    expect_identical(result$summary$n_hidden, 15L)
    expect_true(all(is.na(seen$variant_matrices$GT[hidden])))
    expect_identical(seen$variant_matrices$GT[!hidden], fixture$native[, cells][!hidden])
    expect_identical(seen$variant_matrices$REF[!hidden], fixture$inputs$variant_matrices$REF[, cells][!hidden])
    expect_identical(seen$variant_matrices$ALT[!hidden], fixture$inputs$variant_matrices$ALT[, cells][!hidden])
    expect_identical(runner$seen$seed, 42L)
    expect_equal(result$summary$missing_share_after, 0.5)
})

test_that("only the hidden genotypes with a confident call are judged, against that call", {
    fixture <- masking_fixture()
    runner <- fake_runner(oracle(fixture))
    result <- run_task(fixture, runner, fraction = 0.5)
    hidden <- hidden_of(runner$seen)
    expected <- which(hidden & fixture$confident, arr.ind = TRUE)
    expect_setequal(
        paste(result$calls$cell, result$calls$variant),
        paste(colnames(fixture$native)[expected[, 2L]], rownames(fixture$native)[expected[, 1L]])
    )
    expect_true(all(result$calls$kind == "hidden"))
    expect_identical(result$calls$truth, fixture$native[cbind(result$calls$variant, result$calls$cell)])
    expect_identical(result$metrics$balanced_accuracy[result$metrics$method == "COMPASS"], 1)
})

test_that("the metrics of a COMPASS that calls every genotype wild type are the hand-computed ones", {
    fixture <- masking_fixture()
    # Everything known is hidden: the 34 confident calls are judged
    result <- run_task(fixture, fake_runner(all_wild_type(fixture)), fraction = 1)
    compass <- result$metrics[result$metrics$method == "COMPASS", ]
    expect_identical(compass$n_judged, 34L)
    expect_identical(c(compass$n_wt, compass$n_het, compass$n_hom), c(19L, 12L, 3L))
    expect_equal(compass$accuracy, 19 / 34)
    expect_equal(compass$balanced_accuracy, 1 / 3)
    expect_identical(c(compass$recall_wt, compass$recall_het, compass$recall_hom), c(1, 0, 0))
    expect_equal(compass$balanced_accuracy_wt_het, 0.5)
    # F1 of WT: 19 right, 15 mutants called WT, no WT missed: 2 x 19 / (2 x 19 + 15)
    expect_equal(c(compass$f1_wt, compass$f1_het, compass$f1_hom), c(38 / 53, 0, 0))
    expect_equal(compass$f1_wt_het, 19 / 53)
    expect_identical(c(compass$false_mutant, compass$missed_mutant, compass$zygosity), c(0L, 15L, 0L))
    # Nothing is left for the baselines: they decline every call
    expect_true(all(result$metrics$n[result$metrics$method != "COMPASS"] == 0L))
    expect_true(all(result$paired$n_common == 0L))
})

test_that("the baselines do not see the hidden calls", {
    fixture <- masking_fixture()
    runner <- fake_runner(oracle(fixture))
    first <- run_task(fixture, runner, fraction = 0.5)
    hidden <- hidden_of(runner$seen)
    # Other values at the hidden entries: the baselines must not change
    changed <- fixture
    changed$native[hidden] <- 2L - changed$native[hidden]
    changed$inputs$variant_matrices$GT <- changed$native
    second <- run_task(changed, fake_runner(oracle(changed)), fraction = 0.5)
    expect_identical(second$calls[, c("cell", "variant")], first$calls[, c("cell", "variant")])
    for (baseline in c("B0", "B2", "B3")) {
        expect_identical(second$calls[[baseline]], first$calls[[baseline]], info = baseline)
    }
    expect_false(identical(second$calls$truth, first$calls$truth))
})

test_that("a cell that COMPASS flags as a doublet has no prediction", {
    fixture <- masking_fixture()
    result <- run_task(fixture, fake_runner(oracle(fixture), doublets = "c5"), fraction = 1)
    compass <- result$metrics[result$metrics$method == "COMPASS", ]
    # c5 has three confident calls
    expect_identical(compass$n, 31L)
    expect_equal(compass$coverage, 31 / 34)
    expect_identical(compass$balanced_accuracy, 1)
    expect_identical(result$summary$n_doublets, 1L)
    expect_true(all(is.na(result$calls$COMPASS[result$calls$cell == "c5"])))
})

test_that("without hiding, COMPASS is judged on the confident calls it saw", {
    fixture <- masking_fixture()
    runner <- fake_runner(oracle(fixture))
    result <- run_task(fixture, runner, fraction = 0)
    expect_identical(sum(hidden_of(runner$seen)), 0L)
    expect_identical(nrow(result$calls), 34L)
    expect_true(all(result$calls$kind == "observed"))
    expect_identical(result$metrics$method, "COMPASS")
    expect_null(result$paired)
})

test_that("the mask depends on its seed only", {
    fixture <- masking_fixture()
    masks <- lapply(c(1L, 1L, 2L), function(seed) {
        runner <- fake_runner(oracle(fixture))
        run_task(fixture, runner, fraction = 0.5, mask_seed = seed)
        hidden_of(runner$seen)
    })
    expect_identical(masks[[1L]], masks[[2L]])
    expect_false(identical(masks[[1L]], masks[[3L]]))
})

test_that("the bootstrap gives the balanced accuracy of COMPASS and its differences with the baselines", {
    fixture <- masking_fixture()
    result <- run_task(
        fixture,
        fake_runner(oracle(fixture)),
        fraction = 0.5,
        bootstrap = list(replicates = 50L, seed = 4001L)
    )
    expect_identical(
        result$intervals$statistic,
        c("COMPASS", "COMPASS_minus_B0", "COMPASS_minus_B2", "COMPASS_minus_B3")
    )
    expect_identical(result$intervals$estimate[1L], result$metrics$balanced_accuracy[1L])
    expect_identical(
        result$intervals$estimate[-1L],
        result$paired$difference[match(c("B0", "B2", "B3"), result$paired$baseline)]
    )
    expect_true(all(result$intervals$lower <= result$intervals$upper, na.rm = TRUE))
})

test_that("the baselines can be left out", {
    fixture <- masking_fixture()
    result <- validation_masking_task(
        inputs = fixture$inputs, native = fixture$native, known = fixture$known,
        confident = fixture$confident, cells = colnames(fixture$native), fraction = 0.5,
        mask_seed = 1L, mcmc_seed = 42L, runner = fake_runner(oracle(fixture))$run,
        with_baselines = FALSE
    )
    expect_identical(result$metrics$method, "COMPASS")
    expect_null(result$paired)
    expect_identical(setdiff(names(result$calls), c("cell", "variant", "kind", "truth")), "COMPASS")
})
