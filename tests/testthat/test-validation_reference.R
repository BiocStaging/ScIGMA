# The reference genotypes of the validation: lines, core cells, usable calls and the
# consensus of a line, which never contains the call that it judges.

test_that("the line of a cell comes from its gate, and a cell in two gates has none", {
    gates <- list(Raji = c("a", "b", "x"), KG1 = c("c", "x"), Gate_1 = c("a", "b", "c", "d"))
    line_of <- validation_line_labels(gates, c("a", "b", "c", "d", "x", "z"), lines = c("Raji", "KG1"))
    expect_identical(
        line_of,
        c(a = "Raji", b = "Raji", c = "KG1", d = NA, x = NA, z = NA)
    )
})

test_that("the core cells are those whose gate is the line of their protein cluster", {
    line_of <- c(c1 = "Raji", c2 = "Raji", c3 = "Raji", c4 = "KG1", c5 = "KG1", c6 = "KG1", c7 = NA)
    cluster_of <- c(c1 = 0, c2 = 0, c3 = 1, c4 = 1, c5 = 1, c6 = 0, c7 = 0)
    core <- validation_core_cells(line_of, cluster_of)
    # cluster 0: Raji 2, KG1 1 -> Raji; cluster 1: Raji 1, KG1 2 -> KG1
    expect_identical(core$cluster_line, c("0" = "Raji", "1" = "KG1"))
    expect_identical(core$cells, c("c1", "c2", "c4", "c5"))
})

test_that("a call is usable when it is a genotype, deep and good enough, and not masked", {
    gt <- matrix(c(0, 1, 2, 3, NA, 1, 0, 2), nrow = 2)
    dp <- matrix(c(10, 9, 50, 50, 50, 50, 10, 10), nrow = 2)
    gq <- matrix(c(30, 30, 29, 99, 99, 99, 30, 30), nrow = 2)
    mask <- matrix(c(0, 0, 0, 0, 0, 1, 0, NA), nrow = 2)
    # column 1: (0, depth 10, quality 30) usable; (1, depth 9) no. column 2: quality 29 no; genotype 3 no.
    # column 3: NA no; (1, mask 1) no. column 4: (0, mask 0) usable; (2, mask NA = not flagged) usable
    expect_identical(
        validation_usable_calls(gt, dp, gq, mask),
        matrix(c(TRUE, FALSE, FALSE, FALSE, FALSE, FALSE, TRUE, TRUE), nrow = 2)
    )
    # Without a mask the flagged call is usable; the thresholds are those given
    expect_true(validation_usable_calls(gt, dp, gq)[2, 3])
    expect_false(validation_usable_calls(gt, dp, gq, min_dp = 11)[1, 1])
})

test_that("a call whose allele frequency disagrees with its genotype is not usable", {
    gt <- matrix(c(0, 0, 0, 2, 2, 2, 1, 1, 1, 1), nrow = 1)
    vaf <- matrix(c(2, 5, 6, 96, 95, 94, 50, 30, 29, NA), nrow = 1)
    dp <- matrix(50, 1, 10)
    gq <- matrix(99, 1, 10)
    # wild type: 5 is allowed, 6 is not; homozygous: 95 is allowed, 94 is not; heterozygous: 30, not 29;
    # a missing frequency is not usable
    expect_identical(
        validation_usable_calls(gt, dp, gq, vaf = vaf),
        matrix(c(TRUE, TRUE, FALSE, TRUE, TRUE, FALSE, TRUE, TRUE, FALSE, FALSE), nrow = 1)
    )
    # The limits are the ones given
    expect_true(validation_usable_calls(gt, dp, gq, vaf = vaf, vaf_ref = 6)[1, 3])
    expect_true(validation_usable_calls(gt, dp, gq, vaf = vaf, vaf_hom = 94)[1, 6])
    expect_true(validation_usable_calls(gt, dp, gq, vaf = vaf, vaf_het = 29)[1, 9])
    # Without frequencies the three calls are usable
    expect_true(all(validation_usable_calls(gt, dp, gq)[1, 1:9]))
})

# Two lines of six cells, three variants.
#   v1: line A all 0, line B all 1.
#   v2: line A five 0 and one 1 (cell a6), line B all 0.
#   v3: line B has only four usable calls (b5, b6 unusable); line A all 2.
reference_fixture <- function() {
    cells <- c(paste0("a", 1:6), paste0("b", 1:6))
    gt <- rbind(
        v1 = c(rep(0, 6), rep(1, 6)),
        v2 = c(0, 0, 0, 0, 0, 1, rep(0, 6)),
        v3 = c(rep(2, 6), rep(2, 6))
    )
    dimnames(gt) <- list(rownames(gt), cells)
    usable <- matrix(TRUE, 3, 12, dimnames = dimnames(gt))
    usable["v3", c("b5", "b6")] <- FALSE
    list(gt = gt, usable = usable, line_of = stats::setNames(rep(c("A", "B"), each = 6), cells))
}

test_that("the consensus of a line is its most frequent genotype, where it is frequent and sure enough", {
    f <- reference_fixture()
    consensus <- validation_consensus(f$gt, f$usable, f$line_of, min_cells = 5, min_share = 0.8)
    expect_identical(colnames(consensus$genotype), c("A", "B"))
    # v2 in A: five of six (0.833) pass 0.8; v3 in B: four usable calls are fewer than 5
    expect_identical(consensus$genotype["v1", ], c(A = 0, B = 1))
    expect_identical(consensus$genotype["v2", ], c(A = 0, B = 0))
    expect_identical(consensus$genotype["v3", ], c(A = 2, B = NA))
    expect_equal(consensus$n["v3", ], c(A = 6, B = 4))
    expect_equal(consensus$share["v2", "A"], 5 / 6)
    # A share of 0.9 is not reached at v2 in A
    strict <- validation_consensus(f$gt, f$usable, f$line_of, min_cells = 5, min_share = 0.9)
    expect_identical(strict$genotype["v2", ], c(A = NA, B = 0))
    # The limits are included: a share of exactly 5/6 and exactly 6 calls are enough
    edge <- validation_consensus(f$gt, f$usable, f$line_of, min_cells = 6, min_share = 5 / 6)
    expect_identical(edge$genotype["v2", "A"], 0)
    expect_identical(edge$genotype["v3", "A"], 2)
    expect_true(is.na(validation_consensus(f$gt, f$usable, f$line_of, min_cells = 7, min_share = 0.5)$genotype["v3", "A"]))
})

test_that("the reference of a cell does not contain its own call (leave-one-out)", {
    f <- reference_fixture()
    reference <- validation_reference_loo(f$gt, f$usable, f$line_of, min_cells = 5, min_share = 0.9)
    expect_identical(dim(reference), dim(f$gt))
    # a6 is the only HET of v2 in A: the five others are all 0 (share 1), so the reference is 0
    expect_identical(reference["v2", "a6"], 0L)
    # a1 is a 0: the others are four 0 and one 1 (share 0.8 < 0.9), no reference
    expect_true(is.na(reference["v2", "a1"]))
    # v1: the others of the line agree
    expect_identical(unname(reference["v1", ]), c(rep(0L, 6), rep(1L, 6)))
    # v3: line B has 4 usable calls; leaving out a usable cell leaves 3 (< 5): no reference
    expect_true(all(is.na(reference["v3", paste0("b", 1:6)])))
    expect_identical(unname(reference["v3", paste0("a", 1:6)]), rep(2L, 6))

    # The call of a cell cannot change its own reference
    changed <- f$gt
    changed["v1", "a2"] <- 2
    expect_identical(
        validation_reference_loo(changed, f$usable, f$line_of, min_cells = 5, min_share = 0.9)["v1", "a2"],
        reference["v1", "a2"]
    )
    # An unusable call does not count in the line, and a cell without line has no reference
    line_of <- f$line_of
    line_of["b6"] <- NA
    expect_true(all(is.na(validation_reference_loo(f$gt, f$usable, line_of, 5, 0.9)[, "b6"])))
})

test_that("cross-fitting gives each cell the consensus of the other folds, reproducibly", {
    f <- reference_fixture()
    folds <- validation_reference_folds(f$gt, f$usable, f$line_of, folds = 3L, seed = 11L, min_cells = 3, min_share = 0.9)
    again <- validation_reference_folds(f$gt, f$usable, f$line_of, folds = 3L, seed = 11L, min_cells = 3, min_share = 0.9)
    expect_identical(folds, again)
    expect_identical(dim(folds), dim(f$gt))
    # v1 is clean: every cell gets the genotype of its line
    expect_identical(unname(folds["v1", ]), c(rep(0L, 6), rep(1L, 6)))
    # a6 (the HET) is judged by 4 cells of A in the other folds: all 0, never itself
    expect_identical(folds["v2", "a6"], 0L)
    # The seed is needed, and the session RNG is left alone
    expect_error(validation_reference_folds(f$gt, f$usable, f$line_of, seed = NULL), "seed")
    set.seed(5)
    before <- .Random.seed
    validation_reference_folds(f$gt, f$usable, f$line_of, folds = 3L, seed = 11L, min_cells = 3)
    expect_identical(.Random.seed, before)
})
