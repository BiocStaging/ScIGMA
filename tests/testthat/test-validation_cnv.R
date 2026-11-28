# Copy number of the clones in the validation (R/fct_validation.R). Fixture without noise:
# 8 amplicons (amp1-amp4 gene G1, amp5-amp6 G2, amp7-amp8 G3), 3 clones of 6 cells each.
# REF has 2 copies everywhere; A has twice the reads on amp1-amp2 (4 copies); B half the
# reads on amp7-amp8 (1 copy). The median ratio of each cell to REF is 1, so the profile is
# exactly: A amp1-amp2 4, B amp7-amp8 1, 2 elsewhere; by gene (median of the amplicons) A G1
# median(4, 4, 2, 2) = 3, B G3 1.

cnv_fixture <- function() {
    amplicons <- paste0("amp", 1:8)
    efficiency <- c(100, 80, 120, 90, 110, 70, 100, 60)
    ratio <- cbind(
        REF = rep(1, 8),
        A = c(2, 2, 1, 1, 1, 1, 1, 1),
        B = c(1, 1, 1, 1, 1, 1, 0.5, 0.5)
    )
    depth <- c(0.5, 0.8, 1, 1.2, 1.5, 2)
    cells <- unlist(lapply(c("r", "a", "b"), function(prefix) paste0(prefix, 1:6)))
    clone_of <- rep(c("REF", "A", "B"), each = 6L)
    counts <- sapply(seq_along(cells), function(j) {
        efficiency * ratio[, clone_of[j]] * depth[(j - 1L) %% 6L + 1L]
    })
    dimnames(counts) <- list(amplicons, cells)
    list(
        counts = counts,
        clones = stats::setNames(clone_of, cells),
        genes = stats::setNames(rep(c("G1", "G2", "G3"), c(4L, 2L, 2L)), amplicons)
    )
}

test_that("the profile of the clones is the hand-computed one", {
    f <- cnv_fixture()
    profile <- validation_cnv_profile(f$counts, f$clones, "REF", f$genes)
    expect_equal(unname(profile$amplicon[, "A"]), c(4, 4, 2, 2, 2, 2, 2, 2))
    expect_equal(unname(profile$amplicon[, "B"]), c(2, 2, 2, 2, 2, 2, 1, 1))
    expect_equal(unname(profile$amplicon[, "REF"]), rep(2, 8))
    expect_equal(profile$gene["G1", "A"], 3)
    expect_equal(profile$gene["G3", "B"], 1)
    expect_equal(profile$gene["G2", c("A", "B")], c(A = 2, B = 2))
})

test_that("hiding counts sets the drawn counts to missing, the same for the same seed", {
    f <- cnv_fixture()
    masked <- validation_cnv_mask(f$counts, f$clones, 0.25, "entries", seed = 1L)
    expect_identical(sum(masked$hidden), 36L) # a quarter of 144 counts
    expect_true(all(is.na(masked$counts[masked$hidden])))
    expect_identical(masked$counts[!masked$hidden], f$counts[!masked$hidden])
    expect_identical(validation_cnv_mask(f$counts, f$clones, 0.25, "entries", seed = 1L)$hidden, masked$hidden)
    expect_false(identical(validation_cnv_mask(f$counts, f$clones, 0.25, "entries", seed = 2L)$hidden, masked$hidden))
    # Nothing hidden: the profile of the full data
    none <- validation_cnv_mask(f$counts, f$clones, 0, "entries", seed = 1L)
    expect_equal(
        validation_cnv_profile(none$counts, none$clones, "REF")$amplicon,
        validation_cnv_profile(f$counts, f$clones, "REF")$amplicon
    )
})

test_that("removing cells takes the same share of each clone and keeps one cell per clone", {
    f <- cnv_fixture()
    half <- validation_cnv_mask(f$counts, f$clones, 0.5, "cells", seed = 1L)
    expect_identical(as.vector(table(half$clones)[c("A", "B", "REF")]), c(3L, 3L, 3L))
    expect_identical(sort(c(colnames(half$counts), half$dropped)), sort(colnames(f$counts)))
    all_gone <- validation_cnv_mask(f$counts, f$clones, 1, "cells", seed = 1L)
    expect_identical(as.vector(table(all_gone$clones)[c("A", "B", "REF")]), c(1L, 1L, 1L))
    # Without noise, any cell of a clone gives its profile
    expect_equal(
        validation_cnv_profile(half$counts, half$clones, "REF")$amplicon,
        validation_cnv_profile(f$counts, f$clones, "REF")$amplicon
    )
})

test_that("the states and the agreement of two profiles are the hand-computed ones", {
    expect_identical(validation_cnv_states(c(1.2, 2, 3, NA)), c(0L, 1L, 2L, NA))
    truth <- matrix(c(2, 4, 2, 1), 2, 2, dimnames = list(c("G1", "G2"), c("A", "B")))
    same <- validation_cnv_agreement(truth, truth)
    expect_identical(c(same$n, same$mae, same$state_agreement, same$state_kappa), c(4, 0, 1, 1))
    observed <- truth
    observed["G1", "B"] <- 2.6 # neutral -> gain
    moved <- validation_cnv_agreement(observed, truth)
    expect_equal(moved$mae, 0.6 / 4)
    expect_equal(moved$max_error, 0.6)
    expect_equal(moved$state_agreement, 3 / 4)
    # Only the rows and columns of both are compared
    expect_identical(validation_cnv_agreement(observed[, "A", drop = FALSE], truth)$n, 2L)
})

test_that("the copy ratio of a gene is the overlap-weighted mean of its segments", {
    segments <- data.frame(
        ProfileID = c("P1", "P1", "P2"),
        Chromosome = c("1", "1", "1"),
        Start = c(1, 101, 1),
        End = c(100, 200, 200),
        SegmentMean = c(1, 3, 0.5)
    )
    genes <- data.frame(symbol = c("G1", "G2"), chrom = c("1", "2"), start = c(51, 1), end = c(170, 10))
    ratio <- validation_segment_gene_ratio(segments, genes, c(lineA = "P1", lineB = "P2"))
    # 50 bases at ratio 1 and 70 at ratio 3 (an unweighted mean would give 2)
    expect_equal(ratio["G1", "lineA"], (50 * 1 + 70 * 3) / 120)
    expect_equal(ratio["G1", "lineB"], 0.5)
    expect_true(all(is.na(ratio["G2", ])))
})

test_that("the expected copy numbers follow the scaling of the CNV tab", {
    f <- cnv_fixture()
    ratio <- cbind(REF = c(G1 = 1, G2 = 1, G3 = 1), A = c(2, 1, 1), B = c(1, 1, 0.5))
    expected <- validation_cnv_expected(ratio, "REF", f$genes)
    # A: amplicon ratios (2, 2, 2, 2, 1, 1, 1, 1), median 1.5: G1 2 * 2 / 1.5, G2 2 * 1 / 1.5
    expect_equal(expected["G1", "A"], 8 / 3)
    expect_equal(expected["G2", "A"], 4 / 3)
    expect_equal(unname(expected[, "REF"]), c(2, 2, 2))
    # Copy ratios are relative to the ploidy of each line: a factor on a line changes nothing
    scaled <- ratio
    scaled[, "A"] <- 3 * scaled[, "A"]
    scaled[, "REF"] <- 0.7 * scaled[, "REF"]
    expect_equal(validation_cnv_expected(scaled, "REF", f$genes), expected)
})

test_that("the centred ratios between two lines do not depend on the reference", {
    f <- cnv_fixture()
    ratio <- cbind(REF = c(G1 = 1, G2 = 1, G3 = 1.5), A = c(2, 1, 1), B = c(1, 1.5, 0.5))
    with_ref <- validation_cnv_expected(ratio, "REF", f$genes)
    # Another reference with its own changes: A/B is the same up to a factor
    other <- ratio
    other[, "REF"] <- c(0.5, 2, 1)
    with_other <- validation_cnv_expected(other, "REF", f$genes)
    first <- validation_cnv_pair_ratios(with_ref, list(c("A", "B")))
    second <- validation_cnv_pair_ratios(with_other, list(c("A", "B")))
    expect_equal(first$log2_ratio, second$log2_ratio)
    expect_identical(first$pair, rep("A/B", 3))
    expect_equal(stats::median(first$log2_ratio), 0)
})
