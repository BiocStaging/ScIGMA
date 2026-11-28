# The pieces of the experiments of the validation: what COMPASS writes, the
# degradation of the reads, the synthetic doublets and the baselines.

# Files as COMPASS writes them: three nodes, two variants (named by gene, twice the same
# name), four cells of which the last one is a doublet.
#   Node 0 = (0, 0), Node 1 = (1, 0), Node 2 = (2, 2)
write_compass_files <- function() {
    prefix <- file.path(withr::local_tempdir(.local_envir = parent.frame()), "run")
    utils::write.table(
        data.frame(node = paste("Node", 0:2), TP53 = c(0L, 1L, 2L), TP53 = c(0L, 0L, 2L), check.names = FALSE),
        paste0(prefix, "_nodes_genotypes.tsv"),
        sep = "\t", quote = FALSE, row.names = FALSE
    )
    utils::write.table(
        data.frame(cell = paste0("c", 1:4), node = c(1, 2, 0, 1), doublet = c("no", "no", "no", "yes")),
        paste0(prefix, "_cellAssignments.tsv"),
        sep = "\t", quote = FALSE, row.names = FALSE
    )
    utils::write.table(
        data.frame(
            cell = paste0("c", 1:4),
            "Node 0" = c(0.2, 0, 0.9, 0.3),
            "Node 1" = c(0.7, 0, 0.1, 0.3),
            "Node 2" = c(0.1, 1, 0, 0.4),
            check.names = FALSE
        ),
        paste0(prefix, "_cellAssignmentProbs.tsv"),
        sep = "\t", quote = FALSE, row.names = FALSE
    )
    prefix
}

test_that("the genotype of a cell is the one of its node, and its probability the sum over the nodes", {
    posteriors <- validation_compass_posteriors(write_compass_files(), c("chr1:1:A/G", "chr1:2:C/T"))
    # c1 is in Node 1 (1, 0), c2 in Node 2 (2, 2), c3 in Node 0 (0, 0); the doublet c4 has none
    expect_identical(
        posteriors$genotype,
        matrix(
            c(1L, 0L, 2L, 2L, 0L, 0L, NA, NA),
            nrow = 2,
            dimnames = list(c("chr1:1:A/G", "chr1:2:C/T"), paste0("c", 1:4))
        )
    )
    expect_identical(unname(posteriors$doublet), c(FALSE, FALSE, FALSE, TRUE))
    expect_identical(unname(posteriors$node), c("Node 1", "Node 2", "Node 0", "Node 1"))
    # c1: variant 1 is 0 with Node 0 (0.2), 1 with Node 1 (0.7), 2 with Node 2 (0.1); variant 2 is 0 with
    # Nodes 0 and 1 (0.9) and 2 with Node 2 (0.1)
    expect_equal(unname(posteriors$probability["chr1:1:A/G", "c1", ]), c(0.2, 0.7, 0.1))
    expect_equal(unname(posteriors$probability["chr1:2:C/T", "c1", ]), c(0.9, 0, 0.1))
    expect_equal(unname(posteriors$probability["chr1:1:A/G", "c3", ]), c(0.9, 0.1, 0))
    # Probabilities add up to 1 for every call; those of a file that does not are normalised
    expect_equal(apply(posteriors$probability, c(1, 2), sum), matrix(1, 2, 4, dimnames = dimnames(posteriors$probability)[1:2]))
})

# 12 entries: genotypes with a HET in the first six; reads are ref 10 / alt 10 at HET, ref 20 / alt 0 else
mask_fixture <- function() {
    genotype <- matrix(c(rep(1L, 6), rep(0L, 6)), nrow = 3, dimnames = list(paste0("v", 1:3), paste0("c", 1:4)))
    alt <- ifelse(genotype == 1L, 10L, 0L)
    ref <- ifelse(genotype == 1L, 10L, 20L)
    storage.mode(alt) <- storage.mode(ref) <- "integer"
    list(ref = ref, alt = alt, genotype = genotype, eligible = matrix(TRUE, 3, 4, dimnames = dimnames(genotype)))
}

test_that("a fraction of the eligible entries is degraded, only those, with the seed given", {
    f <- mask_fixture()
    f$eligible[1, ] <- FALSE # four entries are not eligible
    masked <- validation_mask_reads(f$ref, f$alt, f$eligible, 0.5, "missing", seed = 11L)
    expect_identical(sum(masked$masked), 4L) # half of 8
    expect_false(any(masked$masked[1, ])) # never an entry that is not eligible
    expect_true(all(masked$ref[masked$masked] == 0L) && all(masked$alt[masked$masked] == 0L))
    expect_identical(masked$ref[!masked$masked], f$ref[!masked$masked]) # the others are untouched
    expect_identical(masked$alt[!masked$masked], f$alt[!masked$masked])
    expect_identical(dimnames(masked$masked), dimnames(f$ref))

    again <- validation_mask_reads(f$ref, f$alt, f$eligible, 0.5, "missing", seed = 11L)
    expect_identical(again, masked)
    other <- validation_mask_reads(f$ref, f$alt, f$eligible, 0.5, "missing", seed = 12L)
    expect_false(identical(other$masked, masked$masked))
    expect_identical(sum(validation_mask_reads(f$ref, f$alt, f$eligible, 0, "missing", seed = 1L)$masked), 0L)
    expect_identical(sum(validation_mask_reads(f$ref, f$alt, f$eligible, 1, "missing", seed = 1L)$masked), 8L)
    expect_error(validation_mask_reads(f$ref, f$alt, f$eligible, 0.5, "missing", seed = NULL), "seed")
    expect_error(validation_mask_reads(f$ref, f$alt, f$eligible, 1.5, "missing", seed = 1L), "between 0 and 1")

    # The RNG of the session is left alone
    set.seed(9)
    before <- .Random.seed
    validation_mask_reads(f$ref, f$alt, f$eligible, 0.5, "thin", seed = 3L)
    expect_identical(.Random.seed, before)
})

test_that("thinning keeps a share of the reads and the loss of an allele concerns heterozygous entries", {
    f <- mask_fixture()
    thinned <- validation_mask_reads(f$ref, f$alt, f$eligible, 1, "thin", thin = 0.5, seed = 5L)
    expect_true(all(thinned$ref <= f$ref) && all(thinned$alt <= f$alt))
    expect_identical(sum(thinned$masked), 12L)
    expect_gt(sum(thinned$ref), 0)
    expect_lt(sum(thinned$ref), sum(f$ref))
    # no read is created where there was none
    expect_true(all(thinned$alt[f$alt == 0L] == 0L))
    # thinning at 1 keeps everything, at 0 keeps nothing
    expect_identical(validation_mask_reads(f$ref, f$alt, f$eligible, 1, "thin", thin = 1, seed = 5L)$ref, f$ref)
    expect_true(all(validation_mask_reads(f$ref, f$alt, f$eligible, 1, "thin", thin = 0, seed = 5L)$alt == 0L))

    lost <- validation_mask_reads(f$ref, f$alt, f$eligible, 0.5, "allele_loss", genotype = f$genotype, seed = 5L)
    expect_identical(sum(lost$masked), 3L) # half of the six heterozygous entries
    expect_true(all(f$genotype[lost$masked] == 1L))
    # exactly one allele is lost at a degraded entry
    expect_true(all((lost$ref[lost$masked] == 0L) != (lost$alt[lost$masked] == 0L)))
    expect_error(validation_mask_reads(f$ref, f$alt, f$eligible, 0.5, "allele_loss", seed = 5L), "genotype")
})

test_that("a synthetic doublet adds the reads of two cells of different lines", {
    ref <- matrix(c(1L, 2L, 3L, 4L, 5L, 6L, 7L, 8L), nrow = 2, dimnames = list(c("v1", "v2"), paste0("c", 1:4)))
    alt <- ref * 10L
    region <- matrix(c(100L, 200L, 300L, 400L), nrow = 1, dimnames = list("r1", paste0("c", 1:4)))
    line_of <- c(c1 = "A", c2 = "A", c3 = "B", c4 = NA)
    doublets <- validation_synthetic_doublets(ref, alt, region, line_of, fraction = 1, seed = 4L)
    expect_identical(ncol(doublets$ref), 8L) # four cells and four doublets
    expect_identical(colnames(doublets$ref)[5:8], paste0("doublet_", 1:4))
    expect_identical(doublets$is_doublet, c(rep(FALSE, 4), rep(TRUE, 4)))
    expect_identical(doublets$ref[, 1:4], ref) # the cells are as they were
    pairs <- doublets$pairs
    expect_true(all(pairs$line_a != pairs$line_b)) # two lines
    expect_false(any(c(pairs$cell_a, pairs$cell_b) == "c4")) # a cell without line is not used
    for (i in seq_len(nrow(pairs))) {
        expect_identical(
            unname(doublets$ref[, pairs$doublet[i]]),
            unname(ref[, pairs$cell_a[i]] + ref[, pairs$cell_b[i]])
        )
        expect_identical(
            unname(doublets$alt[, pairs$doublet[i]]),
            unname(alt[, pairs$cell_a[i]] + alt[, pairs$cell_b[i]])
        )
        expect_identical(
            unname(doublets$region[, pairs$doublet[i]]),
            unname(region[, pairs$cell_a[i]] + region[, pairs$cell_b[i]])
        )
    }
    expect_identical(validation_synthetic_doublets(ref, alt, region, line_of, 1, seed = 4L), doublets)
    expect_identical(ncol(validation_synthetic_doublets(ref, alt, region, line_of, 0.5, seed = 4L)$ref), 6L)
    expect_error(validation_synthetic_doublets(ref, alt, region, line_of, 1, seed = NULL), "seed")
})

# Native genotypes: v1 0 0 1 1, v2 0 0 1 1 (so two profiles), cell c5 misses v2, cell c6 misses both
baseline_fixture <- function() {
    cells <- paste0("c", 1:6)
    gt <- rbind(v1 = c(0, 0, 1, 1, 1, 0), v2 = c(0, 0, 1, 1, 1, 0), v3 = c(0, 0, 2, 2, 0, 0))
    dimnames(gt) <- list(rownames(gt), cells)
    usable <- matrix(TRUE, 3, 6, dimnames = dimnames(gt))
    usable["v2", "c5"] <- FALSE
    usable[, "c6"] <- c(FALSE, FALSE, TRUE)
    list(gt = gt, usable = usable)
}

test_that("B0 is the most frequent usable genotype and B1 keeps the usable native calls", {
    f <- baseline_fixture()
    # v1: 0 0 1 1 1 with c6 unusable -> three 1 and two 0 -> 1; v2: 0 0 1 1 (c5 and c6 unusable) -> tie -> 0
    # v3: 0 0 2 2 0 0 -> 0
    expect_identical(validation_baseline_mode(f$gt, f$usable), c(v1 = 1L, v2 = 0L, v3 = 0L))
    expect_identical(validation_baseline_mode(matrix(c(1, 2), nrow = 1, dimnames = list("v", c("a", "b"))), matrix(FALSE, 1, 2)), c(v = NA_integer_))
    b1 <- validation_baseline_native(f$gt, f$usable)
    expect_identical(b1["v2", "c5"], 0L) # unusable: the mode
    expect_identical(b1["v1", "c6"], 1L) # unusable: the mode, whatever the call
    expect_identical(b1["v1", "c3"], 1L) # usable: the call
    expect_identical(b1["v3", "c5"], 0L)
    expect_identical(storage.mode(b1), "integer")
    expect_identical(dimnames(b1), dimnames(f$gt))
})

test_that("B2 votes among the nearest cells that have a call", {
    f <- baseline_fixture()
    # c5 misses v2: its nearest cells share v1 and v3 with it. c3 and c4 (1 0 vs 1 0... ) are compared on v1, v3:
    # c5 is (1, ., 0): distance to c3 (1, 2) = 1/2 over v1 and v3, to c1 (0, 0) = 1/2, to c2 = 1/2, to c4 = 1/2;
    # with k = 1 the first of the ties in the order of the cells (c1) decides: v2 of c1 is 0
    knn1 <- validation_baseline_knn(f$gt, f$usable, k = 1L, min_shared = 2L)
    expect_identical(knn1["v2", "c5"], 0L)
    # With all the cells, the four neighbours of c5 are c1, c2, c3, c4 (v2 = 0, 0, 1, 1): a tie, the smallest wins
    knn4 <- validation_baseline_knn(f$gt, f$usable, k = 4L, min_shared = 2L)
    expect_identical(knn4["v2", "c5"], 0L)
    # c3 is closest to c4 (identical on v1, v2, v3): their genotype is copied with k = 1
    expect_identical(validation_baseline_knn(f$gt, f$usable, k = 1L)["v1", "c3"], 1L)
    expect_identical(validation_baseline_knn(f$gt, f$usable, k = 1L)["v3", "c3"], 2L)
    # A cell is not its own neighbour: an unusable call is not copied from itself
    expect_identical(validation_baseline_knn(f$gt, f$usable, k = 1L)["v2", "c5"], 0L)
    # Cells that share fewer than min_shared variants are not neighbours: c6 shares only v3 with the others
    isolated <- validation_baseline_knn(f$gt, f$usable, k = 3L, min_shared = 2L)
    expect_true(all(is.na(isolated[, "c6"])))
    expect_identical(dimnames(isolated), dimnames(f$gt))
})

test_that("B3 gives each cell the nearest profile of the complete cells", {
    f <- baseline_fixture()
    # complete cells: c1 c2 (0 0 0), c3 c4 (1 1 2) and nothing else (c5 misses v2, c6 misses v1 and v2)
    profiles <- validation_baseline_profiles(f$gt, f$usable, min_share = 0.2)
    expect_identical(unname(profiles[, "c1"]), c(0L, 0L, 0L))
    expect_identical(unname(profiles[, "c3"]), c(1L, 1L, 2L))
    # c5 is (1, ., 0): profile (1, 1, 2) differs at v3 only, profile (0, 0, 0) at v1: a tie, the first profile
    # (the one shared by the most cells, then the first) is (0, 0, 0)
    expect_identical(unname(profiles[, "c5"]), c(0L, 0L, 0L))
    # c6 knows only v3 = 0: the profile (0, 0, 0) is the nearest
    expect_identical(unname(profiles[, "c6"]), c(0L, 0L, 0L))
    # A tie goes to the profile shared by the most cells: here (1, 1, 2) has two cells and (0, 0, 0) one;
    # c4 is (1, 0, .): both profiles differ from it at one variant
    gt <- cbind(c1 = c(0, 0, 0), c2 = c(1, 1, 2), c3 = c(1, 1, 2), c4 = c(1, 0, 0))
    rownames(gt) <- c("v1", "v2", "v3")
    use <- matrix(TRUE, 3, 4, dimnames = dimnames(gt))
    use["v3", "c4"] <- FALSE
    expect_identical(unname(validation_baseline_profiles(gt, use, min_share = 0.2)[, "c4"]), c(1L, 1L, 2L))
    # A threshold that no profile reaches, or no complete cell: no prediction
    expect_true(all(is.na(validation_baseline_profiles(f$gt, f$usable, min_share = 0.9))))
    none <- f$usable
    none[1, ] <- FALSE
    expect_true(all(is.na(validation_baseline_profiles(f$gt, none, min_share = 0.02))))
})

test_that("the table of the calls keeps the calls that have a reference and a prediction", {
    cells <- c("c1", "c2")
    variants <- c("v1", "v2")
    mk <- function(x) matrix(x, nrow = 2, dimnames = list(variants, cells))
    table <- validation_call_table(
        truth = mk(c(0L, 1L, NA, 2L)),
        predicted = mk(c(0L, 2L, 1L, NA)),
        native = mk(c(0L, 1L, 1L, 2L)),
        usable = mk(c(TRUE, FALSE, TRUE, TRUE)),
        line_of = c(c1 = "A", c2 = "B")
    )
    # (c1, v1) and (c1, v2) have both; (c2, v1) has no truth; (c2, v2) no prediction
    expect_identical(table$cell, c("c1", "c1"))
    expect_identical(table$variant, c("v1", "v2"))
    expect_identical(table$line, c("A", "A"))
    expect_identical(table$truth, c(0L, 1L))
    expect_identical(table$predicted, c(0L, 2L))
    expect_identical(table$native, c(0L, 1L))
    expect_identical(table$usable, c(TRUE, FALSE))
})
