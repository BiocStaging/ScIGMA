# Patient data in the validation (R/fct_validation.R): sex from chrX, pseudobulk allele
# frequency, allele frequency reconstructed from clones. Synthetic fixtures with
# hand-computed answers.

sex_fixture <- function(x_heterozygous, artefacts = 0) {
    # 6 chrX variants outside the PARs, 1 in PAR1, 4 autosomal; 30 cells
    chrom <- c(rep("chrX", 7), rep("chr1", 4))
    pos <- c(5e6, 6e6, 7e6, 8e6, 9e6, 1e7, 1e6, 1e6, 2e6, 3e6, 4e6)
    gt <- matrix(0L, length(chrom), 30)
    af <- matrix(0, length(chrom), 30)
    gt[7, ] <- 1L # PAR1: heterozygous in a male too
    gt[8:9, ] <- 1L # two autosomal heterozygous SNPs
    gt[seq_len(x_heterozygous), ] <- 1L
    af[gt == 1L] <- 50
    # Artefacts: chrX variants called heterozygous at a low allele frequency
    if (artefacts > 0) {
        rows <- 6 - seq_len(artefacts) + 1
        gt[rows, ] <- 1L
        af[rows, ] <- 15
    }
    gq <- matrix(99, nrow(gt), ncol(gt))
    list(gt = gt, gq = gq, af = af, chrom = chrom, pos = pos)
}
infer <- function(f, ...) validation_infer_sex(f$gt, f$gq, f$af, f$chrom, f$pos, ...)

test_that("the sex comes from the germline heterozygous variants of chrX outside the PARs", {
    male <- infer(sex_fixture(0))
    expect_identical(male$verdict, "male")
    expect_identical(male$table$variants_counted, c(6L, 4L))
    expect_identical(male$table$germline_heterozygous, c(0L, 2L))
    # One or two heterozygous chrX variants can be artefacts: no verdict; three make a female
    expect_identical(infer(sex_fixture(1))$verdict, "undetermined")
    expect_identical(infer(sex_fixture(2))$verdict, "undetermined")
    expect_identical(infer(sex_fixture(3))$verdict, "female")
    expect_identical(infer(sex_fixture(1), min_x_heterozygous = 1)$verdict, "female")
    # Low-frequency artefacts on chrX do not make a male female
    artefacts <- infer(sex_fixture(0, artefacts = 3))
    expect_identical(artefacts$verdict, "male")
    expect_identical(artefacts$table$germline_heterozygous, c(0L, 2L))
    # Calls of low quality do not count; without autosomal heterozygous variants nothing is said
    low <- sex_fixture(2)
    low$gq[] <- 10
    expect_identical(infer(low)$verdict, "undetermined")
    expect_identical(nrow(infer(sex_fixture(2))$variants), 4L)
})

test_that("the pseudobulk allele frequency pools the reads of the cells", {
    af <- rbind(v1 = c(50, 0, 100, NA), v2 = c(10, 20, 0, 0))
    dp <- rbind(v1 = c(20, 10, 30, NA), v2 = c(100, 50, 10, 0))
    ngt <- rbind(v1 = c(1L, 0L, 2L, 3L), v2 = c(0L, 1L, 0L, 3L))
    result <- validation_pseudobulk_vaf(af, dp, ngt)
    # v1: alt reads 10 + 0 + 30 over 60; genotyped 3 (1 HET, 1 HOM): expected (1 + 2) / 6
    expect_equal(result$pseudobulk_vaf[1], 40 / 60)
    expect_identical(c(result$n_genotyped[1], result$n_het[1], result$n_hom[1]), c(3L, 1L, 1L))
    expect_equal(result$genotype_vaf[1], 3 / 6)
    expect_equal(result$mutated_share[1], 2 / 3)
    # v2: alt reads 10 + 10 + 0 over 160
    expect_equal(result$pseudobulk_vaf[2], 20 / 160)
    expect_equal(result$genotype_vaf[2], 1 / 6)
})

test_that("the allele frequency of clones is the share-weighted genotype / 2", {
    clones <- stats::setNames(c(rep("A", 6), rep("B", 3), "C", NA), paste0("c", 1:11))
    genotypes <- rbind(v1 = c(A = 1L, B = 1L, C = 0L), v2 = c(A = 0L, B = 2L, C = 1L))
    vaf <- validation_clone_vaf(clones, genotypes)
    # shares 0.6, 0.3, 0.1: v1 (0.6 + 0.3) / 2, v2 (0.3 * 2 + 0.1) / 2
    expect_equal(vaf[["v1"]], 0.45)
    expect_equal(vaf[["v2"]], 0.35)
})
