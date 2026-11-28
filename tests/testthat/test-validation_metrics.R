# The metrics of the validation, against answers worked out by hand.

# truth 0 0 0 0 1 1 1 2 2 2, prediction 0 0 0 1 1 1 0 2 2 1:
#            pred 0  1  2
#   truth 0       3  1  0     recall 3/4
#   truth 1       1  2  0     recall 2/3
#   truth 2       0  1  2     recall 2/3
metric_truth <- c(0, 0, 0, 0, 1, 1, 1, 2, 2, 2)
metric_pred <- c(0, 0, 0, 1, 1, 1, 0, 2, 2, 1)

test_that("the confusion matrix has the truth in rows and ignores missing calls", {
    expect_identical(
        validation_confusion(metric_truth, metric_pred),
        matrix(c(3L, 1L, 0L, 1L, 2L, 1L, 0L, 0L, 2L), nrow = 3, dimnames = list(truth = 0:2, pred = 0:2))
    )
    expect_identical(sum(validation_confusion(c(0, NA, 1), c(0, 1, NA))), 1L)
    # A class that does not occur keeps its row and column
    expect_identical(dim(validation_confusion(c(0, 0), c(0, 1))), c(3L, 3L))
})

test_that("the metrics of the genotypes are those computed by hand", {
    m <- validation_genotype_metrics(metric_truth, metric_pred)
    expect_identical(m$n, 10L)
    expect_equal(m$accuracy, 0.7)
    expect_equal(m$balanced_accuracy, (3 / 4 + 2 / 3 + 2 / 3) / 3)
    # precision 3/4, 2/4, 2/2; F1 = 2 TP / (2 TP + FP + FN): 6/8, 4/7, 4/5
    expect_equal(m$per_class$precision, c(0.75, 0.5, 1))
    expect_equal(m$per_class$recall, c(3 / 4, 2 / 3, 2 / 3))
    expect_equal(m$per_class$f1, c(0.75, 4 / 7, 0.8))
    expect_equal(m$per_class$support, c(4L, 3L, 3L))
    expect_equal(m$macro_f1, mean(c(0.75, 4 / 7, 0.8)))
    # MCC: (7 * 10 - 34) / sqrt((100 - 36) * (100 - 34)) with t = (4, 3, 3), p = (4, 4, 2)
    expect_equal(m$mcc, 36 / sqrt(64 * 66))
    # kappa: (0.7 - 0.34) / (1 - 0.34)
    expect_equal(m$kappa, 0.36 / 0.66)
    # weighted kappa (linear): observed 0.85, expected 0.57
    expect_equal(m$weighted_kappa, (0.85 - 0.57) / (1 - 0.57))
    # three calls are one genotype away
    expect_equal(m$mean_abs_error, 0.3)
    # a call two genotypes away weighs twice as much
    expect_equal(validation_genotype_metrics(c(0, 1, 2), c(2, 1, 2))$mean_abs_error, 2 / 3)
})

test_that("perfect, empty and degenerate predictions", {
    perfect <- validation_genotype_metrics(c(0, 1, 2, 0), c(0, 1, 2, 0))
    expect_equal(c(perfect$accuracy, perfect$balanced_accuracy, perfect$macro_f1, perfect$mcc, perfect$kappa), rep(1, 5))
    expect_equal(perfect$mean_abs_error, 0)

    empty <- validation_genotype_metrics(c(NA, 1), c(0, NA))
    expect_identical(empty$n, 0L)
    expect_true(is.na(empty$accuracy))

    # One class only, always right: the MCC is 0 by convention and kappa is undefined
    one <- validation_genotype_metrics(c(0, 0, 0), c(0, 0, 0))
    expect_equal(one$accuracy, 1)
    expect_equal(one$mcc, 0)
    expect_true(is.na(one$kappa))

    # Balanced accuracy ignores a class that does not occur in the truth; a class never predicted has F1 0
    skewed <- validation_genotype_metrics(c(0, 0, 0, 1), c(0, 0, 0, 0))
    expect_equal(skewed$accuracy, 0.75)
    expect_equal(skewed$balanced_accuracy, (1 + 0) / 2)
    expect_equal(skewed$per_class$f1[2], 0)
    expect_true(is.na(skewed$per_class$f1[3])) # genotype 2: neither true nor predicted
})

test_that("the errors are false mutants, missed mutants and errors of zygosity", {
    truth <- c(0, 0, 1, 1, 2, 2, 1, 0, NA)
    pred <- c(1, 2, 0, 2, 0, 1, 1, 0, 1)
    # 0->1, 0->2: false mutants; 1->0, 2->0: missed; 1->2, 2->1: zygosity; two right; one ignored
    expect_identical(
        validation_error_types(truth, pred),
        c(n = 8L, correct = 2L, false_mutant = 2L, missed_mutant = 2L, zygosity = 2L)
    )
})

test_that("the agreement of two partitions is the adjusted Rand index and the entropy measures", {
    # a = 1 1 1 2 2 2, b = 1 1 2 2 3 3: ARI = (2 - 1.2) / (4.5 - 1.2)
    a <- c(1, 1, 1, 2, 2, 2)
    b <- c(1, 1, 2, 2, 3, 3)
    agreement <- validation_partition_agreement(a, b)
    expect_equal(agreement$ari, 0.8 / 3.3)
    expect_equal(agreement$purity, 5 / 6) # clusters 1, 2, 3: 2, 1, 2 cells of their majority class
    # Same partition under other names: everything is 1
    same <- validation_partition_agreement(a, c("x", "x", "x", "y", "y", "y"))
    expect_equal(unlist(same), c(ari = 1, nmi = 1, homogeneity = 1, completeness = 1, v_measure = 1, purity = 1))
    # Independent partitions (2 x 2 balanced): no information
    independent <- validation_partition_agreement(c(1, 1, 2, 2), c(1, 2, 1, 2))
    expect_equal(independent$nmi, 0)
    expect_equal(independent$homogeneity, 0)
    expect_equal(independent$completeness, 0)
    expect_equal(independent$v_measure, 0)
    expect_equal(independent$ari, -0.5)
    # One cluster for two classes is complete but not homogeneous; the reverse is homogeneous only
    merged <- validation_partition_agreement(c(1, 1, 2, 2), c(1, 1, 1, 1))
    expect_equal(c(merged$homogeneity, merged$completeness), c(0, 1))
    split <- validation_partition_agreement(c(1, 1, 1, 1), c(1, 1, 2, 2))
    expect_equal(c(split$homogeneity, split$completeness), c(1, 0))
    # Missing values are ignored
    expect_equal(validation_partition_agreement(c(a, NA), c(b, 1))$ari, agreement$ari)
})

test_that("the calibration measures are those computed by hand", {
    prob <- rbind(c(0.9, 0.1), c(0.8, 0.2), c(0.3, 0.7), c(0.6, 0.4))
    truth <- c(1, 1, 2, 2)
    cal <- validation_calibration_metrics(prob, truth, bins = 5L)
    expect_equal(cal$brier, mean(c(0.02, 0.08, 0.18, 0.72)))
    expect_equal(cal$log_loss, -mean(log(c(0.9, 0.8, 0.7, 0.4))))
    expect_equal(cal$accuracy, 0.75)
    # confidence 0.9 and 0.8 in the last bin (accuracy 1), 0.7 and 0.6 in the fourth (accuracy 0.5)
    expect_equal(cal$reliability$bin, c(4, 5))
    expect_equal(cal$reliability$n, c(2, 2))
    expect_equal(cal$reliability$confidence, c(0.65, 0.85))
    expect_equal(cal$reliability$accuracy, c(0.5, 1))
    expect_equal(cal$ece, 0.15)
    expect_equal(cal$confidence, c(0.9, 0.8, 0.7, 0.6))
    expect_identical(cal$correct, c(TRUE, TRUE, TRUE, FALSE))

    # A sure and right prediction has no loss; a probability of 0 for the truth is bounded
    sure <- validation_calibration_metrics(rbind(c(1, 0), c(0, 1)), c(1, 2))
    expect_equal(c(sure$brier, sure$log_loss, sure$ece), c(0, 0, 0))
    wrong <- validation_calibration_metrics(rbind(c(1, 0)), 2)
    expect_equal(wrong$log_loss, -log(1e-12))
    expect_equal(wrong$brier, 2)
})

test_that("the risk-coverage curve and the AUC follow the order of the confidence", {
    rc <- validation_risk_coverage(c(0.9, 0.8, 0.7, 0.6), c(TRUE, TRUE, TRUE, FALSE))
    expect_equal(rc$curve$coverage, c(0.25, 0.5, 0.75, 1))
    expect_equal(rc$curve$risk, c(0, 0, 0, 0.25))
    expect_equal(rc$aurc, 0.0625)
    # The least sure call is dropped first: reversed order of the input does not matter
    expect_equal(validation_risk_coverage(c(0.6, 0.7, 0.8, 0.9), c(FALSE, TRUE, TRUE, TRUE))$aurc, 0.0625)

    expect_equal(validation_auc(c(0.9, 0.8, 0.7, 0.6), c(TRUE, TRUE, TRUE, FALSE)), 1)
    expect_equal(validation_auc(c(1, 2, 3, 4), c(FALSE, TRUE, FALSE, TRUE)), 0.75)
    expect_equal(validation_auc(c(1, 1, 1, 1), c(TRUE, FALSE, TRUE, FALSE)), 0.5) # ties
    expect_true(is.na(validation_auc(c(1, 2), c(TRUE, TRUE))))
})

test_that("the binary metrics count the doublets found and missed", {
    truth <- c(TRUE, TRUE, TRUE, FALSE, FALSE, FALSE, FALSE, FALSE)
    called <- c(TRUE, TRUE, FALSE, TRUE, FALSE, FALSE, FALSE, FALSE)
    m <- validation_binary_metrics(truth, called)
    expect_equal(unname(m[c("tp", "fp", "tn", "fn")]), c(2, 1, 4, 1))
    expect_equal(unname(m["sensitivity"]), 2 / 3)
    expect_equal(unname(m["specificity"]), 4 / 5)
    expect_equal(unname(m["precision"]), 2 / 3)
    expect_equal(unname(m["f1"]), 4 / 6)
    # No positive: sensitivity undefined
    expect_true(is.na(validation_binary_metrics(c(FALSE, FALSE), c(FALSE, TRUE))["sensitivity"]))
})

test_that("the bootstrap keeps the strata, is reproducible and leaves the session RNG alone", {
    cells <- paste0("c", 1:20)
    strata <- rep(c("A", "B"), each = 10)
    is_a <- function(x) c(n_a = sum(x %in% cells[1:10]), share_first = mean(x %in% cells[1:5]))
    set.seed(3)
    before <- .Random.seed
    boot <- validation_bootstrap(cells, strata, is_a, replicates = 200L, seed = 7L)
    expect_identical(.Random.seed, before)
    # every resample has 10 cells of A: no uncertainty
    expect_equal(boot$lower[1], 10)
    expect_equal(boot$upper[1], 10)
    expect_identical(boot$statistic, c("n_a", "share_first"))
    expect_equal(boot$estimate, c(10, 0.25))
    expect_true(boot$lower[2] < 0.25 && boot$upper[2] > 0.25)
    expect_equal(boot$n_valid, c(200, 200))

    expect_identical(boot, validation_bootstrap(cells, strata, is_a, replicates = 200L, seed = 7L))
    # Another seed gives other resamples (a continuous statistic shows it)
    value <- stats::setNames(seq_along(cells) / 7, cells)
    mean_value <- function(x) c(mean = mean(value[x]))
    expect_false(identical(
        validation_bootstrap(cells, strata, mean_value, replicates = 200L, seed = 7L)$lower,
        validation_bootstrap(cells, strata, mean_value, replicates = 200L, seed = 8L)$lower
    ))
    expect_error(validation_bootstrap(cells, strata, is_a, seed = NULL), "seed")

    # The interval of a mean of 0/1 values: close to the binomial one
    value <- stats::setNames(rep(c(1, 0), c(30, 10)), paste0("k", 1:40))
    wide <- validation_bootstrap(names(value), rep("all", 40), function(x) c(mean = mean(value[x])), replicates = 2000L, seed = 1L)
    expect_equal(wide$estimate, 0.75)
    expect_equal(c(wide$lower, wide$upper), 0.75 + c(-1, 1) * 1.96 * sqrt(0.75 * 0.25 / 40), tolerance = 0.03)
})

test_that("the fast balanced accuracy equals that of the full metrics and ignores unanswered calls", {
    expect_equal(
        validation_balanced_accuracy(metric_truth, metric_pred),
        validation_genotype_metrics(metric_truth, metric_pred)$balanced_accuracy
    )
    # Recalls 2/2 (class 0), 1/2 (class 1), 0/1 (class 2) on the five calls that have both values
    truth <- c(0, 0, 1, 1, 2, 1)
    pred <- c(0, 0, 1, 0, 1, NA)
    expect_equal(validation_balanced_accuracy(truth, pred), mean(c(1, 1 / 2, 0)))
    # A class that does not occur is not averaged in
    expect_equal(validation_balanced_accuracy(c(0, 0, 2), c(0, 1, 2)), mean(c(1 / 2, 1)))
    expect_true(is.na(validation_balanced_accuracy(c(NA, 1), c(0, NA))))
})

test_that("a baseline that does not answer is judged with the method on the calls both answer", {
    #            1  2   3  4  5   6  7  8
    truth <- c(0, 0, 1, 1, 2, 2, 0, 1)
    method <- c(0, 0, 1, 2, 2, 2, 0, 0)
    baseline <- c(0, NA, 1, 1, NA, 2, 0, NA)
    paired <- validation_paired_balanced(truth, method, baseline)
    # Common calls: 1, 3, 4, 6, 7 (truth 0, 1, 1, 2, 0). Method: recalls 1, 1/2, 1; baseline: all right
    expect_identical(paired$n, 8L)
    expect_identical(paired$n_common, 5L)
    expect_equal(paired$coverage, 5 / 8)
    expect_equal(paired$method, mean(c(1, 1 / 2, 1)))
    expect_equal(paired$baseline, 1)
    expect_equal(paired$difference, mean(c(1, 1 / 2, 1)) - 1)
    # Neither the method on all the calls (7/9 here) nor an unanswered call counted as an error (11/18)
    expect_false(isTRUE(all.equal(paired$method, validation_balanced_accuracy(truth, method))))
    expect_false(isTRUE(all.equal(paired$baseline, mean(c(2 / 3, 2 / 3, 1 / 2)))))
    # A call without truth is not judged; a method that answers nothing leaves nothing to compare
    with_unjudged <- validation_paired_balanced(c(truth, NA), c(method, 0), c(baseline, 0))
    expect_identical(with_unjudged$n, 8L)
    expect_equal(with_unjudged$coverage, 5 / 8)
    none <- validation_paired_balanced(truth, rep(NA_real_, 8), baseline)
    expect_identical(none$n_common, 0L)
    expect_true(is.na(none$difference))
    expect_equal(none$coverage, 0)
    expect_true(is.na(validation_paired_balanced(NA_real_, 0, 0)$coverage))
})
