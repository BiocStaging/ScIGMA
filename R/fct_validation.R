# Functions of the validation of the genotypes that COMPASS predicts (masking
# experiment in reproducibility/validation/README.md). They work on plain matrices
# (variants x cells) and vectors named by cell, have no side effect and take their
# seeds as arguments. Genotypes are the integers 0 (WT), 1 (HET) and 2 (HOM).

# ---- Reference ---------------------------------------------------------------

#' Cell line of each cell, from the gates of the proteins
#'
#' @param gates Named list: the barcodes of each gate (`obj$protein_gates`).
#' @param barcodes Barcodes of the cells to label.
#' @param lines Names of the gates that are cell lines.
#' @return A character vector named by `barcodes`: the line, `NA` for a cell in no
#'   gate of a line or in several.
#' @noRd
validation_line_labels <- function(gates, barcodes, lines = c("Raji", "TOM1", "KG1", "K562")) {
    membership <- vapply(
        lines,
        function(line) barcodes %in% gates[[line]],
        logical(length(barcodes))
    )
    membership <- matrix(membership, nrow = length(barcodes), dimnames = list(barcodes, lines))
    line_of <- stats::setNames(rep(NA_character_, length(barcodes)), barcodes)
    one_line <- rowSums(membership) == 1L
    line_of[one_line] <- lines[max.col(membership[one_line, , drop = FALSE], ties.method = "first")]
    line_of
}

#' Cells whose gate and protein cluster agree
#'
#' Each protein cluster is given to the line that holds most of its labelled
#' cells; a cell is a core cell when its own line is the one of its cluster.
#'
#' @param line_of Line of each cell (see `validation_line_labels()`), `NA` if none.
#' @param cluster_of Protein cluster of each cell (named by barcode).
#' @return A list: `cells` (barcodes of the core cells) and `cluster_line` (the line
#'   given to each cluster).
#' @noRd
validation_core_cells <- function(line_of, cluster_of) {
    labelled <- names(line_of)[!is.na(line_of)]
    common <- intersect(labelled, names(cluster_of)[!is.na(cluster_of)])
    counts <- table(cluster = as.character(cluster_of[common]), line = line_of[common])
    cluster_line <- stats::setNames(colnames(counts)[max.col(counts, ties.method = "first")], rownames(counts))
    list(
        cells = common[line_of[common] == cluster_line[as.character(cluster_of[common])]],
        cluster_line = cluster_line
    )
}

#' Native calls that can serve as evidence
#'
#' A call is usable when it is a genotype (0, 1 or 2), the depth and the quality
#' reach the minimum, the Tapestri filter mask is null and, when the allele
#' frequencies are given, the frequency agrees with the genotype: not above
#' `vaf_ref` for a wild type, not below `vaf_hom` for a homozygous and not below
#' `vaf_het` for a heterozygous call. These are the filters of the application
#' (`mask_variant_calls()`), so that a usable call is a native call of ScIGMA.
#'
#' @param gt,dp,gq,mask,vaf Matrices of the same dimensions (variants x cells);
#'   `mask` and `vaf` (in percent) may be `NULL`.
#' @return A logical matrix with the dimensions of `gt`.
#' @noRd
validation_usable_calls <- function(
    gt,
    dp,
    gq,
    mask = NULL,
    vaf = NULL,
    min_dp = 10,
    min_gq = 30,
    vaf_ref = 5,
    vaf_hom = 95,
    vaf_het = 30
) {
    usable <- !is.na(gt) & gt >= 0 & gt <= 2 &
        !is.na(dp) & dp >= min_dp &
        !is.na(gq) & gq >= min_gq
    if (!is.null(mask)) {
        usable <- usable & !(!is.na(mask) & mask != 0)
    }
    if (!is.null(vaf)) {
        inconsistent <- (vaf > vaf_ref & gt == 0) |
            (vaf < vaf_hom & gt == 2) |
            (vaf < vaf_het & gt == 1)
        usable <- usable & !is.na(vaf) & !(inconsistent & !is.na(inconsistent))
    }
    usable
}

# Counts of the usable calls, per variant, line and genotype: an array
# variants x lines x 3 (genotypes 0, 1, 2)
validation_genotype_counts <- function(gt, usable, line_of) {
    lines <- sort(unique(stats::na.omit(line_of[colnames(gt)])))
    counts <- array(
        0L,
        dim = c(nrow(gt), length(lines), 3L),
        dimnames = list(rownames(gt), lines, c("0", "1", "2"))
    )
    for (line in lines) {
        cells <- colnames(gt)[!is.na(line_of[colnames(gt)]) & line_of[colnames(gt)] == line]
        for (genotype in 0:2) {
            counts[, line, genotype + 1L] <- rowSums(
                usable[, cells, drop = FALSE] & gt[, cells, drop = FALSE] == genotype,
                na.rm = TRUE
            )
        }
    }
    counts
}

# The reference genotype given counts (variants x 3) of the usable calls of a line:
# the most frequent genotype, `NA` when there are fewer than `min_cells` calls or the
# most frequent genotype has a share below `min_share`
validation_modal_genotype <- function(counts, min_cells, min_share) {
    total <- rowSums(counts)
    modal <- max.col(counts, ties.method = "first") - 1L
    share <- ifelse(total > 0, apply(counts, 1L, max) / pmax(total, 1L), NA_real_)
    modal[is.na(share) | total < min_cells | share < min_share] <- NA_integer_
    list(genotype = modal, n = total, share = share)
}

#' Genotype of each line at each variant (consensus of all the cells)
#'
#' @param gt Matrix of native genotypes (variants x cells).
#' @param usable Logical matrix of the usable calls (see `validation_usable_calls()`).
#' @param line_of Line of each cell (named by barcode, `NA` for the cells to ignore).
#' @param min_cells,min_share Fewest usable calls of a line and smallest share of
#'   the most frequent genotype for the line to have a genotype at the variant.
#' @return A list of matrices variants x lines: `genotype` (`NA` when undefined), `n`
#'   (usable calls) and `share` (of the most frequent genotype).
#' @noRd
validation_consensus <- function(gt, usable, line_of, min_cells = 30, min_share = 0.9) {
    counts <- validation_genotype_counts(gt, usable, line_of)
    lines <- dimnames(counts)[[2L]]
    parts <- lapply(lines, function(line) {
        validation_modal_genotype(matrix(counts[, line, ], ncol = 3L), min_cells, min_share)
    })
    bind <- function(field) {
        matrix(
            vapply(parts, function(part) part[[field]], numeric(nrow(gt))),
            nrow = nrow(gt),
            dimnames = list(rownames(gt), lines)
        )
    }
    list(genotype = bind("genotype"), n = bind("n"), share = bind("share"))
}

#' Reference genotype of each cell, from the other cells of its line (leave-one-out)
#'
#' The call of a cell is never part of the reference that judges it: its own usable
#' call is taken out of the counts of its line before the most frequent genotype is
#' chosen.
#'
#' @inheritParams validation_consensus
#' @return An integer matrix variants x cells: the genotype of the line of the cell
#'   at the variant without that cell, `NA` when it is not defined or when the cell
#'   has no line.
#' @noRd
validation_reference_loo <- function(gt, usable, line_of, min_cells = 30, min_share = 0.9) {
    counts <- validation_genotype_counts(gt, usable, line_of)
    reference <- matrix(
        NA_integer_,
        nrow = nrow(gt),
        ncol = ncol(gt),
        dimnames = dimnames(gt)
    )
    for (line in dimnames(counts)[[2L]]) {
        cells <- colnames(gt)[!is.na(line_of[colnames(gt)]) & line_of[colnames(gt)] == line]
        line_counts <- matrix(counts[, line, ], ncol = 3L)
        for (cell in cells) {
            own <- matrix(0L, nrow = nrow(gt), ncol = 3L)
            use <- usable[, cell] & !is.na(gt[, cell])
            own[cbind(which(use), gt[use, cell] + 1L)] <- 1L
            reference[, cell] <- validation_modal_genotype(
                line_counts - own,
                min_cells,
                min_share
            )$genotype
        }
    }
    reference
}

#' Reference genotype of each cell by cross-fitting
#'
#' The cells are split into folds (inside each line); the reference of the cells of a
#' fold is the consensus of the cells of the other folds.
#'
#' @inheritParams validation_consensus
#' @param folds Number of folds.
#' @param seed Seed of the split.
#' @return An integer matrix variants x cells, as `validation_reference_loo()`.
#' @noRd
validation_reference_folds <- function(gt, usable, line_of, folds = 5L, seed, min_cells = 30, min_share = 0.9) {
    if (is.null(seed)) {
        stop("A seed is needed for the split of the cells.", call. = FALSE)
    }
    scigma_local_seed(seed)
    cells <- colnames(gt)[!is.na(line_of[colnames(gt)])]
    fold_of <- stats::setNames(integer(length(cells)), cells)
    for (line in unique(line_of[cells])) {
        in_line <- cells[line_of[cells] == line]
        fold_of[in_line] <- sample(rep_len(seq_len(folds), length(in_line)))
    }
    reference <- matrix(
        NA_integer_,
        nrow = nrow(gt),
        ncol = ncol(gt),
        dimnames = dimnames(gt)
    )
    for (fold in seq_len(folds)) {
        training <- cells[fold_of[cells] != fold]
        consensus <- validation_consensus(
            gt[, training, drop = FALSE],
            usable[, training, drop = FALSE],
            line_of[training],
            min_cells,
            min_share
        )
        held_out <- cells[fold_of[cells] == fold]
        # A line with no cell left in the training folds has no reference (NA)
        reference[, held_out] <- consensus$genotype[
            ,
            match(line_of[held_out], colnames(consensus$genotype)),
            drop = FALSE
        ]
    }
    storage.mode(reference) <- "integer"
    reference
}

# ---- Metrics ---------------------------------------------------------------------

#' Confusion matrix of genotypes (truth in rows)
#'
#' @param truth,pred Genotypes (calls with a missing value are ignored).
#' @param levels Classes.
#' @return A matrix of counts with the classes as row and column names.
#' @noRd
validation_confusion <- function(truth, pred, levels = 0:2) {
    keep <- !is.na(truth) & !is.na(pred)
    counts <- table(
        truth = factor(truth[keep], levels = levels),
        pred = factor(pred[keep], levels = levels)
    )
    matrix(
        as.integer(counts),
        nrow = length(levels),
        dimnames = list(truth = levels, pred = levels)
    )
}

#' Metrics of a prediction of genotypes
#'
#' @description
#' Accuracy, balanced accuracy (mean recall of the classes that occur), precision,
#' recall and F1 of each class (`F1 = 2 TP / (2 TP + FP + FN)`), macro F1, multiclass
#' Matthews correlation coefficient (0 when it is undefined), Cohen's kappa, kappa
#' with linear weights (the genotype is ordered) and mean absolute error.
#'
#' @param truth,pred Genotypes.
#' @param levels Classes (ordered).
#' @return A list: `n`, `accuracy`, `balanced_accuracy`, `macro_f1`, `mcc`, `kappa`,
#'   `weighted_kappa`, `mean_abs_error`, `per_class` (data frame) and `confusion`.
#' @noRd
validation_genotype_metrics <- function(truth, pred, levels = 0:2) {
    confusion <- validation_confusion(truth, pred, levels)
    n <- sum(confusion)
    k <- length(levels)
    empty <- list(
        n = 0L, accuracy = NA_real_, balanced_accuracy = NA_real_, macro_f1 = NA_real_,
        mcc = NA_real_, kappa = NA_real_, weighted_kappa = NA_real_, mean_abs_error = NA_real_,
        per_class = NULL, confusion = confusion
    )
    if (n == 0L) {
        return(empty)
    }
    true_n <- rowSums(confusion)
    pred_n <- colSums(confusion)
    hits <- diag(confusion)
    recall <- ifelse(true_n > 0, hits / true_n, NA_real_)
    precision <- ifelse(pred_n > 0, hits / pred_n, NA_real_)
    f1_denominator <- 2 * hits + (pred_n - hits) + (true_n - hits)
    f1 <- ifelse(f1_denominator > 0, 2 * hits / f1_denominator, NA_real_)

    mcc_denominator <- sqrt((n^2 - sum(pred_n^2)) * (n^2 - sum(true_n^2)))
    mcc <- if (mcc_denominator == 0) 0 else (sum(hits) * n - sum(pred_n * true_n)) / mcc_denominator

    expected <- sum(pred_n * true_n) / n^2
    kappa <- if (expected == 1) NA_real_ else (sum(hits) / n - expected) / (1 - expected)

    distance <- abs(outer(seq_len(k), seq_len(k), "-"))
    weights <- if (k > 1L) 1 - distance / (k - 1L) else matrix(1, 1L, 1L)
    observed_w <- sum(weights * confusion) / n
    expected_w <- sum(weights * outer(true_n, pred_n)) / n^2
    weighted_kappa <- if (expected_w == 1) NA_real_ else (observed_w - expected_w) / (1 - expected_w)

    list(
        n = as.integer(n),
        accuracy = sum(hits) / n,
        balanced_accuracy = mean(recall[true_n > 0]),
        macro_f1 = mean(f1[!is.na(f1)]),
        mcc = mcc,
        kappa = kappa,
        weighted_kappa = weighted_kappa,
        mean_abs_error = sum(distance * confusion) / n,
        per_class = data.frame(
            genotype = levels,
            support = as.integer(true_n),
            precision = precision,
            recall = recall,
            f1 = f1
        ),
        confusion = confusion
    )
}

#' Balanced accuracy, fast version for the bootstrap
#'
#' Mean recall of the genotypes that occur in the truth, over the calls where the
#' truth and the prediction are both known (a method that does not answer a call is
#' not judged on it; see `validation_paired_balanced()`).
#'
#' @param truth,pred Genotypes 0, 1, 2 (or `NA`).
#' @return A number, `NA` when no call is judged.
#' @noRd
validation_balanced_accuracy <- function(truth, pred) {
    keep <- !is.na(truth) & !is.na(pred)
    truth <- truth[keep]
    pred <- pred[keep]
    n_true <- tabulate(truth + 1L, 3L)
    if (!any(n_true > 0L)) {
        return(NA_real_)
    }
    hits <- tabulate((truth + 1L)[truth == pred], 3L)
    mean((hits / n_true)[n_true > 0L])
}

#' Balanced accuracy of a method and of a baseline on the calls both answer
#'
#' A baseline can decline to answer (`NA`: no neighbour, no profile). Comparing the
#' method on all the calls with the baseline on the calls it answered, or counting
#' a refusal as an error, favours one side; both are judged here on the same calls,
#' those with a known truth that both answer, and the share of calls they cover is
#' reported.
#'
#' @param truth,method,baseline Genotypes of the same length (`NA` = no answer).
#' @return A list: `n` (calls with a truth), `n_common`, `coverage` (`n_common / n`),
#'   `method`, `baseline` (balanced accuracies on the common calls) and `difference`
#'   (`method - baseline`).
#' @noRd
validation_paired_balanced <- function(truth, method, baseline) {
    judged <- !is.na(truth)
    common <- judged & !is.na(method) & !is.na(baseline)
    method_balanced <- validation_balanced_accuracy(truth[common], method[common])
    baseline_balanced <- validation_balanced_accuracy(truth[common], baseline[common])
    list(
        n = sum(judged),
        n_common = sum(common),
        coverage = if (any(judged)) sum(common) / sum(judged) else NA_real_,
        method = method_balanced,
        baseline = baseline_balanced,
        difference = method_balanced - baseline_balanced
    )
}

#' Kind of the errors of a prediction of genotypes
#'
#' `false_mutant`: wild type called HET or HOM; `missed_mutant`: HET or HOM called
#' wild type; `zygosity`: HET called HOM or HOM called HET.
#'
#' @param truth,pred Genotypes (calls with a missing value are ignored).
#' @return A named integer vector: `n`, `correct`, `false_mutant`, `missed_mutant`,
#'   `zygosity`.
#' @noRd
validation_error_types <- function(truth, pred) {
    keep <- !is.na(truth) & !is.na(pred)
    truth <- truth[keep]
    pred <- pred[keep]
    c(
        n = length(truth),
        correct = sum(truth == pred),
        false_mutant = sum(truth == 0 & pred > 0),
        missed_mutant = sum(truth > 0 & pred == 0),
        zygosity = sum(truth > 0 & pred > 0 & truth != pred)
    )
}

#' Agreement between a partition in classes (the lines) and clusters (the clones)
#'
#' @param classes Reference classes.
#' @param clusters Clusters to compare (same length; pairs with a missing value are
#'   ignored).
#' @return A list: `ari` (adjusted Rand index), `nmi` (`2 I / (H_classes +
#'   H_clusters)`), `homogeneity` (`I / H_classes`), `completeness`
#'   (`I / H_clusters`), `v_measure` and `purity` (share of the cells that belong to
#'   the majority class of their cluster).
#' @noRd
validation_partition_agreement <- function(classes, clusters) {
    keep <- !is.na(classes) & !is.na(clusters)
    counts <- table(as.character(classes[keep]), as.character(clusters[keep]))
    n <- sum(counts)
    sum_cells <- sum(choose(counts, 2))
    sum_rows <- sum(choose(rowSums(counts), 2))
    sum_cols <- sum(choose(colSums(counts), 2))
    expected <- sum_rows * sum_cols / choose(n, 2)
    maximum <- (sum_rows + sum_cols) / 2
    ari <- if (maximum == expected) 1 else (sum_cells - expected) / (maximum - expected)

    p <- counts / n
    p_rows <- rowSums(p)
    p_cols <- colSums(p)
    entropy <- function(x) -sum(x[x > 0] * log(x[x > 0]))
    h_rows <- entropy(p_rows)
    h_cols <- entropy(p_cols)
    independent <- outer(p_rows, p_cols)
    mutual <- sum(p[p > 0] * log(p[p > 0] / independent[p > 0]))
    homogeneity <- if (h_rows == 0) 1 else mutual / h_rows
    completeness <- if (h_cols == 0) 1 else mutual / h_cols
    list(
        ari = ari,
        nmi = if (h_rows + h_cols == 0) 1 else 2 * mutual / (h_rows + h_cols),
        homogeneity = homogeneity,
        completeness = completeness,
        v_measure = if (homogeneity + completeness == 0) 0 else 2 * homogeneity * completeness / (homogeneity + completeness),
        purity = sum(apply(counts, 2L, max)) / n
    )
}

#' Calibration of class probabilities
#'
#' @param prob Matrix cells x classes of probabilities (a row sums to 1).
#' @param truth Index (1 to number of classes) of the true class of each cell.
#' @param bins Number of equal-width bins of the confidence (largest probability).
#' @return A list: `brier` (mean over the cells of the sum over the classes of the
#'   squared differences), `log_loss` (probabilities bounded below at 1e-12), `ece`
#'   (expected calibration error), `accuracy`, `reliability` (data frame: bin, n,
#'   mean confidence, accuracy) and `confidence`, `correct` (per cell).
#' @noRd
validation_calibration_metrics <- function(prob, truth, bins = 15L) {
    n <- nrow(prob)
    one_hot <- matrix(0, n, ncol(prob))
    one_hot[cbind(seq_len(n), truth)] <- 1
    confidence <- apply(prob, 1L, max)
    correct <- max.col(prob, ties.method = "first") == truth
    bin <- pmin(floor(confidence * bins) + 1L, bins)
    reliability <- do.call(rbind, lapply(sort(unique(bin)), function(b) {
        in_bin <- bin == b
        data.frame(
            bin = b,
            n = sum(in_bin),
            confidence = mean(confidence[in_bin]),
            accuracy = mean(correct[in_bin])
        )
    }))
    list(
        brier = mean(rowSums((prob - one_hot)^2)),
        log_loss = -mean(log(pmax(prob[cbind(seq_len(n), truth)], 1e-12))),
        ece = sum(reliability$n / n * abs(reliability$accuracy - reliability$confidence)),
        accuracy = mean(correct),
        reliability = reliability,
        confidence = confidence,
        correct = correct
    )
}

#' Risk-coverage curve: error among the calls kept when the least sure are dropped
#'
#' @param confidence Confidence of each call.
#' @param correct Whether the call is right.
#' @return A list: `curve` (coverage and risk after keeping the most confident calls
#'   first) and `aurc` (mean risk over the coverage steps).
#' @noRd
validation_risk_coverage <- function(confidence, correct) {
    ordered <- order(confidence, decreasing = TRUE)
    kept <- seq_along(ordered)
    risk <- 1 - cumsum(correct[ordered]) / kept
    list(curve = data.frame(coverage = kept / length(kept), risk = risk), aurc = mean(risk))
}

#' Area under the ROC curve of a score (rank formula, ties share their rank)
#'
#' @param score Score of each call.
#' @param positive Logical: whether the call is a positive.
#' @return A number, `NA` when there is no positive or no negative.
#' @noRd
validation_auc <- function(score, positive) {
    ranks <- rank(score)
    n_positive <- sum(positive)
    n_negative <- sum(!positive)
    if (n_positive == 0L || n_negative == 0L) {
        return(NA_real_)
    }
    (sum(ranks[positive]) - n_positive * (n_positive + 1) / 2) / (n_positive * n_negative)
}

#' Sensitivity, specificity, precision and F1 of a binary call
#'
#' @param truth,predicted Logical vectors (the positive is `TRUE`).
#' @return A named numeric vector: `tp`, `fp`, `tn`, `fn`, `sensitivity`,
#'   `specificity`, `precision`, `f1` (`NA` when a denominator is 0).
#' @noRd
validation_binary_metrics <- function(truth, predicted) {
    tp <- sum(truth & predicted)
    fp <- sum(!truth & predicted)
    tn <- sum(!truth & !predicted)
    fn <- sum(truth & !predicted)
    ratio <- function(a, b) if (b == 0) NA_real_ else a / b
    c(
        tp = tp, fp = fp, tn = tn, fn = fn,
        sensitivity = ratio(tp, tp + fn),
        specificity = ratio(tn, tn + fp),
        precision = ratio(tp, tp + fp),
        f1 = ratio(2 * tp, 2 * tp + fp + fn)
    )
}

#' Percentile bootstrap of the cells, stratified
#'
#' The cells are resampled with replacement inside each stratum (the size of the
#' strata does not change) and `statistic` is recomputed on every resample.
#'
#' @param cells Identifiers of the cells.
#' @param strata Stratum of each cell (same length).
#' @param statistic Function of a vector of cells (repeats possible) that returns a
#'   named numeric vector; a difference between two methods is a statistic too, so
#'   that both are computed on the same resamples.
#' @param replicates,conf Number of resamples and level of the interval.
#' @param seed Seed of the resampling.
#' @return A data frame: `statistic`, `estimate`, `lower`, `upper`, `n_valid`.
#' @noRd
validation_bootstrap <- function(cells, strata, statistic, replicates = 2000L, seed, conf = 0.95) {
    if (is.null(seed)) {
        stop("A seed is needed for the bootstrap.", call. = FALSE)
    }
    scigma_local_seed(seed)
    estimate <- statistic(cells)
    by_stratum <- split(seq_along(cells), strata)
    resampled <- matrix(NA_real_, nrow = replicates, ncol = length(estimate))
    for (b in seq_len(replicates)) {
        take <- unlist(lapply(by_stratum, function(index) {
            index[sample.int(length(index), length(index), replace = TRUE)]
        }), use.names = FALSE)
        resampled[b, ] <- statistic(cells[take])
    }
    tails <- c((1 - conf) / 2, 1 - (1 - conf) / 2)
    limits <- t(apply(resampled, 2L, stats::quantile, probs = tails, na.rm = TRUE, names = FALSE))
    data.frame(
        statistic = names(estimate),
        estimate = unname(estimate),
        lower = limits[, 1L],
        upper = limits[, 2L],
        n_valid = colSums(!is.na(resampled)),
        row.names = NULL
    )
}

# ---- What COMPASS gives ------------------------------------------------------------

#' Genotypes and their probabilities from the files that COMPASS writes
#'
#' @description
#' The genotype of a cell is the one of its node in the tree (`NA` for the cells that
#' COMPASS flags as doublets). The probability of a genotype is the sum of the
#' probabilities of the nodes that carry it (`cellAssignmentProbs`).
#'
#' @param prefix Prefix of the output files of the run.
#' @param variants Identifiers of the variants given to COMPASS, in the order of the
#'   columns of the file of the node genotypes (which names them by gene).
#' @return A list: `genotype` (integer matrix variants x cells), `probability`
#'   (array variants x cells x 3: genotypes 0, 1, 2), `node` (node of each cell) and
#'   `doublet` (logical, named by cell).
#' @noRd
validation_compass_posteriors <- function(prefix, variants) {
    nodes <- utils::read.delim(
        paste0(prefix, "_nodes_genotypes.tsv"),
        check.names = FALSE,
        stringsAsFactors = FALSE
    )
    assignment <- utils::read.delim(paste0(prefix, "_cellAssignments.tsv"), stringsAsFactors = FALSE)
    probabilities <- utils::read.delim(
        paste0(prefix, "_cellAssignmentProbs.tsv"),
        check.names = FALSE,
        stringsAsFactors = FALSE
    )
    node_genotype <- as.matrix(nodes[, -1L, drop = FALSE])
    dimnames(node_genotype) <- list(nodes[[1L]], variants)

    cells <- probabilities[[1L]]
    node_probability <- as.matrix(probabilities[, -1L, drop = FALSE])
    node_probability <- node_probability[, rownames(node_genotype), drop = FALSE]
    node_probability <- node_probability / rowSums(node_probability)
    rownames(node_probability) <- cells

    probability <- array(
        0,
        dim = c(length(variants), length(cells), 3L),
        dimnames = list(variants, cells, c("0", "1", "2"))
    )
    for (genotype in 0:2) {
        probability[, , genotype + 1L] <- t(node_probability %*% (node_genotype == genotype))
    }

    row <- match(cells, assignment$cell)
    doublet <- stats::setNames(assignment$doublet[row] == "yes", cells)
    node <- stats::setNames(paste0("Node ", assignment$node[row]), cells)
    # A doublet has no genotype (its node may not even be a node of the tree)
    has_node <- !doublet & node %in% rownames(node_genotype)
    genotype <- matrix(
        NA_integer_,
        nrow = length(variants),
        ncol = length(cells),
        dimnames = list(variants, cells)
    )
    genotype[, has_node] <- t(node_genotype[node[has_node], , drop = FALSE])
    list(genotype = genotype, probability = probability, node = node, doublet = doublet)
}

#' Table of the calls of one prediction, one row per cell and variant
#'
#' @param truth Reference genotypes (variants x cells; `NA` when there is none).
#' @param predicted Predicted genotypes (same dimensions).
#' @param native Native genotypes (same dimensions).
#' @param usable Logical matrix of the usable native calls.
#' @param line_of Line of each cell.
#' @return A data frame: `cell`, `variant`, `line`, `truth`, `predicted`, `native`,
#'   `usable`; only the calls with a reference and a prediction are kept.
#' @noRd
validation_call_table <- function(truth, predicted, native, usable, line_of) {
    cells <- colnames(truth)
    variants <- rownames(truth)
    table <- data.frame(
        cell = rep(cells, each = length(variants)),
        variant = rep(variants, times = length(cells)),
        line = rep(unname(line_of[cells]), each = length(variants)),
        truth = as.vector(truth),
        predicted = as.vector(predicted[variants, cells]),
        native = as.vector(native[variants, cells]),
        usable = as.vector(usable[variants, cells]),
        stringsAsFactors = FALSE
    )
    table[!is.na(table$truth) & !is.na(table$predicted), , drop = FALSE]
}

# ---- Degrading the reads, doublets ----------------------------------------------------

#' Degrade the reads of some calls
#'
#' @description
#' Chooses `round(fraction * n)` of the eligible entries, without replacement, and
#' degrades their reads: `missing` sets REF and ALT to 0; `thin` keeps each read with
#' probability `thin` (binomial thinning); `allele_loss` drops all the reads of one
#' allele (chosen at random) at heterozygous entries only.
#'
#' @param ref,alt Integer matrices of reads (variants x cells).
#' @param eligible Logical matrix: the entries that may be degraded.
#' @param fraction Share of the eligible entries (of the heterozygous ones for
#'   `allele_loss`) to degrade.
#' @param type One of `missing`, `thin`, `allele_loss`.
#' @param thin Probability of keeping a read, for `thin`.
#' @param genotype Matrix of the genotypes (needed for `allele_loss`).
#' @param seed Seed of the draw.
#' @return A list: `ref`, `alt` (degraded) and `masked` (logical matrix of the
#'   degraded entries).
#' @noRd
validation_mask_reads <- function(
    ref,
    alt,
    eligible,
    fraction,
    type = c("missing", "thin", "allele_loss"),
    thin = 0.5,
    genotype = NULL,
    seed
) {
    type <- match.arg(type)
    if (is.null(seed)) {
        stop("A seed is needed to degrade the reads.", call. = FALSE)
    }
    if (fraction < 0 || fraction > 1) {
        stop("`fraction` must be between 0 and 1.", call. = FALSE)
    }
    scigma_local_seed(seed)
    candidates <- eligible & !is.na(eligible)
    if (type == "allele_loss") {
        if (is.null(genotype)) {
            stop("`genotype` is needed for the loss of an allele.", call. = FALSE)
        }
        candidates <- candidates & !is.na(genotype) & genotype == 1L
    }
    candidates <- which(candidates)
    chosen <- sort(candidates[sample.int(length(candidates), round(fraction * length(candidates)))])
    masked <- matrix(FALSE, nrow(ref), ncol(ref), dimnames = dimnames(ref))
    masked[chosen] <- TRUE
    if (type == "missing") {
        ref[chosen] <- 0L
        alt[chosen] <- 0L
    } else if (type == "thin") {
        ref[chosen] <- as.integer(stats::rbinom(length(chosen), ref[chosen], thin))
        alt[chosen] <- as.integer(stats::rbinom(length(chosen), alt[chosen], thin))
    } else {
        lost_ref <- sample(c(TRUE, FALSE), length(chosen), replace = TRUE)
        ref[chosen[lost_ref]] <- 0L
        alt[chosen[!lost_ref]] <- 0L
    }
    list(ref = ref, alt = alt, masked = masked)
}

#' Synthetic doublets: the reads of two cells of different lines added
#'
#' @param ref,alt,region Matrices of reads (variants x cells for `ref` and `alt`,
#'   regions x cells for `region`), named by cell.
#' @param line_of Line of each cell (named by cell; the cells without a line are
#'   not used).
#' @param fraction Number of doublets as a share of the cells.
#' @param seed Seed of the draw.
#' @return A list: the matrices `ref`, `alt`, `region` with the doublets appended
#'   (named `doublet_1`, ...), `is_doublet` (logical, one per column) and `pairs`
#'   (the two cells and their lines for each doublet).
#' @noRd
validation_synthetic_doublets <- function(ref, alt, region, line_of, fraction, seed) {
    if (is.null(seed)) {
        stop("A seed is needed to draw the doublets.", call. = FALSE)
    }
    scigma_local_seed(seed)
    cells <- colnames(ref)
    usable_cells <- cells[!is.na(line_of[cells])]
    n_doublets <- round(fraction * length(cells))
    first <- usable_cells[sample.int(length(usable_cells), n_doublets, replace = TRUE)]
    second <- vapply(first, function(cell) {
        others <- usable_cells[line_of[usable_cells] != line_of[[cell]]]
        others[sample.int(length(others), 1L)]
    }, character(1L))
    names_new <- paste0("doublet_", seq_len(n_doublets))
    add <- function(m) {
        merged <- m[, first, drop = FALSE] + m[, second, drop = FALSE]
        colnames(merged) <- names_new
        cbind(m, merged)
    }
    list(
        ref = add(ref),
        alt = add(alt),
        region = add(region),
        is_doublet = c(rep(FALSE, length(cells)), rep(TRUE, n_doublets)),
        pairs = data.frame(
            doublet = names_new,
            cell_a = unname(first),
            cell_b = unname(second),
            line_a = unname(line_of[first]),
            line_b = unname(line_of[second]),
            stringsAsFactors = FALSE
        )
    )
}

# ---- Baselines ----------------------------------------------------------------------------

# Most frequent value of a vector, the smallest in a tie; `NA` for no value
validation_mode <- function(x) {
    x <- x[!is.na(x)]
    if (length(x) == 0L) {
        return(NA_integer_)
    }
    counts <- table(x)
    as.integer(names(counts)[which.max(counts)])
}

#' B0: the most frequent usable genotype of each variant
#'
#' @param gt Matrix of native genotypes (variants x cells).
#' @param usable Logical matrix of the usable calls.
#' @return An integer vector named by variant (`NA` without usable call).
#' @noRd
validation_baseline_mode <- function(gt, usable) {
    stats::setNames(
        vapply(
            seq_len(nrow(gt)),
            function(i) validation_mode(gt[i, usable[i, ]]),
            integer(1L)
        ),
        rownames(gt)
    )
}

#' B1: the native call when it is usable, B0 otherwise
#'
#' @inheritParams validation_baseline_mode
#' @return An integer matrix with the dimensions of `gt`.
#' @noRd
validation_baseline_native <- function(gt, usable) {
    mode <- validation_baseline_mode(gt, usable)
    filled <- matrix(mode, nrow = nrow(gt), ncol = ncol(gt), dimnames = dimnames(gt))
    filled[usable] <- gt[usable]
    storage.mode(filled) <- "integer"
    filled
}

#' B2: the genotype of the nearest cells
#'
#' For each cell the distance to another cell is the share of the variants, usable in
#' both, where their genotypes differ (at least `min_shared` variants must be shared,
#' otherwise the cells are not neighbours). The genotype at a variant is the most
#' frequent one among the `k` nearest cells that have a usable call there.
#'
#' @inheritParams validation_baseline_mode
#' @param k Number of neighbours.
#' @param min_shared Fewest variants usable in both cells.
#' @return An integer matrix with the dimensions of `gt` (`NA` when no neighbour has
#'   a usable call at the variant).
#' @noRd
validation_baseline_knn <- function(gt, usable, k = 15L, min_shared = 2L) {
    use <- usable & !is.na(gt)
    shared <- crossprod(use * 1)
    agree <- matrix(0, ncol(gt), ncol(gt))
    for (genotype in 0:2) {
        indicator <- (use & gt == genotype) * 1
        indicator[is.na(indicator)] <- 0
        agree <- agree + crossprod(indicator)
    }
    distance <- 1 - agree / pmax(shared, 1)
    distance[shared < min_shared] <- Inf
    diag(distance) <- Inf
    predicted <- matrix(NA_integer_, nrow(gt), ncol(gt), dimnames = dimnames(gt))
    for (cell in seq_len(ncol(gt))) {
        order_by_distance <- order(distance[cell, ])
        order_by_distance <- order_by_distance[is.finite(distance[cell, order_by_distance])]
        for (variant in seq_len(nrow(gt))) {
            neighbours <- order_by_distance[use[variant, order_by_distance]]
            neighbours <- utils::head(neighbours, k)
            predicted[variant, cell] <- validation_mode(gt[variant, neighbours])
        }
    }
    predicted
}

#' B3: the nearest genotype profile
#'
#' The profiles are the distinct genotype vectors of the cells with every call usable
#' that are shared by at least `min_share` of those cells. Each cell takes the
#' profile that differs least from its usable calls (the most frequent profile in a
#' tie).
#'
#' @inheritParams validation_baseline_mode
#' @param min_share Smallest share of the complete cells for a profile.
#' @return An integer matrix with the dimensions of `gt`; `NA` where no profile exists.
#' @noRd
validation_baseline_profiles <- function(gt, usable, min_share = 0.02) {
    use <- usable & !is.na(gt)
    complete <- which(colSums(use) == nrow(gt))
    predicted <- matrix(NA_integer_, nrow(gt), ncol(gt), dimnames = dimnames(gt))
    if (length(complete) == 0L) {
        return(predicted)
    }
    keys <- apply(gt[, complete, drop = FALSE], 2L, paste, collapse = ",")
    frequency <- sort(table(keys), decreasing = TRUE)
    frequency <- frequency[frequency / length(complete) >= min_share]
    if (length(frequency) == 0L) {
        return(predicted)
    }
    profiles <- vapply(
        names(frequency),
        function(key) as.integer(strsplit(key, ",", fixed = TRUE)[[1L]]),
        integer(nrow(gt))
    )
    profiles <- matrix(profiles, nrow = nrow(gt))
    for (cell in seq_len(ncol(gt))) {
        known <- use[, cell]
        mismatches <- if (any(known)) {
            colSums(profiles[known, , drop = FALSE] != gt[known, cell])
        } else {
            rep(0, ncol(profiles))
        }
        predicted[, cell] <- profiles[, which.min(mismatches)]
    }
    predicted
}

# ---- Masking experiment --------------------------------------------------------------------

#' Run COMPASS on prepared inputs and read the genotypes it gives
#'
#' @param inputs COMPASS inputs, as `prepare_compass_inputs()` gives them (the reads
#'   may have been degraded).
#' @param seed Seed of the MCMC chains.
#' @param chains,chain_length,patient_sex Parameters of COMPASS.
#' @param prefix Prefix of the output files; `NULL` writes them to a temporary folder.
#' @return The output of `validation_compass_posteriors()`.
#' @noRd
validation_run_compass <- function(
    inputs,
    seed,
    chains = 4L,
    chain_length = 2000L,
    patient_sex = "female",
    prefix = NULL
) {
    if (is.null(seed)) {
        stop("A seed is needed to run COMPASS.", call. = FALSE)
    }
    if (is.null(prefix)) {
        prefix <- file.path(tempfile("compass_validation_"), "run")
    }
    dir.create(dirname(prefix), showWarnings = FALSE, recursive = TRUE)
    # The progress messages of each run are not wanted in a series of runs
    muffle_conditions(messages = ".", run_compass_mcmc(
        variant_matrices = inputs$variant_matrices,
        locus_regions = inputs$locus_regions,
        region_matrix = inputs$region_matrix,
        output_prefix = prefix,
        locus_names = inputs$locus_names,
        locus_chromosomes = inputs$locus_chromosomes,
        region_names = inputs$region_names,
        region_chromosomes = inputs$region_chromosomes,
        chains = as.integer(chains),
        chain_length = as.integer(chain_length),
        patient_sex = patient_sex,
        use_cna = inputs$use_cna,
        seed = as.integer(seed)
    ))
    validation_compass_posteriors(prefix, inputs$target_vars)
}

#' COMPASS inputs restricted to some cells
#'
#' @param inputs COMPASS inputs (`prepare_compass_inputs()`).
#' @param cells Cells to keep (column names of the matrices).
#' @return The inputs with the columns of these cells only, in their order.
#' @noRd
validation_subset_inputs <- function(inputs, cells) {
    stopifnot(
        all(cells %in% colnames(inputs$variant_matrices$REF)),
        identical(colnames(inputs$region_matrix), colnames(inputs$variant_matrices$REF))
    )
    inputs$variant_matrices <- lapply(inputs$variant_matrices, function(m) m[, cells, drop = FALSE])
    inputs$region_matrix <- inputs$region_matrix[, cells, drop = FALSE]
    inputs
}

#' One run of the masking experiment
#'
#' @description
#' Hides a share of the known genotypes of a population of cells, runs COMPASS on
#' what is left and judges the hidden genotypes. Hiding a genotype removes its reads
#' (REF = ALT = 0; `run_compass_mcmc()` turns missing reads into 0 as well) and its
#' native call (which the C++ code of COMPASS stores but does not read). The amplicon
#' counts of the copy-number part are left as they are: they carry the depth, not
#' the allele. The baselines see the known calls that are left. Only the hidden
#' entries whose native call is confident are judged, against that call; a cell that
#' COMPASS flags as a doublet has no prediction (it lowers the coverage, it is not an
#' error). With `fraction = 0` nothing is hidden and COMPASS is judged on the
#' confident calls it saw: an agreement with its input, not a prediction.
#'
#' @param inputs COMPASS inputs of all the cells (`prepare_compass_inputs()`).
#' @param native Integer matrix of the native genotypes, with the dimension names of
#'   the reads (variants x cells).
#' @param known Logical matrix: the usable native calls, i.e. the genotypes that are
#'   known; they may be hidden, and the baselines use those left.
#' @param confident Logical matrix: the known calls trusted as truth.
#' @param cells The cells given to COMPASS (the population).
#' @param fraction Share of the known genotypes of `cells` to hide.
#' @param mask_seed,mcmc_seed Seeds of the mask and of the chains.
#' @param compass List: `chains`, `chain_length`, `patient_sex`.
#' @param baselines List: `knn_k`, `knn_min_shared`, `profiles_min_share`.
#' @param bootstrap List: `replicates`, `seed` (cell bootstrap of the balanced
#'   accuracy of COMPASS and of its differences with the baselines), or `NULL`.
#' @param with_baselines Whether to compute the baselines (they do not depend on
#'   COMPASS: a grid of COMPASS settings on one mask needs them once at most).
#' @param runner Function `(inputs, seed, chains, chain_length, patient_sex)` that
#'   returns what `validation_compass_posteriors()` returns; replaced in the tests.
#' @return A list: `calls` (one row per judged entry: `cell`, `variant`, `kind`
#'   (`hidden` or `observed`), `truth`, `COMPASS` and, when something is hidden, the
#'   baselines `B0` most frequent genotype, `B2` nearest cells, `B3` nearest profile),
#'   `metrics` (one row per method), `paired` (COMPASS against each baseline on the
#'   calls both answer), `intervals` (bootstrap, or `NULL`) and `summary` (one row:
#'   counts, shares of missing genotypes before and after hiding, doublets, time).
#' @noRd
validation_masking_task <- function(
    inputs,
    native,
    known,
    confident,
    cells,
    fraction,
    mask_seed,
    mcmc_seed,
    compass = list(chains = 4L, chain_length = 2000L, patient_sex = "female"),
    baselines = list(knn_k = 15L, knn_min_shared = 2L, profiles_min_share = 0.02),
    bootstrap = NULL,
    runner = validation_run_compass,
    with_baselines = TRUE
) {
    variants <- inputs$target_vars
    stopifnot(
        identical(rownames(inputs$variant_matrices$REF), variants),
        identical(dimnames(native), dimnames(inputs$variant_matrices$REF)),
        identical(dimnames(known), dimnames(native)),
        identical(dimnames(confident), dimnames(native)),
        !any(confident & !known),
        length(cells) > 0L,
        !anyDuplicated(cells)
    )
    inputs <- validation_subset_inputs(inputs, cells)
    native <- native[, cells, drop = FALSE]
    known <- known[, cells, drop = FALSE]
    confident <- confident[, cells, drop = FALSE]

    masking <- validation_mask_reads(
        ref = inputs$variant_matrices$REF,
        alt = inputs$variant_matrices$ALT,
        eligible = known,
        fraction = fraction,
        type = "missing",
        seed = mask_seed
    )
    hidden <- masking$masked
    inputs$variant_matrices$REF <- masking$ref
    inputs$variant_matrices$ALT <- masking$alt
    inputs$variant_matrices$GT[hidden] <- NA_integer_
    # Nothing of a hidden genotype reaches COMPASS
    stopifnot(
        all(inputs$variant_matrices$REF[hidden] == 0L),
        all(inputs$variant_matrices$ALT[hidden] == 0L)
    )

    started <- Sys.time()
    posteriors <- runner(
        inputs,
        seed = mcmc_seed,
        chains = compass$chains,
        chain_length = compass$chain_length,
        patient_sex = compass$patient_sex
    )
    seconds <- as.numeric(difftime(Sys.time(), started, units = "secs"))
    predicted <- matrix(NA_integer_, length(variants), length(cells), dimnames = list(variants, cells))
    answered <- intersect(cells, colnames(posteriors$genotype))
    predicted[, answered] <- posteriors$genotype[variants, answered, drop = FALSE]

    left <- known & !hidden
    any_hidden <- any(hidden)
    judged <- if (any_hidden) hidden & confident else confident
    kind <- if (any_hidden) "hidden" else "observed"
    methods <- list(COMPASS = predicted)
    if (any_hidden && isTRUE(with_baselines)) {
        methods$B0 <- matrix(
            validation_baseline_mode(native, left),
            nrow(native),
            ncol(native),
            dimnames = dimnames(native)
        )
        methods$B2 <- validation_baseline_knn(native, left, baselines$knn_k, baselines$knn_min_shared)
        methods$B3 <- validation_baseline_profiles(native, left, baselines$profiles_min_share)
    }

    entries <- which(judged, arr.ind = TRUE)
    calls <- data.frame(
        cell = cells[entries[, 2L]],
        variant = variants[entries[, 1L]],
        kind = rep(kind, nrow(entries)),
        truth = as.integer(native[entries]),
        stringsAsFactors = FALSE
    )
    for (method in names(methods)) {
        calls[[method]] <- as.integer(methods[[method]][entries])
    }

    metrics <- do.call(rbind, lapply(names(methods), function(method) {
        m <- validation_genotype_metrics(calls$truth, calls[[method]])
        errors <- validation_error_types(calls$truth, calls[[method]])
        recall <- if (is.null(m$per_class)) rep(NA_real_, 3L) else m$per_class$recall
        f1 <- if (is.null(m$per_class)) rep(NA_real_, 3L) else m$per_class$f1
        support <- if (is.null(m$per_class)) rep(0L, 3L) else m$per_class$support
        # WT and HET only: at heterozygous variants the native HOM calls are mostly allelic
        # dropout, which COMPASS models and calls HET (README.md, patient results)
        mean_or_na <- function(x) if (all(is.na(x))) NA_real_ else mean(x, na.rm = TRUE)
        data.frame(
            method = method,
            kind = kind,
            n_judged = nrow(calls),
            n = m$n,
            coverage = if (nrow(calls) > 0L) m$n / nrow(calls) else NA_real_,
            accuracy = m$accuracy,
            balanced_accuracy = m$balanced_accuracy,
            macro_f1 = m$macro_f1,
            mcc = m$mcc,
            kappa = m$kappa,
            weighted_kappa = m$weighted_kappa,
            recall_wt = recall[1L],
            recall_het = recall[2L],
            recall_hom = recall[3L],
            balanced_accuracy_wt_het = mean_or_na(recall[seq_len(2)]),
            f1_wt = f1[1L],
            f1_het = f1[2L],
            f1_hom = f1[3L],
            f1_wt_het = mean_or_na(f1[seq_len(2)]),
            n_wt = support[1L],
            n_het = support[2L],
            n_hom = support[3L],
            false_mutant = unname(errors[["false_mutant"]]),
            missed_mutant = unname(errors[["missed_mutant"]]),
            zygosity = unname(errors[["zygosity"]]),
            stringsAsFactors = FALSE
        )
    }))

    baseline_names <- setdiff(names(methods), "COMPASS")
    paired <- do.call(rbind, lapply(baseline_names, function(baseline) {
        p <- validation_paired_balanced(calls$truth, calls$COMPASS, calls[[baseline]])
        data.frame(
            baseline = baseline,
            n = p$n,
            n_common = p$n_common,
            coverage = p$coverage,
            balanced_accuracy_compass = p$method,
            balanced_accuracy_baseline = p$baseline,
            difference = p$difference,
            stringsAsFactors = FALSE
        )
    }))

    intervals <- NULL
    if (!is.null(bootstrap) && nrow(calls) > 0L) {
        by_cell <- split(seq_len(nrow(calls)), calls$cell)
        statistic <- function(sampled) {
            rows <- unlist(by_cell[sampled], use.names = FALSE)
            out <- c(COMPASS = validation_balanced_accuracy(calls$truth[rows], calls$COMPASS[rows]))
            for (baseline in baseline_names) {
                p <- validation_paired_balanced(calls$truth[rows], calls$COMPASS[rows], calls[[baseline]][rows])
                out[[paste0("COMPASS_minus_", baseline)]] <- p$difference
            }
            out
        }
        judged_cells <- names(by_cell)
        intervals <- validation_bootstrap(
            judged_cells,
            rep("all", length(judged_cells)),
            statistic,
            replicates = bootstrap$replicates,
            seed = bootstrap$seed
        )
    }

    doublets <- posteriors$doublet[intersect(names(posteriors$doublet), cells)]
    summary <- data.frame(
        n_cells = length(cells),
        n_entries = length(native),
        n_known = sum(known),
        n_confident = sum(confident),
        n_hidden = sum(hidden),
        n_judged = nrow(calls),
        missing_share_before = 1 - sum(known) / length(known),
        missing_share_after = 1 - sum(left) / length(left),
        n_doublets = sum(doublets, na.rm = TRUE),
        seconds = seconds
    )
    list(calls = calls, metrics = metrics, paired = paired, intervals = intervals, summary = summary)
}

# ---- Copy number of the clones (CNV tab) ---------------------------------------------------

#' Hide a share of the amplicon counts of the CNV analysis
#'
#' @description
#' `entries` sets a share of the counts (amplicon x cell), drawn uniformly, to `NA`:
#' the CNV functions of ScIGMA leave missing counts out of their medians. `cells`
#' removes a share of the cells of each clone (the reference clone included), at least
#' one cell being kept per clone.
#'
#' @param counts Matrix of read counts (amplicons x cells).
#' @param clones Clone of each cell (named by cell); the cells without clone are left out.
#' @param fraction Share of the counts, or of the cells of each clone, to hide.
#' @param scheme `entries` or `cells`.
#' @param seed Seed of the draw.
#' @return A list: `counts`, `clones` (what is left), `hidden` (logical matrix of the
#'   hidden counts for `entries`, `NULL` otherwise) and `dropped` (the removed cells).
#' @noRd
validation_cnv_mask <- function(counts, clones, fraction, scheme = c("entries", "cells"), seed) {
    scheme <- match.arg(scheme)
    if (is.null(seed)) {
        stop("A seed is needed to hide counts.", call. = FALSE)
    }
    if (fraction < 0 || fraction > 1) {
        stop("`fraction` must be between 0 and 1.", call. = FALSE)
    }
    scigma_local_seed(seed)
    cells <- intersect(colnames(counts), names(clones)[!is.na(clones)])
    counts <- as.matrix(counts[, cells, drop = FALSE])
    storage.mode(counts) <- "double"
    clones <- clones[cells]
    if (identical(scheme, "entries")) {
        candidates <- which(!is.na(counts))
        chosen <- candidates[sample.int(length(candidates), round(fraction * length(candidates)))]
        hidden <- matrix(FALSE, nrow(counts), ncol(counts), dimnames = dimnames(counts))
        hidden[chosen] <- TRUE
        counts[hidden] <- NA_real_
        return(list(counts = counts, clones = clones, hidden = hidden, dropped = character(0)))
    }
    by_clone <- split(cells, as.character(clones))
    dropped <- unlist(lapply(by_clone, function(members) {
        n <- min(round(fraction * length(members)), length(members) - 1L)
        members[sample.int(length(members), n)]
    }), use.names = FALSE)
    kept <- setdiff(cells, dropped)
    list(counts = counts[, kept, drop = FALSE], clones = clones[kept], hidden = NULL, dropped = dropped)
}

#' Copy-number profile of the clones, by amplicon and by gene
#'
#' The profile of the CNV tab (`process_cnv_to_clonal_profile()`): counts scaled by
#' the size factor of each cell against the reference clone, median per clone,
#' twice the ratio to the reference clone. The value of a gene is the median of its
#' amplicons.
#'
#' @param counts Matrix of read counts (amplicons x cells).
#' @param clones Clone of each cell (named by cell).
#' @param ref_clone The reference clone (2 copies by construction).
#' @param genes Gene of each amplicon (named by amplicon), or `NULL`.
#' @return A list: `amplicon` (amplicons x clones) and `gene` (genes x clones, or `NULL`).
#' @noRd
validation_cnv_profile <- function(counts, clones, ref_clone, genes = NULL) {
    amplicon <- muffle_conditions(warnings = "null size factor", process_cnv_to_clonal_profile(
        list(filtered_cnv_mtx = counts),
        clones,
        diploid_ref = ref_clone,
        exclude_clone = "small"
    ))
    gene <- NULL
    if (!is.null(genes)) {
        of_amplicon <- genes[rownames(amplicon)]
        keep <- !is.na(of_amplicon)
        gene <- apply(amplicon[keep, , drop = FALSE], 2L, function(x) {
            tapply(x, of_amplicon[keep], stats::median, na.rm = TRUE)
        })
        gene <- matrix(
            gene,
            ncol = ncol(amplicon),
            dimnames = list(sort(unique(of_amplicon[keep])), colnames(amplicon))
        )
    }
    list(amplicon = amplicon, gene = gene)
}

#' Copy-number states: loss, neutral, gain
#'
#' @param ploidy Numeric matrix or vector of copy numbers.
#' @param loss,gain Below `loss` a loss (0), above `gain` a gain (2), neutral (1) between.
#' @return Integer states with the shape of `ploidy` (`NA` stays `NA`).
#' @noRd
validation_cnv_states <- function(ploidy, loss = 1.5, gain = 2.5) {
    states <- ifelse(ploidy < loss, 0L, ifelse(ploidy > gain, 2L, 1L))
    storage.mode(states) <- "integer"
    states
}

#' Agreement of a copy-number profile with a reference profile
#'
#' Only the rows and columns present in both, and the values finite in both, are compared.
#'
#' @param observed,truth Numeric matrices (amplicons or genes x clones).
#' @param loss,gain Limits of the states (see `validation_cnv_states()`).
#' @return A one-row data frame: `n`, `mae`, `rmse`, `max_error`, `pearson`, `spearman`
#'   (`NA` with fewer than 3 values or no variation), `state_agreement` and `state_kappa`.
#' @noRd
validation_cnv_agreement <- function(observed, truth, loss = 1.5, gain = 2.5) {
    rows <- intersect(rownames(observed), rownames(truth))
    columns <- intersect(colnames(observed), colnames(truth))
    o <- as.vector(observed[rows, columns, drop = FALSE])
    t <- as.vector(truth[rows, columns, drop = FALSE])
    keep <- is.finite(o) & is.finite(t)
    o <- o[keep]
    t <- t[keep]
    correlation <- function(method) {
        if (length(o) < 3L || stats::sd(o) == 0 || stats::sd(t) == 0) {
            return(NA_real_)
        }
        stats::cor(o, t, method = method)
    }
    states_o <- validation_cnv_states(o, loss, gain)
    states_t <- validation_cnv_states(t, loss, gain)
    data.frame(
        n = length(o),
        mae = if (length(o) > 0L) mean(abs(o - t)) else NA_real_,
        rmse = if (length(o) > 0L) sqrt(mean((o - t)^2)) else NA_real_,
        max_error = if (length(o) > 0L) max(abs(o - t)) else NA_real_,
        pearson = correlation("pearson"),
        spearman = correlation("spearman"),
        state_agreement = if (length(o) > 0L) mean(states_o == states_t) else NA_real_,
        state_kappa = if (length(o) > 0L) validation_genotype_metrics(states_t, states_o)$kappa else NA_real_
    )
}

#' Copy ratio of genes from segments
#'
#' The value of a gene is the mean of the copy ratios of the segments that overlap it,
#' weighted by the length of the overlap (as DepMap computes its gene-level table).
#'
#' @param segments Data frame: `ProfileID`, `Chromosome`, `Start`, `End`, `SegmentMean`.
#' @param genes Data frame: `symbol`, `chrom`, `start`, `end` (same genome build as the
#'   segments, chromosomes written the same way).
#' @param profiles Profiles to keep (named: the names become the column names).
#' @return A numeric matrix genes x profiles (`NA` where no segment overlaps).
#' @noRd
validation_segment_gene_ratio <- function(segments, genes, profiles) {
    result <- matrix(
        NA_real_,
        nrow(genes),
        length(profiles),
        dimnames = list(genes$symbol, names(profiles))
    )
    for (p in seq_along(profiles)) {
        own <- segments[segments$ProfileID == profiles[[p]], , drop = FALSE]
        for (g in seq_len(nrow(genes))) {
            on_chrom <- own[as.character(own$Chromosome) == as.character(genes$chrom[g]), , drop = FALSE]
            overlap <- pmin(on_chrom$End, genes$end[g]) - pmax(on_chrom$Start, genes$start[g]) + 1
            hit <- overlap > 0 & is.finite(on_chrom$SegmentMean)
            if (any(hit)) {
                result[g, p] <- sum(on_chrom$SegmentMean[hit] * overlap[hit]) / sum(overlap[hit])
            }
        }
    }
    result
}

#' Copy numbers that the CNV tab should find, from published copy ratios
#'
#' The profile of a clone is twice the ratio of its counts to those of the reference
#' clone, after each cell has been scaled by its median ratio over the amplicons. The
#' published copy ratios (relative to the ploidy of each line) give the same quantity:
#' each amplicon takes the ratio of its gene, the ratio of a line to the reference line
#' is divided by its median over the amplicons, and the genes take the median of their
#' amplicons.
#'
#' @param ratio Numeric matrix genes x lines of published copy ratios.
#' @param ref_line The reference line (its column of `ratio`).
#' @param genes Gene of each amplicon of the profile (named by amplicon).
#' @return A numeric matrix genes x lines (the reference line at 2).
#' @noRd
validation_cnv_expected <- function(ratio, ref_line, genes) {
    genes <- genes[!is.na(genes) & genes %in% rownames(ratio)]
    per_amplicon <- ratio[genes, , drop = FALSE] / ratio[genes, ref_line]
    per_amplicon <- sweep(per_amplicon, 2L, apply(per_amplicon, 2L, stats::median, na.rm = TRUE), "/")
    expected <- apply(2 * per_amplicon, 2L, function(x) tapply(x, genes, stats::median, na.rm = TRUE))
    matrix(expected, ncol = ncol(ratio), dimnames = list(sort(unique(genes)), colnames(ratio)))
}

#' Log2 ratios between lines, centred
#'
#' The ratio of two lines does not depend on the reference clone, up to a factor; the
#' log2 ratio of each gene is centred on its median over the genes.
#'
#' @param profile Numeric matrix genes x lines.
#' @param pairs List of pairs of lines, `c(first, second)`.
#' @return A data frame: `pair`, `gene`, `log2_ratio`.
#' @noRd
validation_cnv_pair_ratios <- function(profile, pairs) {
    do.call(rbind, lapply(pairs, function(pair) {
        values <- log2(profile[, pair[[1L]]]) - log2(profile[, pair[[2L]]])
        values[!is.finite(values)] <- NA_real_
        data.frame(
            pair = paste(pair, collapse = "/"),
            gene = rownames(profile),
            log2_ratio = values - stats::median(values, na.rm = TRUE),
            stringsAsFactors = FALSE,
            row.names = NULL
        )
    }))
}

# ---- Patient data: sex, pseudobulk, clones ---------------------------------------------------

#' Sex of the patient from the heterozygous germline calls on chrX
#'
#' @description
#' A male has one X: outside the pseudo-autosomal regions, no germline variant can be
#' heterozygous there. A variant counts as a germline heterozygous variant when at least
#' `min_het_share` of its confident calls are heterozygous (a germline heterozygous SNP is
#' heterozygous in nearly every cell) and the median allele frequency of these calls lies
#' within `het_af` (low-level artefacts are called heterozygous at low frequencies). The
#' autosomes show that such variants are found at all. No such variant on chrX gives a
#' male; at least `min_x_heterozygous` give a female; fewer give no verdict, since one or
#' two variants can be artefacts (a homologous region, a recurrent amplification error).
#'
#' @param gt Integer matrix of genotypes (variants x cells; 0, 1, 2, 3 = missing).
#' @param gq Matrix of genotype qualities (same dimensions).
#' @param af Matrix of allele frequencies in percent (same dimensions).
#' @param chrom,pos Chromosome (with or without `chr`) and position of each variant.
#' @param min_gq Smallest quality of a confident call.
#' @param min_calls Fewest confident calls for a variant to count.
#' @param min_het_share Share of heterozygous calls of a germline heterozygous variant.
#' @param het_af Range of the median allele frequency (percent) of its heterozygous calls.
#' @param par1_end,par2_start Limits of the pseudo-autosomal regions (hg19 by default).
#' @param min_x_heterozygous Fewest germline heterozygous chrX variants for a female.
#' @return A list: `verdict` (`female`, `male` or `undetermined`), `table` (per group chrX
#'   outside the PARs and autosomes: variants counted and germline heterozygous ones) and
#'   `variants` (the germline heterozygous variants found, with their shares).
#' @noRd
validation_infer_sex <- function(
    gt,
    gq,
    af,
    chrom,
    pos,
    min_gq = 30,
    min_calls = 20,
    min_het_share = 0.8,
    het_af = c(30, 70),
    par1_end = 2699520,
    par2_start = 154931043,
    min_x_heterozygous = 3L
) {
    chrom <- sub("^chr", "", as.character(chrom))
    confident <- !is.na(gt) & gt >= 0 & gt <= 2 & !is.na(gq) & gq >= min_gq
    het_call <- confident & gt == 1L
    n_calls <- rowSums(confident)
    n_het <- rowSums(het_call)
    af_het <- af
    af_het[!het_call] <- NA_real_
    median_af <- apply(af_het, 1L, stats::median, na.rm = TRUE)
    counted <- n_calls >= min_calls
    germline_het <- counted & n_het / pmax(n_calls, 1) >= min_het_share &
        is.finite(median_af) & median_af >= het_af[1L] & median_af <= het_af[2L]
    on_x <- chrom == "X" & pos > par1_end & pos < par2_start
    autosome <- chrom %in% as.character(seq_len(22))
    table <- data.frame(
        group = c("chrX outside the PARs", "autosomes"),
        variants_counted = c(sum(counted & on_x), sum(counted & autosome)),
        germline_heterozygous = c(sum(germline_het & on_x), sum(germline_het & autosome))
    )
    verdict <- if (table$germline_heterozygous[2] == 0L || table$variants_counted[1] < 5L) {
        "undetermined"
    } else if (table$germline_heterozygous[1] == 0L) {
        "male"
    } else if (table$germline_heterozygous[1] >= min_x_heterozygous) {
        "female"
    } else {
        "undetermined"
    }
    found <- which(germline_het & (on_x | autosome))
    variants <- data.frame(
        variant = if (is.null(rownames(gt))) as.character(found) else rownames(gt)[found],
        chrom = chrom[found],
        n_calls = as.integer(n_calls[found]),
        het_share = n_het[found] / n_calls[found],
        median_af_het = median_af[found],
        stringsAsFactors = FALSE
    )
    list(verdict = verdict, table = table, variants = variants)
}

#' Pseudobulk allele frequency of variants
#'
#' @description
#' The reads of all the cells are pooled: the allele frequency is the sum of the
#' alternative reads (allele frequency in percent x depth / 100, rounded) over the sum of
#' the depths. The genotypes give the share of mutated cells and the allele frequency
#' expected from them, (HET + 2 HOM) / (2 x genotyped cells).
#'
#' @param af Matrix of allele frequencies in percent (variants x cells).
#' @param dp Matrix of depths (same dimensions).
#' @param ngt Matrix of genotypes (0, 1, 2, 3 = missing; same dimensions).
#' @return A data frame, one row per variant: `variant`, `depth`, `alt_reads`,
#'   `pseudobulk_vaf`, `n_genotyped`, `n_wt`, `n_het`, `n_hom`, `mutated_share`,
#'   `genotype_vaf`.
#' @noRd
validation_pseudobulk_vaf <- function(af, dp, ngt) {
    depth <- dp
    depth[is.na(depth)] <- 0
    alt <- round(af / 100 * depth)
    alt[is.na(alt)] <- 0
    genotyped <- !is.na(ngt) & ngt >= 0 & ngt <= 2
    n_het <- as.integer(rowSums(genotyped & ngt == 1L))
    n_hom <- as.integer(rowSums(genotyped & ngt == 2L))
    n_genotyped <- as.integer(rowSums(genotyped))
    data.frame(
        variant = rownames(af),
        depth = rowSums(depth),
        alt_reads = rowSums(alt),
        pseudobulk_vaf = ifelse(rowSums(depth) > 0, rowSums(alt) / rowSums(depth), NA_real_),
        n_genotyped = n_genotyped,
        n_wt = as.integer(rowSums(genotyped & ngt == 0L)),
        n_het = n_het,
        n_hom = n_hom,
        mutated_share = ifelse(n_genotyped > 0, (n_het + n_hom) / n_genotyped, NA_real_),
        genotype_vaf = ifelse(n_genotyped > 0, (n_het + 2 * n_hom) / (2 * n_genotyped), NA_real_),
        row.names = NULL,
        stringsAsFactors = FALSE
    )
}

#' Allele frequency reconstructed from clones
#'
#' @param clones Clone of each cell (named by cell; `NA` left out).
#' @param genotypes Integer matrix variants x clones of the genotype of each clone.
#' @return A named numeric vector, one value per variant: the sum over the clones of
#'   their share of the cells times their genotype / 2.
#' @noRd
validation_clone_vaf <- function(clones, genotypes) {
    clones <- as.character(clones[!is.na(clones)])
    shares <- table(clones) / length(clones)
    known <- intersect(names(shares), colnames(genotypes))
    shares <- shares[known] / sum(shares[known])
    vaf <- genotypes[, known, drop = FALSE] %*% as.numeric(shares) / 2
    stats::setNames(as.vector(vaf), rownames(genotypes))
}

# ---- Tuning of COMPASS: number of chains and chain length ---------------------------------

#' Scores of the best tree of each chain of a COMPASS run
#'
#' @param prefix Prefix of the output files of the run.
#' @return A data frame (`chain`, `log_score`, `log_likelihood`, `log_prior`,
#'   `selected`), or `NULL` when the run wrote no scores.
#' @noRd
validation_chain_scores <- function(prefix) {
    path <- paste0(prefix, "_chain_scores.tsv")
    if (!file.exists(path)) {
        return(NULL)
    }
    scores <- utils::read.delim(path, stringsAsFactors = FALSE)
    scores$selected <- scores$selected == "yes"
    scores
}

#' Agreement of two COMPASS runs on the same cells
#'
#' The cells that are singlets in both runs are compared: the partition of the cells by
#' imputed genotype signature (adjusted Rand index; node numbers do not matter) and the
#' share of the (cell, variant) genotypes that differ.
#'
#' @param genotype_a,genotype_b Integer matrices variants x cells of the imputed
#'   genotypes (`NA` for a doublet), as `validation_compass_posteriors()` gives them.
#' @return A one-row data frame: `n_cells`, `ari`, `changed_calls`.
#' @noRd
validation_run_agreement <- function(genotype_a, genotype_b) {
    variants <- intersect(rownames(genotype_a), rownames(genotype_b))
    cells <- intersect(colnames(genotype_a), colnames(genotype_b))
    a <- genotype_a[variants, cells, drop = FALSE]
    b <- genotype_b[variants, cells, drop = FALSE]
    singlets <- colSums(is.na(a)) == 0L & colSums(is.na(b)) == 0L
    a <- a[, singlets, drop = FALSE]
    b <- b[, singlets, drop = FALSE]
    if (ncol(a) == 0L) {
        return(data.frame(n_cells = 0L, ari = NA_real_, changed_calls = NA_real_))
    }
    signature_a <- apply(a, 2L, paste, collapse = ",")
    signature_b <- apply(b, 2L, paste, collapse = ",")
    ari <- if (identical(unname(signature_a), unname(signature_b))) {
        1
    } else {
        validation_partition_agreement(signature_a, signature_b)$ari
    }
    data.frame(n_cells = ncol(a), ari = ari, changed_calls = mean(a != b))
}

#' Cheapest configuration of COMPASS on the plateau
#'
#' @description
#' A configuration (number of chains, chain length) is on the plateau when its clones
#' are stable across seeds (median pairwise adjusted Rand index at least `min_ari` and
#' mean share of changed genotypes at most `max_changed_calls`), its accuracy on the
#' hidden genotypes is within `accuracy_tolerance` of the best configuration and the
#' score of its best tree is within `score_relative_tolerance` (relative to the best
#' mean score) of the best configuration; with `max_memory_mb`, its peak memory must also
#' stay within that limit, and with `max_miss`, the chance that every chain of a run misses
#' the best score (`miss_column`, see `validation_chain_convergence()`) too. The choice is the configuration of the plateau with the
#' smallest cost: the chain steps (chains x length) or a measured column such as the
#' median CPU time; in a tie, the smaller peak memory, then the fewer chains.
#'
#' @param summary Data frame, one row per configuration: `chains`, `chain_length`,
#'   `accuracy_mean`, `ari_median`, `changed_calls_mean`, `score_mean`, and the columns
#'   named by `cost` and `memory_column` when they are used.
#' @param min_ari,max_changed_calls,accuracy_tolerance,score_relative_tolerance Limits;
#'   `score_relative_tolerance = NULL` leaves the score out of the plateau.
#' @param cost `"chain_steps"` or the name of a column of `summary` to minimise.
#' @param max_memory_mb Largest peak memory allowed (MB), or `NULL` for no limit.
#' @param memory_column Column of `summary` with the peak memory of a configuration (MB).
#' @param max_miss Largest chance that every chain of a run misses the best score, or
#'   `NULL` for no limit.
#' @param miss_column Column of `summary` with that chance.
#' @return A list: `table` (the summary with `chain_steps`, `cost`, the checks and
#'   `on_plateau`) and `choice` (its row of the chosen configuration, or `NULL` when none
#'   qualifies).
#' @noRd
validation_tuning_choice <- function(
    summary,
    min_ari = 0.99,
    max_changed_calls = 0.005,
    accuracy_tolerance = 0.005,
    score_relative_tolerance = 1e-4,
    cost = "chain_steps",
    max_memory_mb = NULL,
    memory_column = "peak_rss_mb_max",
    max_miss = NULL,
    miss_column = "all_chains_miss_upper"
) {
    summary$chain_steps <- summary$chains * summary$chain_length
    if (!cost %in% names(summary)) {
        stop("The cost column is absent from the summary: ", cost, call. = FALSE)
    }
    summary$cost <- summary[[cost]]
    has_memory <- memory_column %in% names(summary)
    if (!is.null(max_memory_mb) && !has_memory) {
        stop("The memory column is absent from the summary: ", memory_column, call. = FALSE)
    }
    summary$within_memory <- if (is.null(max_memory_mb)) TRUE else summary[[memory_column]] <= max_memory_mb
    if (!is.null(max_miss) && !miss_column %in% names(summary)) {
        stop("The column of the chance of a miss is absent from the summary: ", miss_column, call. = FALSE)
    }
    summary$reliable <- if (is.null(max_miss)) TRUE else summary[[miss_column]] <= max_miss
    best_accuracy <- max(summary$accuracy_mean, na.rm = TRUE)
    summary$stable <- summary$ari_median >= min_ari & summary$changed_calls_mean <= max_changed_calls
    summary$accurate <- summary$accuracy_mean >= best_accuracy - accuracy_tolerance
    summary$best_scoring <- if (is.null(score_relative_tolerance)) {
        TRUE
    } else {
        best_score <- max(summary$score_mean, na.rm = TRUE)
        summary$score_mean >= best_score - abs(best_score) * score_relative_tolerance
    }
    summary$on_plateau <- summary$stable %in% TRUE & summary$accurate %in% TRUE &
        summary$best_scoring %in% TRUE & summary$within_memory %in% TRUE & summary$reliable %in% TRUE
    candidates <- summary[summary$on_plateau, , drop = FALSE]
    memory <- if (has_memory) candidates[[memory_column]] else rep(0, nrow(candidates))
    choice <- if (nrow(candidates) > 0L) {
        candidates[order(candidates$cost, memory, candidates$chains), , drop = FALSE][1L, , drop = FALSE]
    } else {
        NULL
    }
    list(table = summary, choice = choice)
}

#' Share of the COMPASS chains that reach the best score, by chain length
#'
#' @description
#' Chain i of a run has the seed (seed, i), so the runs of one seed and one length share
#' their first chains: each chain is counted once. A chain reaches the best score when
#' the score of its best tree is within `relative_tolerance` x |best| of `best_score`.
#' The chains of different seeds are independent, so the chance that every chain of a
#' run of k chains misses is (1 - p)^k; `miss_upper_<k>` uses the lower bound of the
#' Clopper-Pearson interval of p instead.
#'
#' @param scores Data frame of chain scores of several runs: `chain_length`, `seed`,
#'   `chain`, `log_score`.
#' @param chain_counts Numbers of chains for which the chance of a miss is given.
#' @param best_score Best score; by default the best of `scores`.
#' @param relative_tolerance Tolerance relative to |best_score|.
#' @param level Level of the Clopper-Pearson interval.
#' @return One row per chain length: `chain_length`, `n_chains`, `n_reached`,
#'   `p_reached`, `p_lower`, `p_upper`, then `miss_<k>` and `miss_upper_<k>` for each k.
#' @noRd
validation_chain_convergence <- function(
    scores,
    chain_counts,
    best_score = max(scores$log_score),
    relative_tolerance = 1e-4,
    level = 0.95
) {
    key <- paste(scores$chain_length, scores$seed, scores$chain)
    spread <- tapply(scores$log_score, key, function(x) max(x) - min(x))
    if (any(spread > 1e-6 * abs(best_score))) {
        stop("The score of a chain differs between runs of the same seed and length.", call. = FALSE)
    }
    chains <- scores[!duplicated(key), c("chain_length", "seed", "chain", "log_score")]
    chains$reached <- chains$log_score >= best_score - abs(best_score) * relative_tolerance
    alpha <- (1 - level) / 2
    lengths <- sort(unique(chains$chain_length))
    rows <- lapply(lengths, function(length) {
        reached <- chains$reached[chains$chain_length == length]
        n <- length(reached)
        k <- sum(reached)
        p <- k / n
        lower <- if (k == 0L) 0 else stats::qbeta(alpha, k, n - k + 1)
        upper <- if (k == n) 1 else stats::qbeta(1 - alpha, k + 1, n - k)
        row <- data.frame(
            chain_length = length,
            n_chains = n,
            n_reached = k,
            p_reached = p,
            p_lower = lower,
            p_upper = upper
        )
        for (m in chain_counts) {
            row[[paste0("miss_", m)]] <- (1 - p)^m
            row[[paste0("miss_upper_", m)]] <- (1 - lower)^m
        }
        row
    })
    do.call(rbind, rows)
}

#' Peak memory and times of a process from the output of the time utility
#'
#' @description
#' Reads the output of `/usr/bin/time -l -p` (macOS: maximum resident set size and peak
#' memory footprint in bytes) or of GNU `/usr/bin/time -v` (Linux: maximum resident set
#' size in kilobytes). A decimal comma is accepted. Values that are not found are `NA`.
#'
#' @param lines Character vector, the lines written by the time utility.
#' @return A one-row data frame: `process_elapsed_s`, `process_cpu_s` (user + system),
#'   `peak_rss_mb`, `peak_footprint_mb` (MB = 2^20 bytes).
#' @noRd
validation_parse_time_output <- function(lines) {
    number_after <- function(pattern) {
        hit <- grep(pattern, lines, value = TRUE, perl = TRUE)
        if (length(hit) == 0L) {
            return(NA_real_)
        }
        value <- sub(pattern, "\\1", hit[[1L]], perl = TRUE)
        as.numeric(gsub(",", ".", value, fixed = TRUE))
    }
    clock_after <- function(pattern) {
        hit <- grep(pattern, lines, value = TRUE, perl = TRUE)
        if (length(hit) == 0L) {
            return(NA_real_)
        }
        parts <- as.numeric(strsplit(gsub(",", ".", sub(pattern, "\\1", hit[[1L]], perl = TRUE), fixed = TRUE), ":", fixed = TRUE)[[1L]])
        sum(parts * 60^rev(seq_along(parts) - 1L))
    }
    gnu_rss <- number_after("^\\s*Maximum resident set size \\(kbytes\\):\\s*([0-9]+)\\s*$")
    if (!is.na(gnu_rss)) {
        return(data.frame(
            process_elapsed_s = clock_after("^\\s*Elapsed \\(wall clock\\) time.*\\):\\s*([0-9:.,]+)\\s*$"),
            process_cpu_s = number_after("^\\s*User time \\(seconds\\):\\s*([0-9.,]+)\\s*$") +
                number_after("^\\s*System time \\(seconds\\):\\s*([0-9.,]+)\\s*$"),
            peak_rss_mb = gnu_rss / 1024,
            peak_footprint_mb = NA_real_
        ))
    }
    data.frame(
        process_elapsed_s = number_after("^\\s*real\\s+([0-9.,]+)\\s*$"),
        process_cpu_s = number_after("^\\s*user\\s+([0-9.,]+)\\s*$") + number_after("^\\s*sys\\s+([0-9.,]+)\\s*$"),
        peak_rss_mb = number_after("^\\s*([0-9]+)\\s+maximum resident set size\\s*$") / 2^20,
        peak_footprint_mb = number_after("^\\s*([0-9]+)\\s+peak memory footprint\\s*$") / 2^20
    )
}
