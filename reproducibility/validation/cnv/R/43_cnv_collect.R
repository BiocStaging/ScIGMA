#!/usr/bin/env Rscript
# Tables and figures of the copy number of the clones (README.md, "Copy number"): robustness to
# hidden counts (41_cnv_masking.R) and agreement of the profile of the full data with the copy
# numbers expected from DepMap (42_cnv_reference.R), with a bootstrap of the cells of each line.
# Descriptive (exploratory analysis). Run from reproducibility/:
#   Rscript validation/cnv/R/43_cnv_collect.R --out=<folder>
script_dir <- local({
    file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
    if (length(file_arg) > 0L) dirname(sub("^--file=", "", file_arg[1L])) else "validation/cnv/R"
})
source(file.path(script_dir, "..", "..", "common", "00_common.R"))

args <- commandArgs(trailingOnly = TRUE)
cfg <- read_validation_config()
out <- output_dir_arg(args)
needed <- c("cnv_inputs.rds", "cnv_masking_summary.csv", "cnv_masking_runs.csv")
if (is.null(out) || !all(file.exists(file.path(out, needed)))) {
    stop("Give a folder where 40 and 41 have run, with --out=.", call. = FALSE)
}
# Without published copy numbers (a patient), only the robustness is collected
has_reference <- file.exists(file.path(out, "cnv_reference.csv"))
load_scigma()
suppressPackageStartupMessages(library(ggplot2))
prepared <- readRDS(file.path(out, "cnv_inputs.rds"))
cnv <- cfg$cnv
states <- cnv$states
ref_line <- prepared$ref_line
lines <- setdiff(sort(unique(as.character(prepared$clones))), ref_line)
if (!is.null(cnv$lines)) {
    lines <- intersect(names(cnv$lines), lines)
}
pairs <- if (length(lines) >= 2L) utils::combn(lines, 2L, simplify = FALSE) else list()

if (has_reference) {
# ---- Agreement with DepMap (the full data)
reference <- utils::read.csv(file.path(out, "cnv_reference.csv"), stringsAsFactors = FALSE)
expected <- with(reference, tapply(expected_ploidy, list(gene, line), mean))
observed <- prepared$full$gene
genes <- intersect(rownames(observed), rownames(expected))
accuracy_of <- function(observed) {
    rows <- lapply(c("all", lines), function(line) {
        columns <- if (identical(line, "all")) lines else line
        a <- v("validation_cnv_agreement")(
            observed[genes, columns, drop = FALSE],
            expected[genes, columns, drop = FALSE],
            loss = states$loss,
            gain = states$gain
        )
        o <- log2(as.vector(observed[genes, columns]))
        e <- log2(as.vector(expected[genes, columns]))
        keep <- is.finite(o) & is.finite(e)
        a$pearson_log2 <- if (sum(keep) >= 3L) stats::cor(o[keep], e[keep]) else NA_real_
        cbind(line = line, a)
    })
    do.call(rbind, rows)
}
pair_agreement_of <- function(observed) {
    o <- v("validation_cnv_pair_ratios")(observed[genes, , drop = FALSE], pairs)
    e <- v("validation_cnv_pair_ratios")(expected[genes, , drop = FALSE], pairs)
    merged <- merge(o, e, by = c("pair", "gene"), suffixes = c("_scigma", "_depmap"))
    merged <- merged[is.finite(merged$log2_ratio_scigma) & is.finite(merged$log2_ratio_depmap), ]
    # One row per pair, even without values: the bootstrap needs a statistic of fixed length
    rows <- lapply(c("all", vapply(pairs, paste, character(1L), collapse = "/")), function(pair) {
        m <- if (identical(pair, "all")) merged else merged[merged$pair == pair, ]
        data.frame(
            pair = pair,
            n = nrow(m),
            pearson = if (nrow(m) >= 3L) stats::cor(m$log2_ratio_scigma, m$log2_ratio_depmap) else NA_real_,
            spearman = if (nrow(m) >= 3L) stats::cor(m$log2_ratio_scigma, m$log2_ratio_depmap, method = "spearman") else NA_real_,
            mae_log2 = if (nrow(m) > 0L) mean(abs(m$log2_ratio_scigma - m$log2_ratio_depmap)) else NA_real_
        )
    })
    list(table = do.call(rbind, rows), values = merged)
}
accuracy <- accuracy_of(observed)
pair_agreement <- pair_agreement_of(observed)

# Bootstrap of the cells inside each line (the reference line included): the profile is
# computed again on every resample; a cell drawn twice gets a new name
cells <- names(prepared$clones)
statistic <- function(sampled) {
    renamed <- make.unique(sampled)
    counts <- prepared$counts[, sampled, drop = FALSE]
    colnames(counts) <- renamed
    clones <- stats::setNames(prepared$clones[sampled], renamed)
    profile <- v("validation_cnv_profile")(counts, clones, ref_line, prepared$genes)$gene
    a <- accuracy_of(profile)
    p <- pair_agreement_of(profile)$table
    c(
        stats::setNames(a$spearman, paste0("spearman_", a$line)),
        stats::setNames(a$mae, paste0("mae_", a$line)),
        stats::setNames(a$state_kappa, paste0("state_kappa_", a$line)),
        stats::setNames(p$spearman, paste0("pair_spearman_", p$pair))
    )
}
message("Bootstrap of the cells (", cnv$bootstrap$replicates, " resamples)...")
intervals <- v("validation_bootstrap")(
    cells,
    prepared$clones[cells],
    statistic,
    replicates = as.integer(cnv$bootstrap$replicates),
    seed = as.integer(cnv$bootstrap$seed)
)
utils::write.csv(accuracy, file.path(out, "cnv_accuracy.csv"), row.names = FALSE)
utils::write.csv(pair_agreement$table, file.path(out, "cnv_accuracy_pairs.csv"), row.names = FALSE)
utils::write.csv(pair_agreement$values, file.path(out, "cnv_pair_ratios.csv"), row.names = FALSE)
utils::write.csv(intervals, file.path(out, "cnv_accuracy_intervals.csv"), row.names = FALSE)
comparisons <- rbind(
    data.frame(comparison = paste("ScIGMA vs DepMap, line", accuracy$line), measure = "copy number by gene (MAE, correlations, states)"),
    data.frame(comparison = paste("ScIGMA vs DepMap, ratio", pair_agreement$table$pair), measure = "centred log2 ratio between lines"),
    data.frame(comparison = "masked vs full data, every scheme, fraction, level and line", measure = "copy number (MAE, correlations, states)")
)
comparisons$kind <- "descriptive, no test"
utils::write.csv(comparisons, file.path(out, "cnv_comparisons_log.csv"), row.names = FALSE)

}

# ---- Figures (the tables above are their table view)
palette <- c("#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647")
# More clones than categorical colours: every clone in light grey, their mean in colour
many_clones <- length(lines) > length(palette)
line_colours <- stats::setNames(palette[seq_len(min(length(lines), length(palette)))], lines[seq_len(min(length(lines), length(palette)))])
line_shapes <- stats::setNames(rep(c(16, 17, 15, 18), length.out = length(lines)), lines)
theme_validation <- theme_minimal(base_size = 10) +
    theme(
        panel.grid.minor = element_blank(),
        panel.grid.major = element_line(colour = "#e6e6e6", linewidth = 0.3),
        legend.position = "top",
        legend.title = element_blank(),
        strip.text = element_text(face = "bold")
    )
scheme_names <- c(entries = "Amplicon counts hidden", cells = "Cells removed from each clone")
fraction_breaks <- 100 * as.numeric(unlist(cnv$masking$fractions))

runs <- utils::read.csv(file.path(out, "cnv_masking_runs.csv"), stringsAsFactors = FALSE)
runs <- runs[runs$level == "gene" & runs$line %in% lines, ]
runs$scheme_label <- factor(scheme_names[runs$scheme], levels = scheme_names)
means <- stats::aggregate(cbind(mae, state_agreement) ~ scheme_label + fraction + line, data = runs, FUN = mean)
all_runs <- utils::read.csv(file.path(out, "cnv_masking_runs.csv"), stringsAsFactors = FALSE)
all_runs <- all_runs[all_runs$level == "gene" & all_runs$line == "all", ]
all_runs$scheme_label <- factor(scheme_names[all_runs$scheme], levels = scheme_names)
all_means <- stats::aggregate(cbind(mae, state_agreement) ~ scheme_label + fraction, data = all_runs, FUN = mean)
for (measure in c("mae", "state_agreement")) {
    label <- c(mae = "Mean absolute error of the copy number by gene", state_agreement = "Genes in the same state as with the full data")[[measure]]
    figure <- if (many_clones) {
        ggplot(means, aes(100 * fraction, .data[[measure]], group = line)) +
            geom_line(colour = "#c8c8c8", linewidth = 0.4) +
            geom_line(data = all_means, aes(group = 1), colour = palette[[1L]], linewidth = 0.9) +
            geom_point(data = all_means, aes(group = 1), colour = palette[[1L]], size = 2) +
            facet_wrap(~scheme_label)
    } else {
        ggplot(runs, aes(100 * fraction, .data[[measure]], colour = line, shape = line)) +
            geom_point(alpha = 0.3, size = 1.1, position = position_jitter(width = 0.6, height = 0, seed = 1)) +
            geom_line(data = means, linewidth = 0.6) +
            geom_point(data = means, size = 2) +
            facet_wrap(~scheme_label) +
            scale_colour_manual(values = line_colours, breaks = lines) +
            scale_shape_manual(values = line_shapes, breaks = lines)
    }
    figure <- figure +
        scale_x_continuous(breaks = fraction_breaks) +
        labs(
            x = "Share hidden (%)",
            y = label,
            caption = if (many_clones) {
                sprintf(
                    "Reference: the profile of the full data, against %s. Grey: each of the %d clones (mean of %d seeds); blue: all the clones.",
                    ref_line, length(lines), length(unlist(cnv$masking$seeds))
                )
            } else {
                sprintf(
                    "Reference: the profile of the full data, against %s. Points: runs (%d seeds); lines: their mean.",
                    ref_line, length(unlist(cnv$masking$seeds))
                )
            }
        ) +
        theme_validation
    if (identical(measure, "state_agreement")) {
        figure <- figure + coord_cartesian(ylim = c(0, 1))
    }
    ggsave(file.path(out, sprintf("cnv_masking_%s.pdf", measure)), figure, width = 9, height = 4.5)
}

if (has_reference) {
points <- data.frame(
    gene = rep(genes, length(lines)),
    line = rep(lines, each = length(genes)),
    observed = as.vector(observed[genes, lines]),
    expected = as.vector(expected[genes, lines])
)
copy_breaks <- c(1, 1.5, 2, 2.5, 3, 4)
points$discordant <- v("validation_cnv_states")(points$observed, states$loss, states$gain) !=
    v("validation_cnv_states")(points$expected, states$loss, states$gain)
figure_accuracy <- ggplot(points, aes(expected, observed, colour = line, shape = line)) +
    geom_abline(slope = 1, intercept = 0, colour = "#9c9c9c", linewidth = 0.4) +
    geom_hline(yintercept = c(states$loss, states$gain), colour = "#d0d0d0", linetype = "dashed", linewidth = 0.3) +
    geom_vline(xintercept = c(states$loss, states$gain), colour = "#d0d0d0", linetype = "dashed", linewidth = 0.3) +
    geom_point(size = 2) +
    ggrepel::geom_text_repel(
        data = points[points$discordant %in% TRUE, ],
        aes(label = gene),
        size = 2.6, colour = "#333333", seed = 1, min.segment.length = 0.2, show.legend = FALSE
    ) +
    scale_x_continuous(trans = "log2", breaks = copy_breaks) +
    scale_y_continuous(trans = "log2", breaks = copy_breaks) +
    scale_colour_manual(values = line_colours, breaks = lines) +
    scale_shape_manual(values = line_shapes, breaks = lines) +
    labs(
        x = sprintf("Copy number expected from DepMap (%s as reference, log2 scale)", ref_line),
        y = "Copy number found by ScIGMA (log2 scale)",
        caption = "One point per gene and line; labelled: genes in another state (loss < 1.5 < neutral < 2.5 < gain)."
    ) +
    theme_validation
ggsave(file.path(out, "cnv_accuracy_depmap.pdf"), figure_accuracy, width = 6.5, height = 6)

figure_pairs <- ggplot(pair_agreement$values, aes(log2_ratio_depmap, log2_ratio_scigma)) +
    geom_abline(slope = 1, intercept = 0, colour = "#9c9c9c", linewidth = 0.4) +
    geom_point(colour = "#257de0", size = 1.8) +
    facet_wrap(~pair) +
    labs(
        x = "DepMap: log2 ratio between the two lines (centred)",
        y = "ScIGMA: log2 ratio between the two lines (centred)",
        caption = "Ratios between lines do not depend on the reference line; one point per gene."
    ) +
    theme_validation
ggsave(file.path(out, "cnv_accuracy_pairs.pdf"), figure_pairs, width = 9, height = 3.8)
}
message("Tables and figures written to ", out)
