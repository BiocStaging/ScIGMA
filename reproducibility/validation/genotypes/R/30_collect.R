#!/usr/bin/env Rscript
# Pools the tasks of the masking experiment (README.md) into summary tables and figures,
# written in the folder of the tasks. Run from reproducibility/:
#   Rscript validation/genotypes/R/30_collect.R --out=<folder>
# The results are descriptive (exploratory analysis): no test, no p-value.
script_dir <- local({
    file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
    if (length(file_arg) > 0L) dirname(sub("^--file=", "", file_arg[1L])) else "validation/genotypes/R"
})
source(file.path(script_dir, "..", "..", "common", "00_common.R"))

args <- commandArgs(trailingOnly = TRUE)
cfg <- read_validation_config()
out <- output_dir_arg(args)
if (is.null(out) || !dir.exists(out)) {
    stop("Give the folder of the tasks with --out= (or VALIDATION_OUT).", call. = FALSE)
}
suppressPackageStartupMessages(library(ggplot2))

read_tables <- function(prefix) {
    files <- list.files(out, sprintf("^%s_[0-9]+\\.csv$", prefix), full.names = TRUE)
    if (length(files) == 0L) {
        return(NULL)
    }
    tables <- lapply(files, utils::read.csv, stringsAsFactors = FALSE)
    # The tasks without hidden genotypes have no baseline columns
    columns <- unique(unlist(lapply(tables, names)))
    do.call(rbind, lapply(tables, function(x) {
        x[setdiff(columns, names(x))] <- NA
        x[columns]
    }))
}
metrics <- read_tables("metrics")
if (is.null(metrics)) {
    stop("No finished task in ", out, call. = FALSE)
}
summary_runs <- read_tables("summary")
paired <- read_tables("paired")
intervals <- read_tables("intervals")
calls <- read_tables("calls")
grid <- task_grid(cfg)
missing_tasks <- setdiff(grid$task, unique(metrics$task))
if (length(missing_tasks) > 0L) {
    warning(sprintf(
        "%d of %d tasks are not finished (first: %s); the tables cover the others.",
        length(missing_tasks), nrow(grid), paste(utils::head(missing_tasks, 5L), collapse = ", ")
    ), call. = FALSE)
}

# ---- Tables
spread <- function(x) {
    x <- x[!is.na(x)]
    if (length(x) == 0L) {
        return(c(mean = NA_real_, sd = NA_real_, min = NA_real_, max = NA_real_))
    }
    c(mean = mean(x), sd = if (length(x) > 1L) stats::sd(x) else NA_real_, min = min(x), max = max(x))
}
# Balanced accuracy over WT and HET only: a COMPASS node carries no homozygous genotype at a
# heterozygous variant, so native homozygous calls there (often allelic dropout) are never
# predicted and pull the three-class balanced accuracy towards 2/3
metrics$balanced_accuracy_wt_het <- rowMeans(cbind(metrics$recall_wt, metrics$recall_het), na.rm = TRUE)
measures <- c(
    "balanced_accuracy", "balanced_accuracy_wt_het", "accuracy", "macro_f1", "mcc", "kappa", "weighted_kappa",
    "recall_wt", "recall_het", "recall_hom", "coverage"
)
metrics <- merge(
    metrics,
    summary_runs[, c("task", "n_cells", "n_hidden", "missing_share_after", "n_doublets")],
    by = "task"
)
groups <- split(metrics, metrics[, c("population", "fraction", "kind", "method")], drop = TRUE)
summary_metrics <- do.call(rbind, lapply(groups, function(g) {
    values <- lapply(measures, function(measure) {
        s <- spread(g[[measure]])
        stats::setNames(as.list(s), paste(measure, names(s), sep = "_"))
    })
    data.frame(
        population = g$population[1L],
        fraction = g$fraction[1L],
        kind = g$kind[1L],
        method = g$method[1L],
        n_runs = nrow(g),
        n_cells = g$n_cells[1L],
        n_judged_mean = mean(g$n_judged),
        missing_share_after_mean = mean(g$missing_share_after),
        doublet_share_mean = mean(g$n_doublets / g$n_cells),
        do.call(cbind, lapply(values, as.data.frame)),
        stringsAsFactors = FALSE
    )
}))
summary_metrics <- summary_metrics[order(summary_metrics$population, summary_metrics$fraction, summary_metrics$method), ]
utils::write.csv(summary_metrics, file.path(out, "summary_metrics.csv"), row.names = FALSE)

if (!is.null(paired)) {
    bounds <- intervals[startsWith(intervals$statistic, "COMPASS_minus_"), ]
    bounds$baseline <- sub("^COMPASS_minus_", "", bounds$statistic)
    paired <- merge(paired, bounds[, c("task", "baseline", "lower", "upper")], by = c("task", "baseline"), all.x = TRUE)
    groups <- split(paired, paired[, c("population", "fraction", "baseline")], drop = TRUE)
    summary_paired <- do.call(rbind, lapply(groups, function(g) {
        s <- spread(g$difference)
        data.frame(
            population = g$population[1L],
            fraction = g$fraction[1L],
            comparison = paste("COMPASS -", g$baseline[1L]),
            n_runs = nrow(g),
            difference_mean = s[["mean"]],
            difference_sd = s[["sd"]],
            difference_min = s[["min"]],
            difference_max = s[["max"]],
            coverage_mean = mean(g$coverage),
            runs_interval_above_0 = sum(g$lower > 0, na.rm = TRUE),
            runs_interval_below_0 = sum(g$upper < 0, na.rm = TRUE),
            stringsAsFactors = FALSE
        )
    }))
    summary_paired <- summary_paired[order(summary_paired$population, summary_paired$fraction, summary_paired$comparison), ]
    utils::write.csv(summary_paired, file.path(out, "summary_paired.csv"), row.names = FALSE)
    utils::write.csv(
        data.frame(
            population = summary_paired$population,
            fraction = summary_paired$fraction,
            comparison = summary_paired$comparison,
            measure = "balanced accuracy on the hidden genotypes both methods answer",
            kind = "descriptive, no test"
        ),
        file.path(out, "comparisons_log.csv"),
        row.names = FALSE
    )
}

# Per variant and true genotype, pooled over the runs of a fraction: share of the answered
# genotypes that are right
methods <- intersect(c("COMPASS", "B0", "B2", "B3"), names(calls))
per_variant <- do.call(rbind, lapply(methods, function(method) {
    predicted <- calls[[method]]
    judged <- data.frame(
        calls[, c("population", "fraction", "kind", "variant", "truth")],
        n = 1L,
        answered = as.integer(!is.na(predicted)),
        correct = as.integer(!is.na(predicted) & predicted == calls$truth)
    )
    counts <- stats::aggregate(
        cbind(n, answered, correct) ~ population + fraction + kind + variant + truth,
        data = judged,
        FUN = sum
    )
    counts$method <- method
    counts
}))
per_variant$recall <- ifelse(per_variant$answered > 0, per_variant$correct / per_variant$answered, NA_real_)
per_variant <- per_variant[order(per_variant$population, per_variant$method, per_variant$variant, per_variant$truth, per_variant$fraction), ]
utils::write.csv(per_variant, file.path(out, "per_variant.csv"), row.names = FALSE)

# Per line (labels file of validation.yml), pooled over the runs of a fraction: share of the
# answered hidden genotypes that are right, by true genotype and over all of them
labels <- read_cell_labels(cfg)
per_line <- NULL
if (!is.null(labels)) {
    calls$line <- ifelse(is.na(labels[calls$cell]), "absent", labels[calls$cell])
    per_line <- do.call(rbind, lapply(methods, function(method) {
        predicted <- calls[[method]]
        judged <- data.frame(
            calls[, c("population", "fraction", "kind", "line", "truth")],
            n = 1L,
            answered = as.integer(!is.na(predicted)),
            correct = as.integer(!is.na(predicted) & predicted == calls$truth)
        )
        by_truth <- stats::aggregate(
            cbind(n, answered, correct) ~ population + fraction + kind + line + truth,
            data = judged,
            FUN = sum
        )
        overall <- stats::aggregate(
            cbind(n, answered, correct) ~ population + fraction + kind + line,
            data = judged,
            FUN = sum
        )
        overall$truth <- "all"
        counts <- rbind(by_truth, overall[, names(by_truth)])
        counts$method <- method
        counts
    }))
    per_line$share_right <- ifelse(per_line$answered > 0, per_line$correct / per_line$answered, NA_real_)
    per_line$coverage <- per_line$answered / per_line$n
    per_line <- per_line[order(per_line$population, per_line$line, per_line$method, per_line$truth, per_line$fraction), ]
    utils::write.csv(per_line, file.path(out, "per_line.csv"), row.names = FALSE)
}

# ---- Figures (the tables above are their table view)
method_colours <- c(COMPASS = "#257de0", B0 = "#f47230", B2 = "#00b894", B3 = "#f2a600")
method_shapes <- c(COMPASS = 16, B0 = 17, B2 = 15, B3 = 18)
method_labels <- c(
    COMPASS = "COMPASS",
    B0 = "B0 most frequent genotype",
    B2 = "B2 nearest cells",
    B3 = "B3 nearest profile"
)
# The populations in the order of validation.yml (the main analysis first)
cells_of <- tapply(metrics$n_cells, metrics$population, max)
populations <- intersect(unlist(cfg$populations), names(cells_of))
population_names <- c(complete = "Cells with every genotype known", all = "All filtered cells")
population_levels <- sprintf(
    "%s (n = %s)",
    population_names[populations],
    formatC(cells_of[populations], big.mark = ",", format = "d")
)
population_label <- function(population) {
    factor(population_levels[match(population, populations)], levels = population_levels)
}
fraction_breaks <- 100 * as.numeric(unlist(cfg$masking$fractions))
theme_validation <- theme_minimal(base_size = 10) +
    theme(
        panel.grid.minor = element_blank(),
        panel.grid.major = element_line(colour = "#e6e6e6", linewidth = 0.3),
        legend.position = "top",
        legend.title = element_blank(),
        strip.text = element_text(face = "bold")
    )
hidden_runs <- metrics[metrics$kind == "hidden", ]
hidden_runs$population_label <- population_label(hidden_runs$population)
means <- summary_metrics[summary_metrics$kind == "hidden", ]
means$population_label <- population_label(means$population)

accuracy_figure <- function(measure, y_label) {
    ggplot(hidden_runs, aes(100 * fraction, .data[[measure]], colour = method, shape = method)) +
        geom_point(alpha = 0.35, size = 1.2, position = position_jitter(width = 0.6, height = 0, seed = 1)) +
        geom_line(data = means, aes(y = .data[[paste0(measure, "_mean")]]), linewidth = 0.6) +
        geom_point(data = means, aes(y = .data[[paste0(measure, "_mean")]]), size = 2.2) +
        facet_wrap(~population_label) +
        scale_colour_manual(values = method_colours, labels = method_labels, breaks = names(method_colours)) +
        scale_shape_manual(values = method_shapes, labels = method_labels, breaks = names(method_colours)) +
        scale_x_continuous(breaks = fraction_breaks) +
        coord_cartesian(ylim = c(0, 1)) +
        labs(
            x = "Known genotypes hidden (%)",
            y = y_label,
            caption = paste(
                "Points: runs (masks x MCMC seeds); lines: their mean.",
                "Each method is judged on the hidden confident calls it answers (coverage in summary_metrics.csv)."
            )
        ) +
        theme_validation
}
ggsave(
    file.path(out, "balanced_accuracy_vs_fraction.pdf"),
    accuracy_figure("balanced_accuracy", "Balanced accuracy on the hidden genotypes"),
    width = 9, height = 4.5
)
ggsave(
    file.path(out, "balanced_accuracy_wt_het_vs_fraction.pdf"),
    accuracy_figure("balanced_accuracy_wt_het", "Balanced accuracy over WT and HET (hidden genotypes)"),
    width = 9, height = 4.5
)

recall_long <- do.call(rbind, lapply(c("wt", "het", "hom"), function(key) {
    data.frame(
        population_label = means$population_label,
        fraction = means$fraction,
        method = means$method,
        genotype = factor(toupper(key), levels = c("WT", "HET", "HOM")),
        recall = means[[paste0("recall_", key, "_mean")]]
    )
}))
figure_recall <- ggplot(recall_long, aes(100 * fraction, recall, colour = method, shape = method)) +
    geom_line(linewidth = 0.6) +
    geom_point(size = 2) +
    facet_grid(population_label ~ genotype) +
    scale_colour_manual(values = method_colours, labels = method_labels, breaks = names(method_colours)) +
    scale_shape_manual(values = method_shapes, labels = method_labels, breaks = names(method_colours)) +
    scale_x_continuous(breaks = fraction_breaks) +
    coord_cartesian(ylim = c(0, 1)) +
    labs(x = "Known genotypes hidden (%)", y = "Recall of the true genotype (mean of the runs)") +
    theme_validation
ggsave(file.path(out, "recall_by_genotype.pdf"), figure_recall, width = 9, height = 6)

mutants <- per_variant[per_variant$method == "COMPASS" & per_variant$kind == "hidden" & per_variant$truth > 0, ]
if (nrow(mutants) > 0L) {
    mutants$population_label <- population_label(mutants$population)
    mutants$genotype <- c("WT", "HET", "HOM")[mutants$truth + 1L]
    mutants$panel <- paste0(mutants$variant, " (", mutants$genotype, ")")
    figure_variants <- ggplot(mutants, aes(100 * fraction, recall, linetype = population_label, shape = population_label)) +
        geom_line(colour = method_colours[["COMPASS"]], linewidth = 0.6) +
        geom_point(colour = method_colours[["COMPASS"]], size = 2) +
        facet_wrap(~panel) +
        scale_x_continuous(breaks = fraction_breaks) +
        coord_cartesian(ylim = c(0, 1)) +
        labs(
            x = "Known genotypes hidden (%)",
            y = "COMPASS: share of the hidden mutant genotypes found",
            caption = "Pooled over the runs of a fraction; per_variant.csv gives the counts."
        ) +
        theme_validation
    ggsave(file.path(out, "compass_mutants_by_variant.pdf"), figure_variants, width = 9, height = 6)
}
if (!is.null(per_line)) {
    by_line <- per_line[per_line$kind == "hidden" & per_line$truth == "all", ]
    line_order <- c(names(cfg$cnv$lines), unlist(cfg$labels$exclude), "absent")
    by_line$line <- factor(by_line$line, levels = c(line_order, setdiff(unique(by_line$line), line_order)))
    by_line <- by_line[!is.na(by_line$line), ]
    by_line$line_label <- sprintf("%s", by_line$line)
    figure_lines <- ggplot(by_line, aes(100 * fraction, share_right, colour = method, shape = method)) +
        geom_line(linewidth = 0.6) +
        geom_point(size = 2) +
        facet_wrap(~line, nrow = 2L) +
        scale_colour_manual(values = method_colours, labels = method_labels, breaks = names(method_colours)) +
        scale_shape_manual(values = method_shapes, labels = method_labels, breaks = names(method_colours)) +
        scale_x_continuous(breaks = fraction_breaks) +
        coord_cartesian(ylim = c(0, 1)) +
        labs(
            x = "Known genotypes hidden (%)",
            y = "Hidden genotypes found (share of those answered)",
            caption = "Lines from the labels file; pooled over the runs of a fraction; per_line.csv gives the counts and the coverage."
        ) +
        theme_validation
    ggsave(file.path(out, "accuracy_by_line.pdf"), figure_lines, width = 10, height = 6)
}
message("Tables and figures written to ", out)
