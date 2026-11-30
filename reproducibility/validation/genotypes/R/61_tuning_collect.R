#!/usr/bin/env Rscript
# Collects the tuning grid of COMPASS (README.md, "Tuning"): per configuration (chains, chain
# length) the accuracy on the hidden genotypes, the agreement between the runs of different
# seeds, the agreement with the best-scoring run, the scores of the chains and the run time;
# then the choice rule fixed in the configuration (`tuning.plateau`): the configuration with
# the fewest chain steps whose results are on the plateau. Run from reproducibility/:
#   Rscript validation/genotypes/R/61_tuning_collect.R --out=<folder> [--config=<file>]
script_dir <- local({
    file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
    if (length(file_arg) > 0L) dirname(sub("^--file=", "", file_arg[1L])) else "validation/genotypes/R"
})
source(file.path(script_dir, "..", "..", "common", "00_common.R"))

args <- commandArgs(trailingOnly = TRUE)
cfg <- read_validation_config()
out <- output_dir_arg(args)
if (is.null(out) || !dir.exists(out)) {
    stop("Give the folder of the runs with --out=.", call. = FALSE)
}
load_scigma()
suppressPackageStartupMessages(library(ggplot2))

read_tables <- function(pattern) {
    files <- list.files(out, pattern, full.names = TRUE)
    if (length(files) == 0L) {
        return(NULL)
    }
    tables <- lapply(files, utils::read.csv, stringsAsFactors = FALSE)
    # Runs made with different versions of the package can have different columns: missing ones are NA
    columns <- unique(unlist(lapply(tables, names)))
    do.call(rbind, lapply(tables, function(x) {
        x[setdiff(columns, names(x))] <- NA
        x[columns]
    }))
}
runs <- read_tables("^tuning_metrics_[0-9]+\\.csv$")
if (is.null(runs)) {
    stop("No finished run in ", out, call. = FALSE)
}
runs <- runs[runs$method == "COMPASS", ]
grid <- tuning_grid(cfg)
# Runs compared by their parameters (a merged folder, 62_tuning_merge.R, numbers its runs otherwise)
run_key <- function(x) paste(x$chains, x$chain_length, x$seed)
missing_runs <- setdiff(run_key(grid), run_key(runs))
if (length(missing_runs) > 0L) {
    warning(sprintf("%d of %d runs are not finished; the tables cover the others.", length(missing_runs), nrow(grid)), call. = FALSE)
}
scores <- read_tables("^tuning_scores_[0-9]+\\.csv$")
if (!is.null(scores)) {
    selected <- scores[scores$selected %in% c(TRUE, "TRUE"), c("task", "log_score")]
    spread <- stats::aggregate(log_score ~ task, data = scores, FUN = function(x) max(x) - min(x))
    names(spread)[2] <- "chain_score_spread"
    runs <- merge(runs, selected, by = "task", all.x = TRUE)
    runs <- merge(runs, spread, by = "task", all.x = TRUE)
} else {
    runs$log_score <- NA_real_
    runs$chain_score_spread <- NA_real_
}
# Measures added after the runs (63_tuning_rescore.R): where a run has them, they fill or replace the
# column of the same name (runs made later have these columns in their metrics already)
extra <- read_tables("^tuning_extra_[0-9]+\\.csv$")
if (!is.null(extra)) {
    from_extra <- match(runs$task, extra$task)
    for (column in setdiff(names(extra), "task")) {
        values <- extra[[column]][from_extra]
        runs[[column]] <- if (column %in% names(runs)) ifelse(is.na(values), runs[[column]], values) else values
    }
}
genotypes_of <- function(task) readRDS(file.path(out, sprintf("tuning_genotypes_%s.rds", task_label(task))))

# ---- Agreement between the seeds of a configuration, and with the best-scoring run
configs <- unique(runs[, c("chains", "chain_length")])
pairs <- do.call(rbind, lapply(seq_len(nrow(configs)), function(i) {
    tasks <- sort(runs$task[runs$chains == configs$chains[i] & runs$chain_length == configs$chain_length[i]])
    if (length(tasks) < 2L) {
        return(NULL)
    }
    combos <- utils::combn(tasks, 2L)
    do.call(rbind, lapply(seq_len(ncol(combos)), function(j) {
        cbind(
            chains = configs$chains[i], chain_length = configs$chain_length[i],
            task_a = combos[1L, j], task_b = combos[2L, j],
            v("validation_run_agreement")(genotypes_of(combos[1L, j]), genotypes_of(combos[2L, j]))
        )
    }))
}))
best_task <- if (all(is.na(runs$log_score))) NA_integer_ else runs$task[which.max(runs$log_score)]
if (!is.na(best_task)) {
    best <- genotypes_of(best_task)
    to_best <- do.call(rbind, lapply(runs$task, function(task) {
        cbind(task = task, v("validation_run_agreement")(genotypes_of(task), best)[, c("ari", "changed_calls")])
    }))
    names(to_best) <- c("task", "ari_to_best", "changed_calls_to_best")
    runs <- merge(runs, to_best, by = "task")
}
utils::write.csv(runs, file.path(out, "tuning_runs.csv"), row.names = FALSE)
if (!is.null(pairs)) {
    utils::write.csv(pairs, file.path(out, "tuning_seed_pairs.csv"), row.names = FALSE)
}

# ---- Share of the chains that reach the best score, each chain counted once (added after the
# runs of the cell lines; part of the rule only with `tuning.plateau.max_miss`)
plateau <- cfg$tuning$plateau
# Tolerance of "reaching the best score": the one of the rule, else 1e-4 (the table is descriptive)
score_tolerance <- if (is.null(plateau$score_relative_tolerance)) 1e-4 else plateau$score_relative_tolerance
convergence <- NULL
if (!is.null(scores)) {
    convergence <- v("validation_chain_convergence")(
        scores,
        chain_counts = sort(unique(grid$chains)),
        relative_tolerance = score_tolerance
    )
    utils::write.csv(convergence, file.path(out, "tuning_chain_convergence.csv"), row.names = FALSE)
}

# ---- One row per configuration, and the choice
median_of <- function(r, column) {
    if (is.null(r[[column]]) || all(is.na(r[[column]]))) NA_real_ else stats::median(r[[column]], na.rm = TRUE)
}
range_of <- function(r, column) {
    if (is.null(r[[column]]) || all(is.na(r[[column]]))) c(NA_real_, NA_real_) else range(r[[column]], na.rm = TRUE)
}
summary <- do.call(rbind, lapply(seq_len(nrow(configs)), function(i) {
    r <- runs[runs$chains == configs$chains[i] & runs$chain_length == configs$chain_length[i], ]
    p <- if (is.null(pairs)) NULL else pairs[pairs$chains == configs$chains[i] & pairs$chain_length == configs$chain_length[i], ]
    data.frame(
        chains = configs$chains[i],
        chain_length = configs$chain_length[i],
        n_runs = nrow(r),
        accuracy_mean = mean(r$balanced_accuracy_wt_het),
        accuracy_sd = if (nrow(r) > 1L) stats::sd(r$balanced_accuracy_wt_het) else NA_real_,
        balanced_accuracy_3_classes = mean(r$balanced_accuracy),
        f1_wt_het_mean = if (is.null(r$f1_wt_het)) NA_real_ else mean(r$f1_wt_het),
        ari_median = if (is.null(p) || nrow(p) == 0L) NA_real_ else stats::median(p$ari),
        ari_min = if (is.null(p) || nrow(p) == 0L) NA_real_ else min(p$ari),
        changed_calls_mean = if (is.null(p) || nrow(p) == 0L) NA_real_ else mean(p$changed_calls),
        changed_calls_max = if (is.null(p) || nrow(p) == 0L) NA_real_ else max(p$changed_calls),
        score_mean = mean(r$log_score),
        score_sd = if (nrow(r) > 1L) stats::sd(r$log_score) else NA_real_,
        chain_score_spread_mean = mean(r$chain_score_spread),
        ari_to_best_mean = if (is.null(r$ari_to_best)) NA_real_ else mean(r$ari_to_best),
        changed_calls_to_best_mean = if (is.null(r$changed_calls_to_best)) NA_real_ else mean(r$changed_calls_to_best),
        seconds_mean = mean(r$seconds),
        # Time and memory of COMPASS in its own process (NA for runs made before they were measured)
        cpu_s_median = median_of(r, "compass_cpu_s"),
        cpu_s_min = range_of(r, "compass_cpu_s")[1L],
        cpu_s_max = range_of(r, "compass_cpu_s")[2L],
        elapsed_s_median = median_of(r, "compass_elapsed_s"),
        cpu_s_per_chain_step = median_of(r, "compass_cpu_s") / (configs$chains[i] * configs$chain_length[i]),
        peak_rss_mb_median = median_of(r, "peak_rss_mb"),
        peak_rss_mb_max = range_of(r, "peak_rss_mb")[2L],
        compass_rss_mb_median = median_of(r, "compass_rss_mb"),
        baseline_rss_mb_median = median_of(r, "baseline_rss_mb"),
        peak_footprint_mb_max = range_of(r, "peak_footprint_mb")[2L],
        jobs = if (is.null(r$jobs) || all(is.na(r$jobs))) NA_integer_ else max(r$jobs, na.rm = TRUE)
    )
}))
# Chance that every chain of a configuration misses the best score (and its upper bound)
miss_of <- function(column) {
    if (is.null(convergence)) {
        return(rep(NA_real_, nrow(summary)))
    }
    vapply(seq_len(nrow(summary)), function(i) {
        row <- convergence[convergence$chain_length == summary$chain_length[i], ]
        if (nrow(row) == 0L) NA_real_ else row[[paste0(column, summary$chains[i])]]
    }, numeric(1))
}
summary$all_chains_miss <- miss_of("miss_")
summary$all_chains_miss_upper <- miss_of("miss_upper_")
decision <- v("validation_tuning_choice")(
    summary,
    min_ari = plateau$min_ari,
    max_changed_calls = plateau$max_changed_calls,
    accuracy_tolerance = plateau$accuracy_tolerance,
    score_relative_tolerance = plateau$score_relative_tolerance,
    cost = if (is.null(plateau$cost)) "chain_steps" else plateau$cost,
    max_memory_mb = plateau$max_memory_mb,
    memory_column = "peak_rss_mb_max",
    max_miss = plateau$max_miss,
    miss_column = "all_chains_miss_upper"
)
table <- decision$table
best_score <- max(table$score_mean, na.rm = TRUE)
table$score_gap_relative <- (best_score - table$score_mean) / abs(best_score)
table <- table[order(table$chains, table$chain_length), ]
utils::write.csv(table, file.path(out, "tuning_summary.csv"), row.names = FALSE)
choice <- decision$choice
writeLines(
    c(
        sprintf(
            "Rule (`tuning.plateau` of the configuration): smallest %s, then smallest peak memory, then fewest chains, among the configurations with median ARI between seeds >= %s, mean share of changed genotypes <= %s, accuracy on the hidden genotypes (balanced over WT and HET) >= best - %s%s.",
            if (is.null(plateau$cost)) "chain_steps" else plateau$cost,
            plateau$min_ari, plateau$max_changed_calls, plateau$accuracy_tolerance,
            paste0(
                if (is.null(plateau$score_relative_tolerance)) "" else sprintf(", mean best-tree score >= best - %s x |best|", plateau$score_relative_tolerance),
                if (is.null(plateau$max_memory_mb)) "" else sprintf(", peak memory of the process <= %s MB", plateau$max_memory_mb),
                if (is.null(plateau$max_miss)) "" else sprintf(", upper chance that every chain misses the best score <= %s", plateau$max_miss)
            )
        ),
        if (is.null(choice)) {
            "No configuration meets every condition: see tuning_summary.csv."
        } else {
            sprintf(
                "Choice: %d chains x %d steps (%d chain steps; COMPASS median %.1f s CPU, %.1f s elapsed; peak memory of the process %.0f MB, of which %.0f MB for COMPASS; accuracy %.3f; median ARI %.3f; changed genotypes %.4f).",
                choice$chains, choice$chain_length, choice$chain_steps, choice$cpu_s_median, choice$elapsed_s_median,
                choice$peak_rss_mb_max, choice$compass_rss_mb_median,
                choice$accuracy_mean, choice$ari_median, choice$changed_calls_mean
            )
        },
        sprintf("Runs: %d of %d; best-scoring run: %s.", nrow(runs), nrow(grid), best_task),
        if (!is.null(convergence)) {
            c(
                "",
                "Chains that reach the best score within the score tolerance, each chain counted once, by length (added after the runs of the cell lines; in the rule only with max_miss):",
                sprintf(
                    "  %d steps: %d of %d (%.2f, 95%% interval %.2f-%.2f)",
                    convergence$chain_length, convergence$n_reached, convergence$n_chains,
                    convergence$p_reached, convergence$p_lower, convergence$p_upper
                ),
                if (!is.null(choice)) {
                    chosen <- table[table$chains == choice$chains & table$chain_length == choice$chain_length, ]
                    sprintf(
                        "Chance that every chain of the choice misses the best score: %.2g (upper bound %.2g).",
                        chosen$all_chains_miss, chosen$all_chains_miss_upper
                    )
                }
            )
        }
    ),
    file.path(out, "tuning_choice.txt")
)

# ---- Figures (tuning_summary.csv is their table view)
chain_levels <- sort(unique(table$chains))
chain_colours <- stats::setNames(c("#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647")[seq_along(chain_levels)], chain_levels)
theme_tuning <- theme_minimal(base_size = 10) +
    theme(panel.grid.minor = element_blank(), legend.position = "top", strip.text = element_text(face = "bold"))
table$chains_label <- factor(paste(table$chains, "chains"), levels = paste(chain_levels, "chains"))
table$is_choice <- !is.null(choice) & table$chains == (if (is.null(choice)) NA else choice$chains) &
    table$chain_length == (if (is.null(choice)) NA else choice$chain_length)
measures <- c(
    accuracy_mean = "Accuracy on the hidden genotypes (balanced over WT and HET)",
    ari_median = "Median ARI between the runs of different seeds",
    changed_calls_mean = "Mean share of genotypes that change between seeds",
    score_gap_relative = "Gap of the mean best-tree score to the best (relative)",
    cpu_s_median = "Median CPU time of COMPASS (s)",
    elapsed_s_median = "Median elapsed time of COMPASS (s)",
    peak_rss_mb_max = "Peak memory of the COMPASS process, largest over the seeds (MB)",
    compass_rss_mb_median = "Memory added by COMPASS to its process, median (MB)"
)
measures <- measures[vapply(names(measures), function(m) any(!is.na(table[[m]])), logical(1))]
# Whole numbers from 100 up (times, memory), three significant digits below
cell_label <- function(value) {
    ifelse(is.na(value), "", ifelse(abs(value) >= 100, sprintf("%.0f", value), formatC(value, digits = 3, format = "g")))
}
grDevices::pdf(file.path(out, "tuning_heatmaps.pdf"), width = 8, height = 4.2)
for (measure in names(measures)) {
    shown <- table
    shown$value <- shown[[measure]]
    figure <- ggplot(shown, aes(factor(chain_length), factor(chains), fill = value)) +
        geom_tile(colour = "white", linewidth = 0.8) +
        geom_tile(data = shown[shown$on_plateau %in% TRUE, ], fill = NA, colour = "#333333", linewidth = 0.6) +
        geom_text(aes(label = cell_label(value), fontface = ifelse(is_choice, "bold", "plain")), size = 2.8) +
        scale_fill_gradient(low = "#cce3fd", high = "#1b64be", na.value = "#f0f0f0") +
        labs(
            x = "Chain length (steps)", y = "Chains", fill = NULL, title = measures[[measure]],
            caption = "Outlined: configurations on the plateau; bold: the choice."
        ) +
        theme_tuning +
        theme(legend.position = "right", panel.grid = element_blank())
    print(figure)
}
grDevices::dev.off()

grDevices::pdf(file.path(out, "tuning_frontier.pdf"), width = 7, height = 4.5)
for (measure in intersect(c("accuracy_mean", "ari_median", "score_gap_relative", "cpu_s_median", "peak_rss_mb_max"), names(measures))) {
    figure <- ggplot(table, aes(chain_steps, .data[[measure]], colour = factor(chains), shape = factor(chains))) +
        geom_line(aes(group = chains), linewidth = 0.6) +
        geom_point(size = 2.2) +
        geom_point(data = table[table$is_choice, ], size = 5, shape = 1, colour = "#333333", show.legend = FALSE) +
        scale_x_log10() +
        scale_colour_manual(values = chain_colours, name = "Chains") +
        scale_shape_manual(values = rep(c(16, 17, 15, 18), length.out = length(chain_levels)), name = "Chains") +
        labs(x = "Chain steps (chains x length, log scale)", y = measures[[measure]], caption = "Circled: the choice.") +
        theme_tuning
    print(figure)
}
# Time against memory: the configurations of the plateau and the choice
if (all(c("cpu_s_median", "peak_rss_mb_max") %in% names(measures))) {
    figure <- ggplot(table, aes(cpu_s_median, peak_rss_mb_max, colour = factor(chains), shape = factor(chains))) +
        geom_point(aes(alpha = on_plateau), size = 2.4) +
        geom_point(data = table[table$is_choice, ], size = 5, shape = 1, colour = "#333333", show.legend = FALSE) +
        geom_text(aes(label = chain_length), size = 2.4, vjust = -1, colour = "#4a4a4a", show.legend = FALSE) +
        scale_x_log10() +
        scale_alpha_manual(values = c(`FALSE` = 0.35, `TRUE` = 1), name = "On the plateau") +
        scale_colour_manual(values = chain_colours, name = "Chains") +
        scale_shape_manual(values = rep(c(16, 17, 15, 18), length.out = length(chain_levels)), name = "Chains") +
        labs(
            x = "Median CPU time of COMPASS (s, log scale)", y = "Peak memory of the COMPASS process (MB)",
            caption = "Labels: chain length; circled: the choice."
        ) +
        theme_tuning
    print(figure)
}
if (!is.null(convergence)) {
    figure <- ggplot(convergence, aes(chain_length, p_reached)) +
        geom_errorbar(aes(ymin = p_lower, ymax = p_upper), width = 0.04, colour = "#898781") +
        geom_line(colour = "#257de0", linewidth = 0.6) +
        geom_point(colour = "#257de0", size = 2.2) +
        geom_text(aes(label = sprintf("%d/%d", n_reached, n_chains)), vjust = -1.1, size = 2.8, colour = "#4a4a4a") +
        scale_x_log10(breaks = convergence$chain_length) +
        scale_y_continuous(limits = c(0, 1.08), breaks = seq(0, 1, 0.25)) +
        labs(
            x = "Chain length (steps, log scale)", y = "Share of the chains that reach the best score",
            caption = "Each chain counted once; bars: 95% Clopper-Pearson intervals."
        ) +
        theme_tuning
    print(figure)
}
grDevices::dev.off()

# ---- Each configuration (chains x length): mean CPU time of COMPASS against mean peak memory over
# its seeds, coloured by the mean of one measure (continuous viridis magma scale, the best values the
# lightest), the configurations of the best mean labelled. One page per measure in
# tuning_runs_cpu_ram.pdf and one PNG per measure in runs_cpu_ram/
measured <- all(c("compass_cpu_s", "peak_rss_mb") %in% names(runs)) &&
    any(!is.na(runs$compass_cpu_s) & !is.na(runs$peak_rss_mb))
run_measures <- data.frame(
    column = c("log_score", "balanced_accuracy_wt_het", "balanced_accuracy", "accuracy", "f1_wt_het", "recall_wt", "recall_het"),
    name = c(
        "Best-tree score\n(log-likelihood\n+ log-prior)", "Balanced accuracy\n(WT and HET)", "Balanced accuracy\n(WT, HET, HOM)",
        "Accuracy", "F1 averaged\nover WT and HET", "Recall of WT", "Recall of HET"
    ),
    lower_is_better = rep(FALSE, 7L),
    stringsAsFactors = FALSE
)
configuration_figure <- function(shown, column, name, lower_is_better, max_labels = 8L) {
    shown$value <- shown[[column]]
    shown <- shown[!is.na(shown$value), ]
    if (nrow(shown) == 0L || diff(range(shown$value)) == 0) {
        return(NULL)
    }
    # The worst values last, so that they stay visible on top
    shown <- shown[order(if (lower_is_better) shown$value else -shown$value), ]
    value_range <- range(shown$value)
    best <- if (lower_is_better) value_range[1] else value_range[2]
    tolerance <- 1e-6 * max(1, abs(best))
    best_runs <- shown[abs(shown$value - best) <= tolerance, ]
    n_best <- nrow(best_runs)
    best_runs <- utils::head(best_runs[order(best_runs$compass_cpu_s), ], max_labels)
    best_runs$label <- sprintf("%d\u00d7%d", best_runs$chains, best_runs$chain_length)
    number <- if (all(shown$value == round(shown$value)) && max(abs(shown$value)) >= 10) {
        scales::label_comma(accuracy = 1)
    } else {
        scales::label_number(accuracy = 0.001)
    }
    baseline_gb <- stats::median(shown$baseline_rss_mb, na.rm = TRUE) / 1024
    ggplot(shown, aes(compass_cpu_s, peak_rss_gb)) +
        geom_hline(yintercept = baseline_gb, linetype = "dashed", colour = "#9a9a9a", linewidth = 0.4) +
        annotate(
            "text", x = min(shown$compass_cpu_s), y = baseline_gb, vjust = -0.6, hjust = 0, size = 2.6, colour = "#6f6f6f",
            label = sprintf("Process before COMPASS (R, ScIGMA, inputs): %.1f GB", baseline_gb)
        ) +
        geom_point(aes(fill = value, shape = factor(chains)), size = 3.2, colour = "#3d3d3d", stroke = 0.3) +
        ggrepel::geom_text_repel(
            data = best_runs, aes(label = label), size = 2.6, colour = "#333333", segment.colour = "#8a8a8a",
            segment.size = 0.3, min.segment.length = 0, box.padding = 0.6, point.padding = 0.3,
            max.overlaps = Inf, seed = 1
        ) +
        scale_x_log10(breaks = c(1, 3, 10, 30, 100, 300, 1000, 3000), labels = scales::label_comma()) +
        scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) +
        scale_fill_viridis_c(
            option = "magma", direction = if (lower_is_better) -1 else 1, limits = value_range, labels = number,
            name = paste0(name, if (lower_is_better) "\n(lower is better)" else "")
        ) +
        scale_shape_manual(values = chain_shapes, name = "Chains") +
        guides(
            fill = guide_colourbar(order = 1, barheight = grid::unit(9, "lines"), reverse = lower_is_better),
            shape = guide_legend(order = 2, override.aes = list(size = 3, fill = "#bdbdbd"))
        ) +
        labs(
            x = "Mean CPU time of COMPASS (s, log scale)", y = "Mean peak memory of the COMPASS process (GB)",
            title = sprintf("%d configurations: CPU time, peak memory and %s", nrow(shown), gsub("\n", " ", name, fixed = TRUE)),
            caption = sprintf(
                "One point per configuration (chains \u00d7 length): means over its %s seeds; labelled: the configurations of the best mean (%s)%s.",
                paste(unique(range(shown$n_seeds)), collapse = "-"), number(best),
                if (n_best > max_labels) sprintf(", the %d cheapest of %d", max_labels, n_best) else ""
            )
        ) +
        theme_tuning +
        theme(legend.position = "right")
}
if (measured) {
    measured_runs <- runs[!is.na(runs$compass_cpu_s) & !is.na(runs$peak_rss_mb), ]
    measured_runs$peak_rss_gb <- measured_runs$peak_rss_mb / 1024
    # Means over the seeds of each configuration (a measure missing in a run is left out of its mean)
    keys <- unique(measured_runs[, c("chains", "chain_length")])
    mean_columns <- intersect(c("compass_cpu_s", "peak_rss_gb", "baseline_rss_mb", run_measures$column), names(measured_runs))
    shown <- do.call(rbind, lapply(seq_len(nrow(keys)), function(i) {
        r <- measured_runs[measured_runs$chains == keys$chains[i] & measured_runs$chain_length == keys$chain_length[i], ]
        means <- colMeans(r[, mean_columns, drop = FALSE], na.rm = TRUE)
        means[is.nan(means)] <- NA_real_
        data.frame(chains = keys$chains[i], chain_length = keys$chain_length[i], n_seeds = nrow(r), as.list(means))
    }))
    chain_shapes <- stats::setNames(c(21, 24, 22, 23, 25)[seq_along(chain_levels)], chain_levels)
    dir.create(file.path(out, "runs_cpu_ram"), showWarnings = FALSE)
    grDevices::cairo_pdf(file.path(out, "tuning_runs_cpu_ram.pdf"), width = 8.5, height = 5.5, onefile = TRUE)
    skipped <- character(0)
    for (i in seq_len(nrow(run_measures))) {
        column <- run_measures$column[i]
        if (!column %in% names(shown)) {
            next
        }
        figure <- configuration_figure(shown, column, run_measures$name[i], run_measures$lower_is_better[i])
        if (is.null(figure)) {
            skipped <- c(skipped, column)
            next
        }
        print(figure)
        ggsave(file.path(out, "runs_cpu_ram", paste0(column, ".png")), figure, width = 8.5, height = 5.5, dpi = 200)
    }
    grDevices::dev.off()
    if (length(skipped) > 0L) {
        message("Measures with one value in every configuration, not drawn: ", paste(skipped, collapse = ", "))
    }
}
message(paste(readLines(file.path(out, "tuning_choice.txt")), collapse = "\n"))
