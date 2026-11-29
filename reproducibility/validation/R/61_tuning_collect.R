#!/usr/bin/env Rscript
# Collects the tuning grid of COMPASS (README.md, "Tuning"): per configuration (chains, chain
# length) the accuracy on the hidden genotypes, the agreement between the runs of different
# seeds, the agreement with the best-scoring run, the scores of the chains and the run time;
# then the choice rule fixed in the configuration (`tuning.plateau`): the configuration with
# the fewest chain steps whose results are on the plateau. Run from reproducibility/:
#   Rscript validation/R/61_tuning_collect.R --out=<folder> [--config=<file>]
script_dir <- local({
    file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
    if (length(file_arg) > 0L) dirname(sub("^--file=", "", file_arg[1L])) else "validation/R"
})
source(file.path(script_dir, "00_common.R"))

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
    do.call(rbind, lapply(files, utils::read.csv, stringsAsFactors = FALSE))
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
convergence <- NULL
if (!is.null(scores)) {
    convergence <- v("validation_chain_convergence")(
        scores,
        chain_counts = sort(unique(grid$chains)),
        relative_tolerance = plateau$score_relative_tolerance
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
            "Rule (`tuning.plateau` of the configuration): smallest %s, then smallest peak memory, then fewest chains, among the configurations with median ARI between seeds >= %s, mean share of changed genotypes <= %s, accuracy on the hidden genotypes (balanced over WT and HET) >= best - %s, mean best-tree score >= best - %s x |best|%s.",
            if (is.null(plateau$cost)) "chain_steps" else plateau$cost,
            plateau$min_ari, plateau$max_changed_calls, plateau$accuracy_tolerance, plateau$score_relative_tolerance,
            paste0(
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

# ---- Each run: CPU time of COMPASS against its peak memory, accuracy as colour and size
measured <- all(c("compass_cpu_s", "peak_rss_mb") %in% names(runs)) &&
    any(!is.na(runs$compass_cpu_s) & !is.na(runs$peak_rss_mb))
if (measured) {
    shown <- runs[!is.na(runs$compass_cpu_s) & !is.na(runs$peak_rss_mb), ]
    shown$peak_rss_gb <- shown$peak_rss_mb / 1024
    # The most accurate (largest) points first, so that the small ones stay visible on top
    shown <- shown[order(-shown$balanced_accuracy_wt_het), ]
    # Colour and size span the accuracies of the bulk of the runs: below its 5th percentile
    # (the shortest chains) every run takes the lowest colour and size, and the legend says so
    accuracy_low <- floor(100 * stats::quantile(shown$balanced_accuracy_wt_het, 0.05)) / 100
    accuracy_high <- max(shown$balanced_accuracy_wt_het)
    accuracy_breaks <- seq(accuracy_low, accuracy_high, by = 0.01)
    accuracy_labels <- sprintf("%.2f", accuracy_breaks)
    accuracy_labels[1] <- paste("\u2264", accuracy_labels[1])
    accuracy_name <- "Accuracy on the\nhidden genotypes\n(balanced, WT/HET)"
    shown$accuracy_shown <- pmin(pmax(shown$balanced_accuracy_wt_het, accuracy_low), accuracy_high)
    chain_shapes <- stats::setNames(c(21, 24, 22, 23, 25)[seq_along(chain_levels)], chain_levels)
    # One label per configuration, at the median of its runs
    centres <- stats::aggregate(cbind(compass_cpu_s, peak_rss_gb) ~ chains + chain_length, data = shown, FUN = stats::median)
    centres$label <- paste0(centres$chains, "\u00d7", centres$chain_length)
    baseline_gb <- stats::median(shown$baseline_rss_mb, na.rm = TRUE) / 1024
    figure <- ggplot(shown, aes(compass_cpu_s, peak_rss_gb)) +
        geom_hline(yintercept = baseline_gb, linetype = "dashed", colour = "#9a9a9a", linewidth = 0.4) +
        annotate(
            "text", x = min(shown$compass_cpu_s), y = baseline_gb, vjust = -0.6, hjust = 0, size = 2.6, colour = "#6f6f6f",
            label = sprintf("Process before COMPASS (R, ScIGMA, inputs): %.1f GB", baseline_gb)
        ) +
        geom_point(
            aes(fill = accuracy_shown, size = accuracy_shown, shape = factor(chains)),
            colour = "#3d3d3d", stroke = 0.3, alpha = 0.9
        ) +
        ggrepel::geom_text_repel(
            data = centres, aes(label = label), size = 2.4, colour = "#4a4a4a", segment.colour = "#b5b5b5",
            segment.size = 0.25, min.segment.length = 0, box.padding = 0.45, point.padding = 0.2,
            max.overlaps = Inf, seed = 1
        ) +
        scale_x_log10(breaks = c(1, 3, 10, 30, 100, 300, 1000, 3000), labels = scales::label_comma()) +
        scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) +
        scale_fill_gradient(
            low = "#84b9f3", high = "#0e3d7e", limits = c(accuracy_low, accuracy_high),
            breaks = accuracy_breaks, labels = accuracy_labels, name = accuracy_name, guide = "legend"
        ) +
        scale_size(
            range = c(1, 4.5), limits = c(accuracy_low, accuracy_high),
            breaks = accuracy_breaks, labels = accuracy_labels, name = accuracy_name
        ) +
        scale_shape_manual(values = chain_shapes, name = "Chains") +
        guides(
            fill = guide_legend(order = 1, override.aes = list(shape = 21)),
            size = guide_legend(order = 1),
            shape = guide_legend(order = 2, override.aes = list(size = 3, fill = "#338ced"))
        ) +
        labs(
            x = "CPU time of COMPASS (s, log scale)", y = "Peak memory of the COMPASS process (GB)",
            title = sprintf("%d runs: CPU time, peak memory and accuracy", nrow(shown)),
            caption = "One point per run (6 seeds per configuration); labels: chains \u00d7 chain length, at the median of its runs."
        ) +
        theme_tuning +
        theme(legend.position = "right")
    ggsave(file.path(out, "tuning_runs_cpu_ram.pdf"), figure, width = 8.5, height = 5.5, device = grDevices::cairo_pdf)
    ggsave(file.path(out, "tuning_runs_cpu_ram.png"), figure, width = 8.5, height = 5.5, dpi = 200)
}
message(paste(readLines(file.path(out, "tuning_choice.txt")), collapse = "\n"))
