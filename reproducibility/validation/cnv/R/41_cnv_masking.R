#!/usr/bin/env Rscript
# Masking of the copy number of the clones (README.md, "Copy number"): a share of the amplicon
# counts (scheme `entries`) or of the cells of each clone (`cells`) is hidden, the profile of the
# clones is computed again with the clones of the full data, and compared with the profile of the
# full data (robustness, not accuracy). Run from reproducibility/ on a folder made by
# 40_cnv_prepare.R (a few minutes, one process):
#   Rscript validation/cnv/R/41_cnv_masking.R --out=<folder>
script_dir <- local({
    file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
    if (length(file_arg) > 0L) dirname(sub("^--file=", "", file_arg[1L])) else "validation/cnv/R"
})
source(file.path(script_dir, "..", "..", "common", "00_common.R"))

args <- commandArgs(trailingOnly = TRUE)
cfg <- read_validation_config()
out <- output_dir_arg(args)
if (is.null(out) || !file.exists(file.path(out, "cnv_inputs.rds"))) {
    stop("Give the folder made by 40_cnv_prepare.R with --out=.", call. = FALSE)
}
if (file.exists(file.path(out, "cnv_masking_runs.csv"))) {
    stop("The masking has been run in this folder already.", call. = FALSE)
}
load_scigma()
prepared <- readRDS(file.path(out, "cnv_inputs.rds"))
cnv <- cfg$cnv
states <- cnv$states
lines <- setdiff(sort(unique(prepared$clones)), prepared$ref_line)
grid <- expand.grid(
    seed = as.integer(unlist(cnv$masking$seeds)),
    fraction = as.numeric(unlist(cnv$masking$fractions)),
    scheme = unlist(cnv$masking$schemes),
    stringsAsFactors = FALSE
)
message(sprintf("%d runs", nrow(grid)))

runs <- vector("list", nrow(grid))
gene_errors <- vector("list", nrow(grid))
for (i in seq_len(nrow(grid))) {
    spec <- grid[i, ]
    masked <- v("validation_cnv_mask")(prepared$counts, prepared$clones, spec$fraction, spec$scheme, spec$seed)
    profile <- v("validation_cnv_profile")(masked$counts, masked$clones, prepared$ref_line, prepared$genes)
    rows <- list()
    for (level in c("amplicon", "gene")) {
        for (line in c("all", lines)) {
            columns <- if (identical(line, "all")) lines else line
            agreement <- v("validation_cnv_agreement")(
                profile[[level]][, columns, drop = FALSE],
                prepared$full[[level]][, columns, drop = FALSE],
                loss = states$loss,
                gain = states$gain
            )
            rows[[length(rows) + 1L]] <- cbind(spec, level = level, line = line, agreement, row.names = NULL)
        }
    }
    runs[[i]] <- do.call(rbind, rows)
    difference <- profile$gene[, lines, drop = FALSE] - prepared$full$gene[rownames(profile$gene), lines, drop = FALSE]
    gene_errors[[i]] <- data.frame(
        spec[rep(1L, length(difference)), ],
        gene = rep(rownames(difference), ncol(difference)),
        line = rep(colnames(difference), each = nrow(difference)),
        error = as.vector(difference),
        row.names = NULL
    )
    if (i %% 20L == 0L) {
        message(sprintf("%d of %d runs", i, nrow(grid)))
    }
}
runs <- do.call(rbind, runs)
gene_errors <- do.call(rbind, gene_errors)
utils::write.csv(runs, file.path(out, "cnv_masking_runs.csv"), row.names = FALSE)

spread <- function(x) {
    x <- x[is.finite(x)]
    c(mean = if (length(x)) mean(x) else NA_real_, sd = if (length(x) > 1L) stats::sd(x) else NA_real_,
      min = if (length(x)) min(x) else NA_real_, max = if (length(x)) max(x) else NA_real_)
}
groups <- split(runs, runs[, c("scheme", "fraction", "level", "line")], drop = TRUE)
summary <- do.call(rbind, lapply(groups, function(g) {
    values <- lapply(c("mae", "rmse", "max_error", "spearman", "state_agreement", "state_kappa"), function(measure) {
        s <- spread(g[[measure]])
        stats::setNames(as.list(s), paste(measure, names(s), sep = "_"))
    })
    data.frame(
        scheme = g$scheme[1L], fraction = g$fraction[1L], level = g$level[1L], line = g$line[1L],
        n_runs = nrow(g), n_values = g$n[1L],
        do.call(cbind, lapply(values, as.data.frame)),
        stringsAsFactors = FALSE
    )
}))
summary <- summary[order(summary$scheme, summary$level, summary$line, summary$fraction), ]
utils::write.csv(summary, file.path(out, "cnv_masking_summary.csv"), row.names = FALSE)

by_gene <- stats::aggregate(
    abs(error) ~ scheme + fraction + line + gene,
    data = gene_errors,
    FUN = mean
)
names(by_gene)[names(by_gene) == "abs(error)"] <- "mean_abs_error"
utils::write.csv(by_gene, file.path(out, "cnv_masking_genes.csv"), row.names = FALSE)
message("Masking written to ", out)
