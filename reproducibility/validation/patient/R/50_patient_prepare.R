#!/usr/bin/env Rscript
# Patient data (README.md, "Patient"): the sex inferred from chrX, the presence of the variants
# of the bulk NGS, their pseudobulk allele frequencies against the bulk ones, and the pseudobulk
# copy number of the mutated cells against the wild-type cells of the patient. No COMPASS run
# and no online call. Run from reproducibility/ with the patient configuration:
#   Rscript validation/patient/R/50_patient_prepare.R --config=data/patient_<id>.yml [--out=<folder>]
script_dir <- local({
    file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
    if (length(file_arg) > 0L) dirname(sub("^--file=", "", file_arg[1L])) else "validation/patient/R"
})
source(file.path(script_dir, "..", "..", "common", "00_common.R"))

args <- commandArgs(trailingOnly = TRUE)
cfg <- read_validation_config()
out <- output_dir_arg(args)
if (is.null(out)) {
    out <- new_output_dir("pseudobulk", cfg)
} else {
    dir.create(out, recursive = TRUE, showWarnings = FALSE)
}
load_scigma()
suppressPackageStartupMessages(library(ggplot2))
write_session_info(out)
copy_config(out)

h5 <- normalizePath(config_file_path(cfg$dataset$file), mustWork = TRUE)
message("Loading ", h5)
obj <- suppressMessages(v("loadH5_HDF5_biocond")(filepath = h5, sample_name = cfg$dataset$sample_name))
experiment <- obj$mae[["dna_variants"]]
ids <- rownames(experiment)
chrom <- sub("^chr", "", sub(":.*$", "", ids))
pos <- as.integer(sub("^[^:]+:([0-9]+):.*$", "\\1", ids))
read_rows <- function(rows, name) as.matrix(SummarizedExperiment::assay(experiment, name)[rows, , drop = FALSE])
message(sprintf("%d cells, %d variants", ncol(experiment), nrow(experiment)))

# ---- 1. Sex: heterozygous germline variants on chrX (all chrX variants, a sample of autosomal ones)
inference <- cfg$sex_inference
withr::with_seed(as.integer(inference$seed), {
    autosomal <- which(chrom %in% as.character(1:22))
    sampled <- sort(sample(autosomal, min(length(autosomal), as.integer(inference$autosomal_sample))))
})
rows <- c(which(chrom == "X"), sampled)
sex <- v("validation_infer_sex")(
    read_rows(rows, "gt"), read_rows(rows, "gq"), read_rows(rows, "vaf"), chrom[rows], pos[rows],
    min_gq = cfg$filters$min_gq
)
sex_table <- cbind(sex$table, verdict = sex$verdict)
utils::write.csv(sex_table, file.path(out, "sex_evidence.csv"), row.names = FALSE)
utils::write.csv(sex$variants, file.path(out, "sex_germline_heterozygous_variants.csv"), row.names = FALSE)
message(sprintf(
    "Sex inferred: %s (germline heterozygous variants: chrX outside the PARs %d of %d counted; autosomes %d of %d)",
    sex$verdict, sex$table$germline_heterozygous[1], sex$table$variants_counted[1],
    sex$table$germline_heterozygous[2], sex$table$variants_counted[2]
))

# ---- 2. Variants of the bulk NGS
bulk <- do.call(rbind, lapply(cfg$bulk$variants, as.data.frame))
bulk$present <- bulk$id %in% ids
if (!all(bulk$present)) {
    warning("Bulk variants absent from the file: ", paste(bulk$id[!bulk$present], collapse = ", "), call. = FALSE)
}
present <- bulk$id[bulk$present]
af <- read_rows(present, "vaf")
dp <- read_rows(present, "dp")
gt <- read_rows(present, "gt")
gq <- read_rows(present, "gq")

# ---- 3. Pseudobulk allele frequencies against the bulk ones
filter <- cfg$filters
filtered <- suppressMessages(v("filter_variant_ScIGMA_mae")(
    obj,
    min.dp = filter$min_dp, min.gq = filter$min_gq,
    vaf.ref = filter$vaf_ref, vaf.hom = filter$vaf_hom, vaf.het = filter$vaf_het,
    min.cell.pt = filter$min_cell_pt, min.mut.cell.pt = filter$min_mut_cell_pt,
    variants = present, keep_selected = TRUE
))
kept_cells <- colnames(filtered$mae[["dna_variants"]])
# Genotypes used for the cell counts: the confident native calls of the application (quality mask)
usable <- v("validation_usable_calls")(
    gt, dp, gq, read_rows(present, "variant_filter_mask"), af,
    min_dp = filter$min_dp, min_gq = filter$min_gq,
    vaf_ref = filter$vaf_ref, vaf_hom = filter$vaf_hom, vaf_het = filter$vaf_het
)
masked_gt <- gt
masked_gt[!usable] <- 3L
pseudobulk <- function(cells, label) {
    result <- v("validation_pseudobulk_vaf")(af[, cells, drop = FALSE], dp[, cells, drop = FALSE], masked_gt[, cells, drop = FALSE])
    result$cells <- label
    result$n_cells <- length(cells)
    result
}
vafs <- rbind(
    pseudobulk(colnames(af), "all cells of the file"),
    pseudobulk(intersect(colnames(af), kept_cells), "cells kept by the filters of the pipeline")
)
vafs <- merge(bulk[, c("id", "gene", "protein", "vaf")], vafs, by.x = "id", by.y = "variant")
names(vafs)[names(vafs) == "vaf"] <- "bulk_vaf"
vafs$difference <- vafs$pseudobulk_vaf - vafs$bulk_vaf
vafs <- vafs[order(vafs$cells, -vafs$bulk_vaf), ]
utils::write.csv(vafs, file.path(out, "pseudobulk_vaf.csv"), row.names = FALSE)
agreement <- do.call(rbind, lapply(split(vafs, vafs$cells), function(x) {
    data.frame(
        cells = x$cells[1],
        n_variants = nrow(x),
        pearson = stats::cor(x$bulk_vaf, x$pseudobulk_vaf),
        spearman = stats::cor(x$bulk_vaf, x$pseudobulk_vaf, method = "spearman"),
        pearson_genotype_vaf = stats::cor(x$bulk_vaf, x$genotype_vaf),
        mean_difference = mean(x$difference),
        mean_abs_difference = mean(abs(x$difference))
    )
}))
utils::write.csv(agreement, file.path(out, "pseudobulk_vaf_agreement.csv"), row.names = FALSE)

shown <- vafs[vafs$cells == "all cells of the file", ]
shown$label <- paste(shown$gene, shown$protein)
figure_vaf <- ggplot(shown, aes(100 * bulk_vaf, 100 * pseudobulk_vaf)) +
    geom_abline(slope = 1, intercept = 0, colour = "#9c9c9c", linewidth = 0.4) +
    geom_point(colour = "#257de0", size = 2.4) +
    ggrepel::geom_text_repel(aes(label = label), size = 2.8, colour = "#333333", seed = 1, min.segment.length = 0.2) +
    scale_x_log10() +
    scale_y_log10() +
    labs(
        x = "Allele frequency, bulk NGS (%, log scale)",
        y = "Allele frequency, Tapestri pseudobulk (%, log scale)",
        caption = sprintf("Pseudobulk: alternative reads over depth, pooled over the %s cells of the file.", format(ncol(af), big.mark = ","))
    ) +
    theme_minimal(base_size = 10) +
    theme(panel.grid.minor = element_blank())
ggsave(file.path(out, "pseudobulk_vaf.pdf"), figure_vaf, width = 6, height = 5.5)

# ---- 4. Pseudobulk copy number: mutated cells against wild-type cells of the patient
founders <- intersect(unlist(cfg$bulk$founders), present)
confident_wt <- usable & gt == 0L
mutated_call <- usable & gt %in% c(1L, 2L)
dim(mutated_call) <- dim(gt)
group <- stats::setNames(rep("other", ncol(gt)), colnames(gt))
group[colSums(mutated_call) > 0L] <- "mutated"
group[colSums(confident_wt[founders, , drop = FALSE]) == length(founders) & colSums(mutated_call) == 0L] <- "WT"
# The amplicons and cells kept by the CNV filters of the application (low-depth amplicons out)
cnv_filtered <- v("filter_cnv_matrix_by_completeness")(
    obj,
    amp_completeness = cfg$cnv$filters$completeness,
    amp_readDepth = cfg$cnv$filters$read_depth,
    amp_meanCellRead = cfg$cnv$filters$mean_read_depth
)
counts <- as.matrix(cnv_filtered$filtered_cnv_mtx)
storage.mode(counts) <- "double"
amplicons <- v("amplicon_gene_table")(obj$mae)
genes <- stats::setNames(as.character(amplicons$symbol), amplicons$dna_id)[rownames(counts)]
cells <- intersect(colnames(counts), names(group))
profile <- v("validation_cnv_profile")(counts[, cells], group[cells], "WT", genes)
amplicon_chrom <- stats::setNames(sub("^chr", "", as.character(amplicons$chrom)), amplicons$dna_id)
amplicon_start <- stats::setNames(as.numeric(amplicons$start_pos), amplicons$dna_id)
# chr11 arms on hg19 (centromere 51.6-55.7 Mb)
arm_of <- function(a) {
    ifelse(amplicon_chrom[a] == "11" & amplicon_start[a] > 55.7e6, "11q",
        ifelse(amplicon_chrom[a] == "11" & amplicon_start[a] < 51.6e6, "11p", paste0("chr", amplicon_chrom[a])))
}
long <- data.frame(
    amplicon = rep(rownames(profile$amplicon), ncol(profile$amplicon)),
    group = rep(colnames(profile$amplicon), each = nrow(profile$amplicon)),
    ploidy = as.vector(profile$amplicon),
    stringsAsFactors = FALSE
)
long$gene <- genes[long$amplicon]
long$arm <- arm_of(long$amplicon)
utils::write.csv(long, file.path(out, "pseudobulk_cnv_amplicons.csv"), row.names = FALSE)
group_counts <- as.data.frame(table(group = group[cells]))
utils::write.csv(group_counts, file.path(out, "pseudobulk_cnv_groups.csv"), row.names = FALSE)

# Median copy number of the arms of interest, with a bootstrap of the cells inside each group
arm_amplicons <- split(rownames(profile$amplicon), arm_of(rownames(profile$amplicon)))
statistic <- function(sampled) {
    renamed <- make.unique(sampled)
    sub_counts <- counts[, sampled, drop = FALSE]
    colnames(sub_counts) <- renamed
    p <- v("validation_cnv_profile")(sub_counts, stats::setNames(group[sampled], renamed), "WT")$amplicon
    c(
        mutated_11q = stats::median(p[arm_amplicons[["11q"]], "mutated"], na.rm = TRUE),
        mutated_11p = stats::median(p[arm_amplicons[["11p"]], "mutated"], na.rm = TRUE),
        mutated_genome = stats::median(p[, "mutated"], na.rm = TRUE),
        all_but_wt_11q = stats::median(p[arm_amplicons[["11q"]], c("mutated", "other")], na.rm = TRUE)
    )
}
message("Bootstrap of the cells for the 11q copy number...")
arms <- v("validation_bootstrap")(
    cells, group[cells], statistic,
    replicates = as.integer(cfg$cnv$bootstrap$replicates), seed = as.integer(cfg$cnv$bootstrap$seed)
)
utils::write.csv(arms, file.path(out, "pseudobulk_cnv_arms.csv"), row.names = FALSE)

by_gene <- long[long$group == "mutated" & !is.na(long$gene), ]
gene_median <- stats::aggregate(ploidy ~ gene + arm, data = by_gene, FUN = stats::median)
gene_median$highlight <- ifelse(gene_median$arm == "11q", "11q (ATM, CBL)", ifelse(gene_median$arm == "11p", "11p (WT1)", "other"))
gene_median <- gene_median[order(gene_median$arm, gene_median$gene), ]
gene_median$gene <- factor(gene_median$gene, levels = unique(gene_median$gene))
figure_cnv <- ggplot(gene_median, aes(gene, ploidy, colour = highlight)) +
    geom_hline(yintercept = 2, colour = "#9c9c9c", linewidth = 0.4) +
    geom_point(size = 2.4) +
    scale_colour_manual(values = c("11q (ATM, CBL)" = "#f47230", "11p (WT1)" = "#257de0", other = "#7a7a7a")) +
    labs(
        x = NULL,
        y = "Copy number of the mutated cells (wild-type cells = 2)",
        colour = NULL,
        caption = sprintf(
            "Median of the amplicons of each gene. Mutated: %s cells with a confident mutated call; wild type: %s cells wild type at the trunk variants.",
            format(sum(group[cells] == "mutated"), big.mark = ","), format(sum(group[cells] == "WT"), big.mark = ",")
        )
    ) +
    theme_minimal(base_size = 10) +
    theme(axis.text.x = element_text(angle = 60, hjust = 1), panel.grid.minor = element_blank(), legend.position = "top")
ggsave(file.path(out, "pseudobulk_cnv.pdf"), figure_cnv, width = 9, height = 4.8)
message("Written to ", out)
cat(out, "\n", sep = "")
