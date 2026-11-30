#!/usr/bin/env Rscript
# Single-cell analysis of a patient file with the steps of the application (README.md,
# "Patient"): pre-selection of the variants of the bulk NGS and quality filters, annotation,
# clones of the native calls, COMPASS, proteins (normalization, UMAP, clusters), copy number of
# the clones, and the sub-populations with their genotypes, sizes, copy number and phenotype.
# The bulk results of the configuration are set side by side. Run from reproducibility/:
#   Rscript validation/patient/R/51_patient_singlecell.R --config=data/patient_<id>.yml [--out=<folder>]
script_dir <- local({
    file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
    if (length(file_arg) > 0L) dirname(sub("^--file=", "", file_arg[1L])) else "validation/patient/R"
})
source(file.path(script_dir, "..", "..", "common", "00_common.R"))

args <- commandArgs(trailingOnly = TRUE)
cfg <- read_validation_config()
if (is.null(cfg$compass$patient_sex)) {
    stop("Set compass.patient_sex in the configuration (see 50_patient_prepare.R).", call. = FALSE)
}
out <- output_dir_arg(args)
if (is.null(out)) {
    out <- new_output_dir("singlecell", cfg)
} else {
    dir.create(out, recursive = TRUE, showWarnings = FALSE)
}
load_scigma()
suppressPackageStartupMessages(library(ggplot2))
# mclust::Mclust() calls mclustBIC() unqualified: the package must be attached
suppressPackageStartupMessages(library(mclust))
write_session_info(out)
copy_config(out)
write_table <- function(x, name) utils::write.csv(x, file.path(out, name), row.names = FALSE)
save_heatmap <- function(heatmap, name, width = 9, height = 7) {
    grDevices::pdf(file.path(out, name), width = width, height = height)
    ComplexHeatmap::draw(heatmap)
    grDevices::dev.off()
}
save_plot <- function(plot, name, width = 8, height = 6) {
    grDevices::pdf(file.path(out, name), width = width, height = height)
    print(plot)
    grDevices::dev.off()
}
seed <- as.integer(cfg$compass$seeds[[1L]])
protein_cfg <- cfg$protein

# ---- 1. Loading, pre-selection of the variants, quality filters, annotation (application steps)
obj <- load_filtered_object(cfg)
variants <- unlist(cfg$variants)
experiment <- obj$mae[["dna_variants"]]
rowdata <- as.data.frame(SummarizedExperiment::rowData(experiment))
bulk <- do.call(rbind, lapply(cfg$bulk$variants, as.data.frame))
vep_check <- data.frame(
    id = bulk$id,
    bulk_gene = bulk$gene,
    bulk_protein = bulk$protein,
    bulk_cdna = bulk$cdna,
    vep_gene = rowdata[bulk$id, "gene"],
    vep_protein = if ("protein" %in% names(rowdata)) rowdata[bulk$id, "protein"] else NA,
    vep_cdna = if ("cdna" %in% names(rowdata)) rowdata[bulk$id, "cdna"] else NA,
    stringsAsFactors = FALSE
)
vep_check$same_gene <- vep_check$bulk_gene == vep_check$vep_gene
write_table(vep_check, "variants_annotation_check.csv")
# The labels of the figures are those of the bulk report
selected <- rowdata[variants, , drop = FALSE]
selected$gene <- bulk$gene[match(variants, bulk$id)]
selected$protein <- bulk$protein[match(variants, bulk$id)]
selected$cdna <- bulk$cdna[match(variants, bulk$id)]
selected$label <- paste(selected$protein, selected$cdna, sep = " / ")
if (is.null(selected$variant_id) || anyNA(selected$variant_id)) {
    selected$variant_id <- paste0(selected$gene, ":", variants)
}
obj$variants.filtered <- selected
message(sprintf("%d cells and %d variants after the filters", ncol(experiment), length(variants)))

# ---- 2. Clones of the native calls (cells with every selected call known)
native <- v("build_native_clones")(obj, selected)
native_heatmap <- v("generate_dna_variant_heatmap")(obj, selected, heatmap_include_all_samples = FALSE)
save_heatmap(native_heatmap$heatmap, "native_heatmap.pdf")
native_names <- obj$dna_clone_names
genotype_of_signature <- function(signature) {
    terms <- strsplit(signature, " & ", fixed = TRUE)[[1L]]
    states <- sub("^.*:", "", terms)
    ids <- sub(":[A-Z]+$", "", terms)
    stats::setNames(c(WT = 0L, HET = 1L, HOM = 2L)[states], ids)
}
native_table <- as.data.frame(table(clone = as.character(native)), stringsAsFactors = FALSE)
names(native_table)[2] <- "n_cells"
native_table$share <- native_table$n_cells / sum(native_table$n_cells)
native_table <- native_table[order(-native_table$n_cells), ]
write_table(native_table, "native_clones.csv")
pre_compass_clones <- native_heatmap$clones

# ---- 3. COMPASS: imputed genotypes, clones and tree
obj <- v("run_compass_inference")(
    obj,
    chains = as.integer(cfg$compass$chains),
    chain_length = as.integer(cfg$compass$chain_length),
    patient_sex = cfg$compass$patient_sex,
    seed = seed
)
clones <- obj$dna.clones
imputed <- SummarizedExperiment::assay(obj$mae[["dna_variants"]], "compass_imputed")[variants, names(clones), drop = FALSE]
clone_genotypes <- sapply(levels(clones), function(clone) {
    members <- names(clones)[clones == clone]
    apply(imputed[, members, drop = FALSE], 1L, function(x) as.integer(names(which.max(table(x)))))
})
clone_genotypes <- matrix(clone_genotypes, nrow = length(variants), dimnames = list(variants, levels(clones)))
support <- v("summarise_genotype_origin")(obj, by = "clone", clones = clones)
clone_table <- data.frame(
    clone = levels(clones),
    n_cells = as.integer(table(clones)[levels(clones)]),
    stringsAsFactors = FALSE
)
clone_table$share <- clone_table$n_cells / sum(clone_table$n_cells)
clone_table$pct_native <- support$Pct_Native[match(clone_table$clone, support$Clone)]
genotype_labels <- c("WT", "HET", "HOM")
for (i in seq_along(variants)) {
    column <- paste(selected$gene[i], selected$protein[i])
    clone_table[[column]] <- genotype_labels[clone_genotypes[i, clone_table$clone] + 1L]
}
clone_table <- clone_table[order(-clone_table$n_cells), ]
write_table(clone_table, "compass_clones.csv")
save_heatmap(
    v("generate_dna_variant_heatmap")(obj, selected, heatmap_include_all_samples = FALSE, use_imputed = TRUE)$heatmap,
    "compass_heatmap.pdf"
)
tree <- S4Vectors::metadata(obj$mae)$compass$tree_dot
if (!is.null(tree)) {
    writeLines(tree, file.path(out, "compass_tree.gv"))
    svg <- DiagrammeRsvg::export_svg(DiagrammeR::grViz(tree))
    rsvg::rsvg_pdf(charToRaw(svg), file = file.path(out, "compass_tree.pdf"))
}
wt_clones <- colnames(clone_genotypes)[colSums(clone_genotypes != 0L) == 0L]

# ---- 4. The bulk recovered: allele frequencies of the bulk, the pseudobulk and the clones
singlets <- names(clones)
read_rows <- function(name) as.matrix(SummarizedExperiment::assay(obj$mae[["dna_variants"]], name)[variants, singlets, drop = FALSE])
pseudobulk <- v("validation_pseudobulk_vaf")(read_rows("vaf"), read_rows("dp"), read_rows("gt"))
recovered <- data.frame(
    id = variants,
    gene = selected$gene,
    protein = selected$protein,
    bulk_vaf = bulk$vaf[match(variants, bulk$id)],
    pseudobulk_vaf = pseudobulk$pseudobulk_vaf[match(variants, pseudobulk$variant)],
    clone_vaf = v("validation_clone_vaf")(clones, clone_genotypes)[variants],
    mutated_cells_compass = colSums(t(imputed[variants, , drop = FALSE]) > 0L) / length(singlets),
    stringsAsFactors = FALSE
)
write_table(recovered, "bulk_recovered.csv")
long_vaf <- rbind(
    data.frame(recovered[, c("gene", "protein", "bulk_vaf")], value = recovered$pseudobulk_vaf, source = "Pseudobulk (reads)"),
    data.frame(recovered[, c("gene", "protein", "bulk_vaf")], value = recovered$clone_vaf, source = "COMPASS clones")
)
long_vaf$label <- paste(long_vaf$gene, long_vaf$protein)
save_plot(
    ggplot(long_vaf, aes(100 * bulk_vaf, 100 * value, colour = source, shape = source)) +
        geom_abline(slope = 1, intercept = 0, colour = "#9c9c9c", linewidth = 0.4) +
        geom_point(size = 2.4) +
        ggrepel::geom_text_repel(
            data = long_vaf[long_vaf$source == "COMPASS clones", ],
            aes(label = label), size = 2.7, colour = "#333333", seed = 1, show.legend = FALSE
        ) +
        scale_colour_manual(values = c("Pseudobulk (reads)" = "#257de0", "COMPASS clones" = "#f47230")) +
        scale_x_log10() +
        scale_y_log10() +
        labs(x = "Allele frequency, bulk NGS (%, log scale)", y = "Allele frequency, single-cell (%, log scale)", colour = NULL, shape = NULL) +
        theme_minimal(base_size = 10) +
        theme(legend.position = "top", panel.grid.minor = element_blank()),
    "bulk_recovered.pdf", width = 6.5, height = 6
)

# ---- 5. Proteins: normalization, UMAP, clusters (application steps)
obj$mae <- v("sanitize_mae_strings")(obj$mae)
markers <- v("sanitize_protein_markers")(rownames(obj$mae[["proteins"]]))
rownames(obj$mae[["proteins"]]) <- markers
obj$seurat_object <- v("protein_run_pca")(obj, norm_method = protein_cfg$normalization, seed = protein_cfg$seed)
v("scigma_log_seed")("UMAP", protein_cfg$seed, obj)
obj$seurat_object <- suppressWarnings(Seurat::RunUMAP(
    obj$seurat_object,
    features = markers,
    min.dist = protein_cfg$umap_min_dist,
    n.neighbors = as.integer(protein_cfg$umap_n_neighbors),
    seed.use = as.integer(protein_cfg$seed),
    verbose = FALSE
))
obj <- v("run_protein_clustering")(obj, resolution = protein_cfg$resolution, seed = protein_cfg$seed)
save_plot(v("generate_protein_umap_clustering")(obj), "protein_umap_clusters.pdf")
save_plot(v("generate_multi_umap_dna_clones")(obj), "protein_umap_clones.pdf")
protein_heatmap <- v("generate_protein_heatmap")(obj, mode = "clones", seed = protein_cfg$seed)
if (inherits(protein_heatmap, "Heatmap") || inherits(protein_heatmap, "HeatmapList")) {
    save_heatmap(protein_heatmap, "protein_heatmap_clones.pdf")
} else if (is.list(protein_heatmap) && !is.null(protein_heatmap$heatmap)) {
    save_heatmap(protein_heatmap$heatmap, "protein_heatmap_clones.pdf")
}

# Phenotype of the clones: median z-score of each marker; leukaemic stem cell-like cells
# (positive and negative markers of the configuration) with thresholds from a two-component
# Gaussian mixture of each marker over all the cells (exploratory)
abundance <- as.matrix(SummarizedExperiment::assay(obj$mae[["proteins"]], v("protein_assay_name")(obj, NULL)))
zscores <- v("protein_zscore_matrix")(obj)
cells <- intersect(colnames(zscores), names(clones))
phenotype <- t(sapply(levels(clones), function(clone) {
    members <- intersect(cells, names(clones)[clones == clone])
    apply(zscores[, members, drop = FALSE], 1L, stats::median, na.rm = TRUE)
}))
phenotype <- data.frame(clone = rownames(phenotype), round(phenotype, 3), check.names = FALSE, row.names = NULL)
write_table(phenotype, "phenotype_clones.csv")
positive_cells <- function(marker) {
    x <- abundance[marker, ]
    fit <- mclust::Mclust(x[is.finite(x)], G = 2L, verbose = FALSE)
    high <- which.max(fit$parameters$mean)
    stats::setNames(stats::predict(fit, x)$classification == high, colnames(abundance))
}
lsc <- protein_cfg$lsc
positive <- positive_cells(lsc$positive)
negative_marker_positive <- positive_cells(lsc$negative)
lsc_like <- positive & !negative_marker_positive
lsc_table <- do.call(rbind, lapply(c("all", levels(clones)), function(clone) {
    members <- if (identical(clone, "all")) cells else intersect(cells, names(clones)[clones == clone])
    data.frame(
        clone = clone,
        n_cells = length(members),
        share_positive = mean(positive[members]),
        share_lsc_like = mean(lsc_like[members]),
        share_lsc_among_positive = if (any(positive[members])) mean(lsc_like[members][positive[members]]) else NA_real_
    )
}))
write_table(lsc_table, "lsc_like_clones.csv")
clusters <- stats::setNames(as.character(obj$seurat_object$seurat_clusters), colnames(obj$seurat_object))
crossing <- as.data.frame(table(clone = as.character(clones[cells]), protein_cluster = clusters[cells]))
write_table(crossing[crossing$Freq > 0L, ], "clones_by_protein_cluster.csv")

# ---- 6. Copy number of the clones (reference: the clone wild type at every variant)
cnv <- cfg$cnv
filtered <- v("filter_cnv_matrix_by_completeness")(
    obj,
    amp_completeness = cnv$filters$completeness,
    amp_readDepth = cnv$filters$read_depth,
    amp_meanCellRead = cnv$filters$mean_read_depth
)
amplicons <- v("amplicon_gene_table")(obj$mae)
genes <- stats::setNames(as.character(amplicons$symbol), amplicons$dna_id)
counts <- as.matrix(filtered$filtered_cnv_mtx)
storage.mode(counts) <- "double"
if (length(wt_clones) == 1L) {
    cnv_clones <- as.character(clones)
    names(cnv_clones) <- names(clones)
    profile <- v("validation_cnv_profile")(counts[, intersect(colnames(counts), names(cnv_clones))], cnv_clones, wt_clones, genes)
    chrom_of <- stats::setNames(sub("^chr", "", as.character(amplicons$chrom)), amplicons$dna_id)
    start_of <- stats::setNames(as.numeric(amplicons$start_pos), amplicons$dna_id)
    arm <- ifelse(chrom_of[rownames(profile$amplicon)] == "11" & start_of[rownames(profile$amplicon)] > 55.7e6, "11q",
        ifelse(chrom_of[rownames(profile$amplicon)] == "11" & start_of[rownames(profile$amplicon)] < 51.6e6, "11p", "other"))
    cnv_summary <- data.frame(
        clone = colnames(profile$amplicon),
        n_cells = as.integer(table(cnv_clones)[colnames(profile$amplicon)]),
        ploidy_11q = apply(profile$amplicon[arm == "11q", , drop = FALSE], 2L, stats::median, na.rm = TRUE),
        ploidy_11p = apply(profile$amplicon[arm == "11p", , drop = FALSE], 2L, stats::median, na.rm = TRUE),
        ploidy_genome = apply(profile$amplicon, 2L, stats::median, na.rm = TRUE),
        reference = colnames(profile$amplicon) == wt_clones
    )
    write_table(cnv_summary, "cnv_clones_11q.csv")
    write_table(
        data.frame(gene = rownames(profile$gene), round(profile$gene, 3), check.names = FALSE),
        "cnv_clones_genes.csv"
    )
} else {
    warning("No single wild-type COMPASS clone to serve as copy-number reference.", call. = FALSE)
}

# ---- 7. Object for the application and the session
saveRDS(obj, file.path(out, "scigma_object.rds"))
message("Written to ", out)
cat(out, "\n", sep = "")
