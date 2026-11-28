#!/usr/bin/env Rscript
# Prepares the masking experiment (README.md). The 4-cell-lines file is loaded and
# filtered as the pipeline does (without the online annotation), and the COMPASS inputs
# of the target variants, the known and the confident native calls and the two
# populations of cells are saved in a new dated folder (inputs.rds), with their counts.
# Run from reproducibility/; the last line printed is the folder:
#   Rscript validation/R/10_prepare.R
#   Rscript validation/R/10_prepare.R --out=<empty folder>
script_dir <- local({
    file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
    if (length(file_arg) > 0L) dirname(sub("^--file=", "", file_arg[1L])) else "validation/R"
})
source(file.path(script_dir, "00_common.R"))

args <- commandArgs(trailingOnly = TRUE)
cfg <- read_validation_config()
out <- output_dir_arg(args)
if (is.null(out)) {
    out <- new_output_dir()
} else {
    dir.create(out, recursive = TRUE, showWarnings = FALSE)
    if (file.exists(file.path(out, "inputs.rds"))) {
        stop("This folder has been prepared already: ", out, call. = FALSE)
    }
}
load_scigma()
write_session_info(out)
invisible(file.copy(file.path(validation_dir(), "validation.yml"), file.path(out, "validation.yml"), overwrite = FALSE))

# ---- The cells and the variants of the pipeline
f <- cfg$filters
h5 <- normalizePath(file.path(validation_dir(), cfg$dataset$file), mustWork = TRUE)
message("Loading ", h5)
obj <- suppressMessages(v("loadH5_HDF5_biocond")(filepath = h5, sample_name = cfg$dataset$sample_name))
obj <- suppressMessages(v("filter_variant_ScIGMA_mae")(
    obj,
    min.dp = f$min_dp,
    min.gq = f$min_gq,
    vaf.ref = f$vaf_ref,
    vaf.hom = f$vaf_hom,
    vaf.het = f$vaf_het,
    min.cell.pt = f$min_cell_pt,
    min.mut.cell.pt = f$min_mut_cell_pt
))
variants <- unlist(cfg$variants)
absent <- setdiff(variants, rownames(obj$mae[["dna_variants"]]))
if (length(absent) > 0L) {
    stop("Variants absent after the filters: ", paste(absent, collapse = ", "), call. = FALSE)
}
# Without the online annotation: COMPASS takes the gene of a variant as a label only
rowdata <- SummarizedExperiment::rowData(obj$mae[["dna_variants"]])
if (!"gene" %in% colnames(rowdata)) {
    SummarizedExperiment::rowData(obj$mae[["dna_variants"]]) <- v("unannotated_variant_rowdata")(rowdata)
}

# ---- COMPASS inputs, native calls and populations
inputs <- suppressMessages(v("prepare_compass_inputs")(obj, variants))
assay <- function(name) {
    as.matrix(SummarizedExperiment::assay(obj$mae[["dna_variants"]], name)[variants, , drop = FALSE])
}
native <- assay("gt")
storage.mode(native) <- "integer"
dp <- assay("dp")
gq <- assay("gq")
# The known calls are the native calls of the application (depth, quality, filter mask, allele frequency)
known <- v("validation_usable_calls")(
    native, dp, gq, assay("variant_filter_mask"), assay("vaf"),
    min_dp = f$min_dp, min_gq = f$min_gq, vaf_ref = f$vaf_ref, vaf_hom = f$vaf_hom, vaf_het = f$vaf_het
)
confident <- known & dp >= cfg$confident$min_dp & gq >= cfg$confident$min_gq
stopifnot(
    identical(dimnames(native), dimnames(inputs$variant_matrices$REF)),
    identical(colnames(inputs$region_matrix), colnames(native)),
    all(native[known] %in% 0:2)
)
populations <- list(
    complete = colnames(native)[colSums(known) == nrow(native)],
    all = colnames(native)
)
populations <- populations[unlist(cfg$populations)]
saveRDS(
    list(
        inputs = inputs,
        native = native,
        known = known,
        confident = confident,
        populations = populations,
        variants = variants
    ),
    file.path(out, "inputs.rds")
)

# ---- Counts
cell_counts <- do.call(rbind, lapply(names(populations), function(population) {
    cells <- populations[[population]]
    data.frame(
        population = population,
        n_cells = length(cells),
        n_entries = length(native[, cells]),
        n_known = sum(known[, cells]),
        n_confident = sum(confident[, cells]),
        missing_share = 1 - sum(known[, cells]) / length(native[, cells])
    )
}))
call_counts <- do.call(rbind, lapply(names(populations), function(population) {
    cells <- populations[[population]]
    do.call(rbind, lapply(variants, function(variant) {
        do.call(rbind, lapply(0:2, function(genotype) {
            is_genotype <- native[variant, cells] == genotype
            data.frame(
                population = population,
                variant = variant,
                genotype = genotype,
                n_known = sum(known[variant, cells] & is_genotype),
                n_confident = sum(confident[variant, cells] & is_genotype)
            )
        }))
    }))
}))
utils::write.csv(cell_counts, file.path(out, "counts_cells.csv"), row.names = FALSE)
utils::write.csv(call_counts, file.path(out, "counts_calls.csv"), row.names = FALSE)
for (i in seq_len(nrow(cell_counts))) {
    message(sprintf(
        "%s: %d cells, %d known and %d confident calls of %d (%.1f%% missing)",
        cell_counts$population[i], cell_counts$n_cells[i], cell_counts$n_known[i],
        cell_counts$n_confident[i], cell_counts$n_entries[i], 100 * cell_counts$missing_share[i]
    ))
}
cat(out, "\n", sep = "")
