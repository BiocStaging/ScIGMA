#!/usr/bin/env Rscript
# Makes the example data of ScIGMA (inst/extdata/) from the public "4 Cell Line Mix for SNV, CNV, and Protein
# Multi-omics Analysis" dataset of Mission Bio (Zenodo, DOI 10.5281/zenodo.24992360, licence CC BY-SA 4.0,
# file 4-cell-lines-AML-multiomics.dna+protein.h5, 57,694,524 bytes, MD5 d6bd55f5e4daea847f7787d9c56189b3; the
# same file is in version 1 of the record, DOI 10.5281/zenodo.20818440).
#
# Output:
#   ScIGMA_example.h5            the cells, variants and empty droplets kept, in the layout of the Tapestri file
#                                (it is read by read_tapestri_h5() like the original file)
#   ScIGMA_example_vep.rds       the Ensembl VEP annotation of the variants of that file (needs the network once)
#
# What is kept (seed 2026, so that the file is the same each time):
#   - 400 cells drawn at random among the 1,313 cells of the file
#   - every variant that the filters of the application would keep on these cells (genotype called in at least
#     50 % of them and mutated in at least 1 %), the four TP53 variants that define the cell lines, and 400 other
#     variants drawn at random, so that the filtering step has something to remove
#   - the 127 amplicons and the 10 antibodies
#   - 2,000 empty droplets with 10 to 500 protein reads (the range that DSB uses as background)
#   - the metadata groups of the three assays, unchanged
#
# Usage: Rscript make_example_data.R <full file.h5> <output folder> [--no-annotation]
# The package must be installed (the annotation uses its internal functions).

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2L) {
    stop("Usage: Rscript make_example_data.R <full file.h5> <output folder> [--no-annotation]", call. = FALSE)
}
source_file <- normalizePath(args[[1L]], mustWork = TRUE)
out_dir <- args[[2L]]
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
with_annotation <- !"--no-annotation" %in% args

n_cells <- 400L
n_random_variants <- 400L
n_empty_droplets <- 2000L
tp53_variants <- c("chr17:7577581:A/G", "chr17:7578176:C/T", "chr17:7578211:C/T", "chr17:7578523:T/TG")
set.seed(2026)

read <- function(path, index = NULL) {
    value <- rhdf5::h5read(source_file, path, index = index, bit64conversion = "double")
    if (is.array(value) && length(dim(value)) == 1L) as.vector(value) else value
}

# ---- Cells and variants
barcodes <- read("/assays/dna_variants/ra/barcode")
variant_ids <- read("/assays/dna_variants/ca/id")
cells <- sort(sample(length(barcodes), n_cells))
genotype <- read("/assays/dna_variants/layers/NGT", index = list(NULL, cells))
called <- rowMeans(genotype != 3L)
mutated <- rowMeans(genotype == 1L | genotype == 2L)
informative <- which(called >= 0.5 & mutated >= 0.01)
tp53 <- match(tp53_variants, variant_ids)
if (anyNA(tp53)) stop("A TP53 variant is not in the file: ", paste(tp53_variants[is.na(tp53)], collapse = ", "), call. = FALSE)
others <- setdiff(seq_along(variant_ids), c(informative, tp53))
variants <- sort(unique(c(informative, tp53, sample(others, n_random_variants))))
message(length(informative), " variants pass the filters on these cells; ", length(variants), " variants are kept")
rm(genotype)

# ---- Empty droplets
protein_barcodes_all <- read("/all_barcodes/protein_read_counts/ra/barcode")
protein_counts_all <- read("/all_barcodes/protein_read_counts/layers/read_counts")
cell_barcodes <- barcodes[cells]
is_empty <- !protein_barcodes_all %in% barcodes & colSums(protein_counts_all) >= 10 & colSums(protein_counts_all) <= 500
empty <- sample(which(is_empty), min(n_empty_droplets, sum(is_empty)))
droplets <- sort(c(match(cell_barcodes, protein_barcodes_all), empty))
if (anyNA(droplets)) stop("Some cells are not in /all_barcodes/protein_read_counts", call. = FALSE)

# ---- Writing
target <- file.path(out_dir, "ScIGMA_example.h5")
if (file.exists(target)) file.remove(target)
rhdf5::h5createFile(target)
made_groups <- character()
make_group <- function(path) {
    parts <- strsplit(sub("^/", "", path), "/", fixed = TRUE)[[1L]]
    for (i in seq_along(parts)) {
        group <- paste0("/", paste(parts[seq_len(i)], collapse = "/"))
        if (!group %in% made_groups) {
            rhdf5::h5createGroup(target, group)
            made_groups <<- c(made_groups, group)
        }
    }
}
write_dataset <- function(path, value, chunk = NULL) {
    make_group(dirname(path))
    if (is.matrix(value)) {
        storage <- if (is.integer(value)) "integer" else "double"
        rhdf5::h5createDataset(target, path, dim(value), storage.mode = storage, chunk = chunk, level = if (is.null(chunk)) 0L else 9L)
    }
    rhdf5::h5write(value, target, path)
}
vector_of <- function(path, index) read(path)[index]
chunk_of <- function(value) pmin(dim(value), c(100L, 100L))

# dna_variants
for (field in c("ALT", "CHROM", "POS", "QUAL", "REF", "ado_gt_cells", "ado_rate", "amplicon", "filtered", "id")) {
    write_dataset(paste0("/assays/dna_variants/ca/", field), vector_of(paste0("/assays/dna_variants/ca/", field), variants))
}
for (layer in c("AF", "DP", "FILTER_MASK", "GQ", "NGT", "RGQ")) {
    value <- read(paste0("/assays/dna_variants/layers/", layer), index = list(variants, cells))
    write_dataset(paste0("/assays/dna_variants/layers/", layer), value, chunk_of(value))
}
for (field in c("barcode", "filtered", "sample_name")) {
    write_dataset(paste0("/assays/dna_variants/ra/", field), vector_of(paste0("/assays/dna_variants/ra/", field), cells))
}
# dna_read_counts (every amplicon)
for (field in c("CHROM", "end_pos", "id", "r1_counts", "r2_counts", "start_pos")) {
    write_dataset(paste0("/assays/dna_read_counts/ca/", field), read(paste0("/assays/dna_read_counts/ca/", field)))
}
value <- read("/assays/dna_read_counts/layers/read_counts", index = list(NULL, cells))
write_dataset("/assays/dna_read_counts/layers/read_counts", value, chunk_of(value))
for (field in c("barcode", "sample_name")) {
    write_dataset(paste0("/assays/dna_read_counts/ra/", field), vector_of(paste0("/assays/dna_read_counts/ra/", field), cells))
}
# protein_read_counts (every antibody)
for (field in c("antibody_id", "antibody_sequence", "id")) {
    write_dataset(paste0("/assays/protein_read_counts/ca/", field), read(paste0("/assays/protein_read_counts/ca/", field)))
    write_dataset(paste0("/all_barcodes/protein_read_counts/ca/", field), read(paste0("/all_barcodes/protein_read_counts/ca/", field)))
}
value <- read("/assays/protein_read_counts/layers/read_counts", index = list(NULL, cells))
write_dataset("/assays/protein_read_counts/layers/read_counts", value, chunk_of(value))
for (field in c("barcode", "sample_name")) {
    write_dataset(paste0("/assays/protein_read_counts/ra/", field), vector_of(paste0("/assays/protein_read_counts/ra/", field), cells))
}
# empty droplets
write_dataset("/all_barcodes/protein_read_counts/layers/read_counts", protein_counts_all[, droplets, drop = FALSE],
              chunk_of(protein_counts_all[, droplets, drop = FALSE]))
write_dataset("/all_barcodes/protein_read_counts/ra/barcode", protein_barcodes_all[droplets])
write_dataset("/all_barcodes/protein_read_counts/ra/sample_name", read("/all_barcodes/protein_read_counts/ra/sample_name")[droplets])
# metadata groups, unchanged (small datasets)
listing <- rhdf5::h5ls(source_file, recursive = TRUE)
metadata <- listing[listing$otype == "H5I_DATASET" & grepl("^/assays/[a-z_]+/metadata$", listing$group), ]
for (i in seq_len(nrow(metadata))) {
    path <- paste0(metadata$group[[i]], "/", metadata$name[[i]])
    write_dataset(path, rhdf5::h5read(source_file, path, bit64conversion = "double"))
}
rhdf5::h5closeAll()
message("Wrote ", target, " (", round(file.size(target) / 1024^2, 2), " MB)")

# ---- VEP annotation of the variants of the new file (needs the network once)
if (with_annotation) {
    kept_ids <- variant_ids[variants]
    annotation <- ScIGMA:::fetch_clinical_vep_annotations(kept_ids)
    saveRDS(annotation, file.path(out_dir, "ScIGMA_example_vep.rds"), compress = "xz")
    message("Annotation of ", length(unique(annotation$original_variant)), " of ", length(kept_ids), " variants written")
}
