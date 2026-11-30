#!/usr/bin/env Rscript
# Published copy ratios of the four lines (README.md, "Copy number"): the DepMap release of
# validation.yml is downloaded (checked by MD5), the segments of the default DNA profile of each
# line are placed on the genes of the panel (GRCh38, EnsDb.Hsapiens.v86) and turned into the copy
# numbers that the CNV tab should find against the reference line. Needs internet access (the
# public figshare files; nothing about the user is sent). Run from reproducibility/:
#   Rscript validation/cnv/R/42_cnv_reference.R --out=<folder of 40_cnv_prepare.R>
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
if (file.exists(file.path(out, "cnv_reference.csv"))) {
    stop("The reference has been made in this folder already.", call. = FALSE)
}
load_scigma()
prepared <- readRDS(file.path(out, "cnv_inputs.rds"))
depmap <- cfg$cnv$depmap

# ---- Download, checked against the MD5 of the release
folder <- file.path(out, "depmap")
dir.create(folder, showWarnings = FALSE)
fetch <- function(entry, name) {
    path <- file.path(folder, name)
    status <- utils::download.file(entry$url, path, mode = "wb", quiet = TRUE)
    if (!identical(as.integer(status), 0L) || !file.exists(path)) {
        stop("Download failed: ", entry$url, call. = FALSE)
    }
    md5 <- unname(tools::md5sum(path))
    if (!identical(md5, entry$md5)) {
        stop(sprintf("MD5 of %s is %s, expected %s.", name, md5, entry$md5), call. = FALSE)
    }
    path
}
old_timeout <- options(timeout = max(600, getOption("timeout")))
profiles_path <- fetch(depmap$profiles, "OmicsDefaultModelProfiles.csv")
segments_path <- fetch(depmap$segments, "OmicsCNSegmentsProfile.csv")
options(old_timeout)

models <- unlist(depmap$models)
profiles <- utils::read.csv(profiles_path, stringsAsFactors = FALSE)
profiles <- profiles[profiles$ProfileType == "dna" & profiles$ModelID %in% models, ]
profile_of <- stats::setNames(profiles$ProfileID[match(models, profiles$ModelID)], names(models))
if (anyNA(profile_of)) {
    stop("No DNA profile for: ", paste(names(profile_of)[is.na(profile_of)], collapse = ", "), call. = FALSE)
}
segments <- utils::read.csv(segments_path, stringsAsFactors = FALSE)
segments <- segments[segments$ProfileID %in% profile_of, ]

# ---- Genes of the panel on GRCh38 (Ensembl genes; LRG records left out)
symbols <- sort(unique(stats::na.omit(prepared$genes)))
ensdb <- EnsDb.Hsapiens.v86::EnsDb.Hsapiens.v86
ranges <- ensembldb::genes(ensdb, filter = AnnotationFilter::GeneNameFilter(symbols), columns = c("gene_id", "gene_name"))
ranges <- ranges[startsWith(ranges$gene_id, "ENSG") & as.character(GenomicRanges::seqnames(ranges)) %in% c(1:22, "X", "Y")]
gene_table <- do.call(rbind, lapply(split(seq_along(ranges), ranges$gene_name), function(i) {
    data.frame(
        symbol = ranges$gene_name[i[1L]],
        chrom = as.character(GenomicRanges::seqnames(ranges))[i[1L]],
        start = min(GenomicRanges::start(ranges)[i]),
        end = max(GenomicRanges::end(ranges)[i]),
        stringsAsFactors = FALSE
    )
}))
missing_genes <- setdiff(symbols, gene_table$symbol)
if (length(missing_genes) > 0L) {
    warning("Genes not found in EnsDb.Hsapiens.v86: ", paste(missing_genes, collapse = ", "), call. = FALSE)
}

ratio <- v("validation_segment_gene_ratio")(segments, gene_table, profile_of)
expected <- v("validation_cnv_expected")(ratio, prepared$ref_line, prepared$genes)
reference <- data.frame(
    gene = rep(rownames(ratio), ncol(ratio)),
    line = rep(colnames(ratio), each = nrow(ratio)),
    depmap_ratio = as.vector(ratio),
    expected_ploidy = as.vector(expected[rownames(ratio), colnames(ratio)]),
    stringsAsFactors = FALSE
)
utils::write.csv(reference, file.path(out, "cnv_reference.csv"), row.names = FALSE)
utils::write.csv(gene_table, file.path(out, "cnv_reference_genes.csv"), row.names = FALSE)
writeLines(
    c(
        paste("Release:", depmap$release),
        paste("DOI:", depmap$doi),
        "License: CC BY 4.0",
        paste("Retrieved:", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
        sprintf("%s %s (MD5 %s)", basename(profiles_path), depmap$profiles$url, depmap$profiles$md5),
        sprintf("%s %s (MD5 %s)", basename(segments_path), depmap$segments$url, depmap$segments$md5),
        paste("Profiles:", paste(sprintf("%s %s %s", names(models), models, profile_of), collapse = "; ")),
        "Genes: EnsDb.Hsapiens.v86 (GRCh38), Ensembl genes of the standard chromosomes"
    ),
    file.path(out, "cnv_reference_source.txt")
)
message("Reference written to ", out)
