# Gene annotation of the CNV amplicons.
#
# Each amplicon is mapped once, at loading time, to a single gene that is stored
# in the rowData of the `amplicons` experiment (columns `symbol`, `gene_source`,
# `n_genes_overlapping` and `genes_all`). Every consumer (CNV plots, COMPASS
# regions) reads these columns instead of annotating again.

# Cache of the EnsDb gene tables, one per genome build.
.scigma_cache <- new.env(parent = emptyenv())

#' Normalize a genome build name
#'
#' @param build Character. E.g. "hg19", "GRCh37", "hg38", "GRCh38".
#' @return "hg19", "hg38" or `NA_character_` when the build is not supported.
#' @noRd
normalize_genome_build <- function(build) {
    if (is.null(build) || length(build) == 0L || is.na(build[1])) {
        return(NA_character_)
    }
    key <- tolower(as.character(build[1]))
    if (key %in% c("hg19", "grch37")) {
        "hg19"
    } else if (key %in% c("hg38", "grch38")) {
        "hg38"
    } else {
        NA_character_
    }
}

#' Normalize chromosome names (no "chr" prefix, "MT" for the mitochondrion)
#'
#' @param chrom Character vector.
#' @return Character vector, e.g. "1", "X", "MT".
#' @noRd
normalize_chrom <- function(chrom) {
    chrom <- sub("^chr", "", as.character(chrom), ignore.case = TRUE)
    chrom <- ifelse(grepl("^[0-9]+$", chrom), chrom, toupper(chrom))
    chrom[chrom == "M"] <- "MT"
    chrom
}

#' Rank chromosomes in genomic order (1..22, X, Y, MT, then anything else)
#'
#' @param chrom Character vector.
#' @return Integer vector usable with `order()`.
#' @noRd
chrom_rank <- function(chrom) {
    chrom <- normalize_chrom(chrom)
    standard <- c(as.character(seq_len(22)), "X", "Y", "MT")
    rank <- match(chrom, standard)
    other <- is.na(rank)
    rank[other] <- length(standard) +
        match(chrom[other], sort(unique(chrom[other]), method = "radix"))
    rank
}

#' Gene table of an Ensembl database, cached per genome build
#'
#' @param build Character. "hg19" (EnsDb v75) or "hg38" (EnsDb v86).
#' @return A `GRanges` with `gene_id`, `symbol` and `gene_biotype`.
#' @importFrom EnsDb.Hsapiens.v75 EnsDb.Hsapiens.v75
#' @importFrom EnsDb.Hsapiens.v86 EnsDb.Hsapiens.v86
#' @importFrom ensembldb genes
#' @noRd
get_ensembl_genes <- function(build) {
    key <- normalize_genome_build(build)
    if (is.na(key)) {
        stop(
            "Unsupported genome build '",
            build,
            "' (use hg19 or hg38).",
            call. = FALSE
        )
    }
    if (is.null(.scigma_cache[[key]])) {
        edb <- if (key == "hg19") EnsDb.Hsapiens.v75 else EnsDb.Hsapiens.v86
        .scigma_cache[[key]] <- genes(
            edb,
            columns = c("gene_id", "symbol", "gene_biotype")
        )
    }
    .scigma_cache[[key]]
}

#' Resolve one gene per amplicon
#'
#' @description
#' The gene of an amplicon is chosen among the Ensembl genes that overlap it,
#' `LRG_*` records being ignored, with this order of precedence:
#' 1. a field of the amplicon ID (split on `_`) equal, ignoring case, to the
#'    symbol of an overlapping gene (the vendor panel names its targets in the
#'    ID, e.g. `AML_v2_NRAS_115256512`): `gene_source = "panel_id"`;
#' 2. otherwise the protein-coding gene with the largest overlap:
#'    `"ensembl_protein_coding"`;
#' 3. otherwise the gene of another biotype with the largest overlap:
#'    `"ensembl_other"`;
#' 4. otherwise `symbol = "Unknown"`, `gene_source = "none"`.
#' Ties are broken by the symbol, alphabetically, so the result is deterministic.
#'
#' @param amplicons A data frame with `dna_id`, `chrom`, `start_pos`, `end_pos`.
#' @param build Genome build, see [normalize_genome_build()]. Only used when
#'   `genes_gr` is `NULL`. A missing build falls back to hg19 with a warning.
#' @param genes_gr Optional `GRanges` with `gene_id`, `symbol` and
#'   `gene_biotype` (mainly for tests); by default the Ensembl genes of `build`.
#'
#' @return `amplicons` with the added columns `symbol`, `gene_source`,
#'   `n_genes_overlapping` (distinct non-LRG genes) and `genes_all`
#'   (their symbols, `;`-separated).
#' @importFrom GenomicRanges GRanges findOverlaps
#' @importFrom IRanges IRanges
#' @importFrom S4Vectors queryHits subjectHits
#' @noRd
resolve_amplicon_genes <- function(amplicons, build = NULL, genes_gr = NULL) {
    amplicons <- as.data.frame(amplicons)
    n <- nrow(amplicons)

    amplicons$symbol <- rep("Unknown", n)
    amplicons$gene_source <- rep("none", n)
    amplicons$n_genes_overlapping <- rep(0L, n)
    amplicons$genes_all <- rep(NA_character_, n)

    if (n == 0L) {
        return(amplicons)
    }

    if (is.null(genes_gr)) {
        if (is.null(build) || is.na(normalize_genome_build(build))) {
            warning(
                "Genome build missing or unsupported ('",
                if (is.null(build)) "NULL" else build,
                "'): assuming hg19.",
                call. = FALSE
            )
            build <- "hg19"
        }
        genes_gr <- tryCatch(
            get_ensembl_genes(build),
            error = function(e) {
                warning(
                    "Gene annotation unavailable (",
                    conditionMessage(e),
                    "): amplicons are left unannotated.",
                    call. = FALSE
                )
                NULL
            }
        )
    }
    if (is.null(genes_gr)) {
        return(amplicons)
    }

    query <- GRanges(
        seqnames = normalize_chrom(amplicons$chrom),
        ranges = IRanges(
            start = as.numeric(amplicons$start_pos),
            end = as.numeric(amplicons$end_pos)
        )
    )
    # Amplicons on sequences absent from the genes (or the reverse) are expected
    overlaps <- muffle_conditions(findOverlaps(query, genes_gr), warnings = "combined objects")
    q_hit <- queryHits(overlaps)
    g_hit <- subjectHits(overlaps)

    hits <- data.frame(
        query = q_hit,
        symbol = as.character(genes_gr$symbol[g_hit]),
        biotype = as.character(genes_gr$gene_biotype[g_hit]),
        gene_id = as.character(genes_gr$gene_id[g_hit]),
        overlap = pmin(
            GenomicRanges::end(query)[q_hit],
            GenomicRanges::end(genes_gr)[g_hit]
        ) -
            pmax(
                GenomicRanges::start(query)[q_hit],
                GenomicRanges::start(genes_gr)[g_hit]
            ) +
            1,
        stringsAsFactors = FALSE
    )
    is_lrg <- hits$biotype %in% "LRG_gene" | startsWith(hits$symbol, "LRG_")
    hits <- hits[!is_lrg & !is.na(hits$symbol) & nzchar(hits$symbol), ]

    id_fields <- strsplit(as.character(amplicons$dna_id), "_", fixed = TRUE)
    best <- function(h) {
        # radix ordering compares strings in the C locale: same result everywhere
        h[order(-h$overlap, h$symbol, h$gene_id, method = "radix"), , drop = FALSE][1L, ]
    }

    for (i in unique(hits$query)) {
        h <- hits[hits$query == i, , drop = FALSE]
        amplicons$n_genes_overlapping[i] <- length(unique(h$gene_id))
        amplicons$genes_all[i] <- paste(
            sort(unique(h$symbol), method = "radix"),
            collapse = ";"
        )

        panel <- h[tolower(h$symbol) %in% tolower(id_fields[[i]]), , drop = FALSE]
        coding <- h[h$biotype %in% "protein_coding", , drop = FALSE]
        if (nrow(panel) > 0L) {
            chosen <- best(panel)
            source <- "panel_id"
        } else if (nrow(coding) > 0L) {
            chosen <- best(coding)
            source <- "ensembl_protein_coding"
        } else {
            chosen <- best(h)
            source <- "ensembl_other"
        }
        amplicons$symbol[i] <- chosen$symbol
        amplicons$gene_source[i] <- source
    }

    amplicons
}

#' Amplicon table with the gene resolved for each amplicon
#'
#' @description
#' Returns `rowData(mae[["amplicons"]])` as a data frame. The gene columns are
#' normally added when the file is loaded; an object created without them
#' (older object, hand-built MAE) is annotated on the fly.
#'
#' @param mae A MultiAssayExperiment with an `amplicons` experiment.
#' @return A data frame with `dna_id`, `chrom`, `start_pos`, `end_pos`,
#'   `symbol`, `gene_source`, `n_genes_overlapping` and `genes_all`.
#' @noRd
amplicon_gene_table <- function(mae) {
    table <- as.data.frame(SummarizedExperiment::rowData(mae[["amplicons"]]))
    if (!"symbol" %in% colnames(table)) {
        table <- resolve_amplicon_genes(
            table,
            build = S4Vectors::metadata(mae)$genome_version
        )
    }
    table
}
