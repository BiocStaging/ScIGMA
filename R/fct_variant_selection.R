# Pre-selection of the variants to study, before the filtering and the annotation.
#
# The raw `dna_variants` experiment of a Tapestri file holds tens of thousands of
# variants (27,719 in the Zenodo file). The user can restrict the filtering, and
# therefore the annotation, to a list of variants: a whitelist (file or pasted
# text) and/or a selection in an interactive table.

#' Split variant identifiers into chromosome, position and alleles
#'
#' Identifiers are `chr<chromosome>:<position>:<ref>/<alt>`; the alternative
#' allele of a deletion can be empty (`chr1:115256515:C/`). Anything else gives
#' `NA` fields.
#'
#' @param ids Character vector of variant identifiers.
#' @return A data frame with `chrom` (no "chr" prefix), `pos` (numeric), `ref`, `alt`.
#' @noRd
parse_variant_id <- function(ids) {
    ids <- as.character(ids)
    pattern <- "^(?:chr)?([0-9]+|[XYM]|MT):([0-9]+):([^/:]*)/([^/:]*)$"
    parts <- regmatches(
        ids,
        regexec(pattern, ids, ignore.case = TRUE, perl = TRUE)
    )
    fields <- vapply(
        parts,
        function(x) if (length(x) == 5L) x[2:5] else rep(NA_character_, 4L),
        character(4L)
    )
    fields <- matrix(fields, nrow = 4L)
    data.frame(
        chrom = normalize_chrom(fields[1L, ]),
        pos = as.numeric(fields[2L, ]),
        ref = fields[3L, ],
        alt = fields[4L, ],
        stringsAsFactors = FALSE
    )
}

#' Table of the raw variants, for the pre-selection
#'
#' @param mae A MultiAssayExperiment with a `dna_variants` experiment (and, to
#'   give the gene of each variant, the `amplicons` experiment).
#' @return A data frame with one row per variant, in the order of the file:
#'   `variant_id`, `gene` (the gene of its amplicon, `NA` if unknown), `chrom`,
#'   `pos`, `ref`, `alt`, `amplicon`.
#' @noRd
variant_selection_table <- function(mae) {
    row_data <- as.data.frame(
        SummarizedExperiment::rowData(mae[["dna_variants"]])
    )
    ids <- rownames(row_data)
    parsed <- parse_variant_id(ids)

    # Fields that the identifier does not give come from the columns of the file
    if ("chrom" %in% names(row_data)) {
        missing_chrom <- is.na(parsed$chrom)
        parsed$chrom[missing_chrom] <- normalize_chrom(
            row_data$chrom[missing_chrom]
        )
    }
    if ("pos" %in% names(row_data)) {
        missing_pos <- is.na(parsed$pos)
        parsed$pos[missing_pos] <- muffle_conditions(
            as.numeric(row_data$pos[missing_pos]),
            warnings = coercion_warnings()
        )
    }

    amplicon <- if ("amplicon" %in% names(row_data)) {
        as.character(row_data$amplicon)
    } else {
        rep(NA_character_, length(ids))
    }
    gene <- rep(NA_character_, length(ids))
    if ("amplicons" %in% names(mae) && !all(is.na(amplicon))) {
        amplicon_genes <- tryCatch(amplicon_gene_table(mae), error = function(e) NULL)
        if (!is.null(amplicon_genes)) {
            gene <- as.character(
                amplicon_genes$symbol[match(amplicon, amplicon_genes$dna_id)]
            )
            gene[gene %in% "Unknown"] <- NA_character_
        }
    }

    data.frame(
        variant_id = ids,
        gene = gene,
        chrom = parsed$chrom,
        pos = parsed$pos,
        ref = parsed$ref,
        alt = parsed$alt,
        amplicon = amplicon,
        stringsAsFactors = FALSE,
        row.names = NULL
    )
}

#' Raw prevalence of each variant, before any quality filter
#'
#' Counts, from the genotype layer (0 reference, 1 heterozygous, 2 homozygous,
#' 3 missing), the cells in which each variant is genotyped and the cells in
#' which it is mutated. The cells are read block by block, so the memory does not
#' depend on their number.
#'
#' @param mae A MultiAssayExperiment with a `dna_variants` experiment holding the
#'   `gt` assay.
#' @param block_cells Integer or `NULL`: cells per block (see
#'   `resolve_filter_block_cells()`).
#' @return A data frame with `variant_id`, `n_genotyped`, `n_mutated` and
#'   `pct_mutated` (percentage of the genotyped cells; `NA` if none).
#' @noRd
compute_raw_variant_prevalence <- function(mae, block_cells = NULL) {
    gt <- SummarizedExperiment::assay(mae[["dna_variants"]], "gt")
    num_variants <- nrow(gt)
    num_cells <- ncol(gt)

    cells_per_block <- resolve_filter_block_cells(block_cells, num_variants)
    n_genotyped <- numeric(num_variants)
    n_mutated <- numeric(num_variants)
    for (cells in split(
        seq_len(num_cells),
        ceiling(seq_len(num_cells) / cells_per_block)
    )) {
        genotypes <- as.matrix(gt[, cells, drop = FALSE])
        storage.mode(genotypes) <- "integer"
        n_genotyped <- n_genotyped +
            rowSums(!is.na(genotypes) & genotypes != 3L)
        n_mutated <- n_mutated +
            rowSums(!is.na(genotypes) & (genotypes == 1L | genotypes == 2L))
    }

    data.frame(
        variant_id = rownames(gt),
        n_genotyped = n_genotyped,
        n_mutated = n_mutated,
        pct_mutated = ifelse(
            n_genotyped > 0,
            100 * n_mutated / n_genotyped,
            NA_real_
        ),
        stringsAsFactors = FALSE,
        row.names = NULL
    )
}

#' Cells that carry at least one of the selected variants, before any filter
#'
#' A cell is affected when at least one of `variants` is mutated in it (genotype
#' 1 or 2 in the `gt` layer of the raw file; a missing genotype, 3 or `NA`, is not
#' a mutation). The share is relative to all the cells of the file, as the
#' `min.mut.cell.pt` threshold of the filter. Only the rows of the selected
#' variants are read, block by block, so the memory does not depend on the number
#' of cells.
#'
#' @param mae A MultiAssayExperiment with a `dna_variants` experiment holding the
#'   `gt` assay (the raw one: the quality filters are not applied).
#' @param variants Character vector of variant identifiers (row names of `gt`).
#' @param block_cells Integer or `NULL`: cells per block (see
#'   `resolve_filter_block_cells()`).
#' @return A list: `n_cells` (cells of the file), `n_affected` (cells with at
#'   least one mutated selected variant) and `pct_affected` (`NA` without cells).
#' @noRd
selected_variants_affected_cells <- function(mae, variants, block_cells = NULL) {
    gt <- SummarizedExperiment::assay(mae[["dna_variants"]], "gt")
    variants <- unique(as.character(variants))
    if (length(variants) == 0L) {
        stop("The variant selection is empty.", call. = FALSE)
    }
    unknown <- setdiff(variants, rownames(gt))
    if (length(unknown) > 0L) {
        stop(
            "Unknown variants in the selection (",
            length(unknown),
            "): ",
            paste(utils::head(unknown, 5L), collapse = ", "),
            if (length(unknown) > 5L) ", ...",
            call. = FALSE
        )
    }
    rows <- sort(match(variants, rownames(gt)))
    num_cells <- ncol(gt)

    cells_per_block <- resolve_filter_block_cells(block_cells, length(rows))
    affected <- logical(num_cells)
    for (cells in split(
        seq_len(num_cells),
        ceiling(seq_len(num_cells) / cells_per_block)
    )) {
        genotypes <- as.matrix(gt[rows, cells, drop = FALSE])
        storage.mode(genotypes) <- "integer"
        affected[cells] <- colSums(
            !is.na(genotypes) & (genotypes == 1L | genotypes == 2L)
        ) > 0
    }

    n_affected <- sum(affected)
    list(
        n_cells = num_cells,
        n_affected = n_affected,
        pct_affected = if (num_cells > 0L) {
            100 * n_affected / num_cells
        } else {
            NA_real_
        }
    )
}

#' Read a whitelist file
#'
#' Plain text (one entry per line, several per line allowed) or a delimited file
#' (`.csv`, `.tsv`): when the first line is a header (`variant_id`, `id`,
#' `variant`, `gene`, `symbol`, ...), the first column is used. A byte-order mark
#' and Windows line endings are removed.
#'
#' @param path Path of the file.
#' @return A character vector of lines, for `parse_variant_whitelist()`.
#' @noRd
read_variant_whitelist <- function(path) {
    connection <- file(path, encoding = "UTF-8-BOM")
    on.exit(close(connection), add = TRUE)
    lines <- gsub("\r", "", readLines(connection, warn = FALSE), fixed = TRUE)

    delimited <- tolower(tools::file_ext(path)) %in% c("csv", "tsv", "tab")
    if (delimited && length(lines) >= 2L) {
        first_column <- trimws(vapply(
            strsplit(lines, "[,;\t]"),
            function(fields) if (length(fields) > 0L) fields[[1L]] else "",
            character(1L)
        ))
        header_names <- c(
            "variant", "variant_id", "variants", "id", "gene", "genes",
            "symbol", "name", "chrom", "chr", "position"
        )
        if (tolower(first_column[[1L]]) %in% header_names) {
            lines <- first_column[-1L]
        }
    }
    lines
}

#' Match a whitelist with the table of the variants
#'
#' @description
#' Entries are separated by line breaks, spaces, tabs, commas or semicolons;
#' empty lines and everything after a `#` are ignored; matching ignores the case
#' and the `chr` prefix. An entry is
#' - a variant identifier (`chr1:115256513:G/A`, deletions as `chr1:115256515:C/`);
#' - a position (`chr1:115256513`): all the variants at this position;
#' - a region (`chr1:115256500-115256600`, bounds included);
#' - a gene symbol: all the variants of the amplicons of this gene.
#'
#' @param lines Character vector (lines of a file or pasted text).
#' @param variant_table Data frame from [variant_selection_table()].
#' @return A list: `ids` (matched variants, in the order of the table),
#'   `unmatched` (entries that match nothing), `summary` (one row per matched
#'   entry: `token`, `type`, `n_variants`), `by_type` (number of entries matched
#'   by type) and `n_tokens`.
#' @noRd
parse_variant_whitelist <- function(lines, variant_table) {
    lines <- gsub("\ufeff", "", as.character(lines), fixed = TRUE)
    lines <- trimws(sub("#.*$", "", gsub("\r", "", lines, fixed = TRUE)))
    lines <- lines[nzchar(lines)]
    tokens <- unique(unlist(strsplit(lines, "[,;[:space:]]+")))
    tokens <- tokens[!is.na(tokens) & nzchar(tokens)]

    strip_chr <- function(x) tolower(sub("^chr", "", x, ignore.case = TRUE))
    id_key <- strip_chr(variant_table$variant_id)
    chrom <- normalize_chrom(variant_table$chrom)
    pos <- as.numeric(variant_table$pos)
    gene_key <- toupper(variant_table$gene)

    chrom_pattern <- "(?:chr)?([0-9]+|[XYM]|MT)"
    position_pattern <- paste0("^", chrom_pattern, ":([0-9]+)$")
    region_pattern <- paste0("^", chrom_pattern, ":([0-9]+)-([0-9]+)$")

    hits <- vector("list", length(tokens))
    types <- rep(NA_character_, length(tokens))
    for (i in seq_along(tokens)) {
        token <- tokens[[i]]
        rows <- which(id_key == strip_chr(token))
        type <- "variant_id"
        if (length(rows) == 0L) {
            region <- regmatches(
                token,
                regexec(region_pattern, token, ignore.case = TRUE, perl = TRUE)
            )[[1L]]
            position <- regmatches(
                token,
                regexec(position_pattern, token, ignore.case = TRUE, perl = TRUE)
            )[[1L]]
            if (length(region) == 4L) {
                start <- as.numeric(region[[3L]])
                end <- as.numeric(region[[4L]])
                rows <- which(
                    chrom %in% normalize_chrom(region[[2L]]) &
                        !is.na(pos) &
                        pos >= start &
                        pos <= end
                )
                type <- "region"
            } else if (length(position) == 3L) {
                rows <- which(
                    chrom %in% normalize_chrom(position[[2L]]) &
                        pos %in% as.numeric(position[[3L]])
                )
                type <- "position"
            } else {
                rows <- which(gene_key %in% toupper(token))
                type <- "gene"
            }
        }
        if (length(rows) > 0L) {
            hits[[i]] <- rows
            types[[i]] <- type
        }
    }

    matched <- !vapply(hits, is.null, logical(1L))
    all_rows <- sort(unique(unlist(hits)))
    list(
        ids = variant_table$variant_id[all_rows],
        unmatched = tokens[!matched],
        summary = data.frame(
            token = tokens[matched],
            type = types[matched],
            n_variants = vapply(hits[matched], length, integer(1L)),
            stringsAsFactors = FALSE
        ),
        by_type = vapply(
            c(variant_id = "variant_id", position = "position", region = "region", gene = "gene"),
            function(type) sum(types[matched] == type),
            integer(1L)
        ),
        n_tokens = length(tokens)
    )
}

#' Table shown to the user to search and select variants
#'
#' @param variant_table Data frame from [variant_selection_table()].
#' @param prevalence `NULL` or the data frame from
#'   [compute_raw_variant_prevalence()]: its columns are added when present.
#' @return A data frame, in the order of `variant_table`.
#' @noRd
variant_selection_display_table <- function(variant_table, prevalence = NULL) {
    display <- variant_table[
        ,
        c("variant_id", "gene", "chrom", "pos", "ref", "alt", "amplicon")
    ]
    if (!is.null(prevalence)) {
        matched <- match(display$variant_id, prevalence$variant_id)
        display$n_genotyped <- prevalence$n_genotyped[matched]
        display$n_mutated <- prevalence$n_mutated[matched]
        display$pct_mutated <- round(prevalence$pct_mutated[matched], 2)
    }
    display
}
