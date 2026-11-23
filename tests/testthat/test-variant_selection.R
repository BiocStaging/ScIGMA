# Pre-selection of the variants before the filtering and the annotation.

selection_table <- function() {
    data.frame(
        variant_id = c(
            "chr1:100:A/G", "chr1:100:A/T", "chr1:105:C/", "chr2:200:G/A",
            "chrX:50:T/C", "chr1:300:G/C", "chr1:112:T/A"
        ),
        gene = c("NRAS", "NRAS", "NRAS", "TP53", "BCOR", NA, "KRAS"),
        chrom = c("1", "1", "1", "2", "X", "1", "1"),
        pos = c(100, 100, 105, 200, 50, 300, 112),
        stringsAsFactors = FALSE
    )
}

test_that("identifiers are split into chromosome, position and alleles", {
    parsed <- parse_variant_id(c(
        "chr1:115256513:G/A", "chrX:50:T/C", "chr1:115256515:C/",
        "chr7:5:AT/A", "chrMT:16:A/G", "not a variant", NA
    ))
    expect_identical(parsed$chrom, c("1", "X", "1", "7", "MT", NA, NA))
    expect_identical(parsed$pos, c(115256513, 50, 115256515, 5, 16, NA, NA))
    expect_identical(parsed$ref, c("G", "T", "C", "AT", "A", NA, NA))
    expect_identical(parsed$alt, c("A", "C", "", "A", "G", NA, NA)) # empty alternative allele
})

test_that("each kind of whitelist entry matches the right variants", {
    table <- selection_table()
    ids <- function(...) parse_variant_whitelist(c(...), table)$ids

    # Identifier: case and chr prefix are ignored; a deletion has an empty allele
    expect_identical(ids("chr1:100:A/G"), "chr1:100:A/G")
    expect_identical(ids("CHR1:100:a/t", "x:50:t/c"), c("chr1:100:A/T", "chrX:50:T/C"))
    expect_identical(ids("1:105:C/"), "chr1:105:C/")
    # Position: every allele at that position
    expect_identical(ids("chr1:100"), c("chr1:100:A/G", "chr1:100:A/T"))
    expect_identical(ids("1:105"), "chr1:105:C/")
    # Region: bounds included, same chromosome only
    expect_identical(
        ids("chr1:100-112"),
        c("chr1:100:A/G", "chr1:100:A/T", "chr1:105:C/", "chr1:112:T/A")
    )
    expect_identical(ids("chr1:101-111"), "chr1:105:C/")
    expect_identical(ids("chr2:1-1000"), "chr2:200:G/A")
    # Gene: case ignored, a variant without gene is never matched by a gene
    expect_identical(
        ids("nras"),
        c("chr1:100:A/G", "chr1:100:A/T", "chr1:105:C/")
    )
    expect_identical(ids("TP53, BCOR"), c("chr2:200:G/A", "chrX:50:T/C"))
})

test_that("the result is in the order of the table, without duplicates, and reports what it did not find", {
    table <- selection_table()
    result <- parse_variant_whitelist(
        c(
            "# a comment line",
            "",
            "BCOR  chr1:100:A/G;NRAS # trailing comment",
            "chr1:100:A/G",
            "UNKNOWN1, chr9:9:A/C, chr1:999, chr1:110-90"
        ),
        table
    )
    expect_identical(
        result$ids,
        c("chr1:100:A/G", "chr1:100:A/T", "chr1:105:C/", "chrX:50:T/C")
    )
    # The reversed region matches nothing; nothing is lost silently
    expect_identical(
        result$unmatched,
        c("UNKNOWN1", "chr9:9:A/C", "chr1:999", "chr1:110-90")
    )
    expect_identical(result$n_tokens, 7L)
    expect_identical(
        result$by_type,
        c(variant_id = 1L, position = 0L, region = 0L, gene = 2L)
    )
    expect_identical(result$summary$token, c("BCOR", "chr1:100:A/G", "NRAS"))
    expect_identical(result$summary$n_variants, c(1L, 1L, 3L))
    expect_identical(parse_variant_whitelist(character(), table)$ids, character())
    expect_identical(parse_variant_whitelist("", table)$n_tokens, 0L)
})

test_that("whitelist files are read with their headers, byte-order marks and Windows line endings", {
    table <- selection_table()
    write_bytes <- function(name, text) {
        path <- file.path(tempdir(), name)
        writeBin(charToRaw(text), path)
        path
    }
    bom <- "\xEF\xBB\xBF"

    plain <- write_bytes("list.txt", paste0(bom, "chr1:100:A/G\r\nTP53\r\n\r\n# comment\r\n"))
    expect_identical(
        parse_variant_whitelist(read_variant_whitelist(plain), table)$ids,
        c("chr1:100:A/G", "chr2:200:G/A")
    )

    csv <- write_bytes("list.csv", "variant_id,note\nchr1:100:A/T,hotspot\nchrX:50:T/C,x\n")
    expect_identical(read_variant_whitelist(csv), c("chr1:100:A/T", "chrX:50:T/C"))

    # No header: every entry of the line counts (a gene list on one line)
    genes <- write_bytes("genes.csv", "NRAS,KRAS,TP53\n")
    expect_identical(
        parse_variant_whitelist(read_variant_whitelist(genes), table)$ids,
        c("chr1:100:A/G", "chr1:100:A/T", "chr1:105:C/", "chr2:200:G/A", "chr1:112:T/A")
    )

    tsv <- write_bytes("list.tsv", "Gene\tcount\nBCOR\t3\n")
    expect_identical(read_variant_whitelist(tsv), "BCOR")
})

test_that("the table of the raw variants gives the gene of the amplicon and the parsed identifier", {
    amplicons <- S4Vectors::DataFrame(
        dna_id = c("AML_NRAS_1", "AML_TP53_1"),
        chrom = c("1", "17"),
        start_pos = c(100, 7500000),
        end_pos = c(200, 7500100),
        symbol = c("NRAS", "Unknown"),
        row.names = c("AML_NRAS_1", "AML_TP53_1")
    )
    ids <- c("chr1:115256513:G/A", "chr1:115256515:C/", "chr17:7500050:C/T")
    variants <- SingleCellExperiment::SingleCellExperiment(
        assays = list(gt = matrix(0L, 3, 2, dimnames = list(ids, c("c1", "c2")))),
        rowData = S4Vectors::DataFrame(
            amplicon = c("AML_NRAS_1", "AML_NRAS_1", "AML_TP53_1"),
            chrom = c("1", "1", "17"),
            pos = c(115256513, 115256515, 7500050),
            row.names = ids
        )
    )
    mae <- MultiAssayExperiment::MultiAssayExperiment(
        experiments = list(
            dna_variants = variants,
            amplicons = SummarizedExperiment::SummarizedExperiment(
                assays = list(counts = matrix(1L, 2, 2, dimnames = list(rownames(amplicons), c("c1", "c2")))),
                rowData = amplicons
            )
        ),
        colData = S4Vectors::DataFrame(row.names = c("c1", "c2"))
    )

    table <- variant_selection_table(mae)
    expect_identical(table$variant_id, ids)
    expect_identical(table$gene, c("NRAS", "NRAS", NA)) # "Unknown" is not a gene
    expect_identical(table$chrom, c("1", "1", "17"))
    expect_identical(table$pos, c(115256513, 115256515, 7500050))
    expect_identical(table$ref, c("G", "C", "C"))
    expect_identical(table$alt, c("A", "", "T"))
    expect_identical(table$amplicon, c("AML_NRAS_1", "AML_NRAS_1", "AML_TP53_1"))
})

test_that("the raw prevalence counts the genotyped and the mutated cells, whatever the block size", {
    data <- filter_test_data(n_variants = 60, n_cells = 150, seed = 3)
    for (backing in c("memory", "hdf5")) {
        mae <- filter_test_object(data, backing = backing)$mae
        expected_genotyped <- rowSums(data$gt != 3L)
        expected_mutated <- rowSums(data$gt == 1L | data$gt == 2L)

        for (block in list(NULL, 1, 7, 64, 150)) {
            prevalence <- compute_raw_variant_prevalence(mae, block_cells = block)
            expect_identical(prevalence$variant_id, rownames(mae[["dna_variants"]]))
            expect_equal(prevalence$n_genotyped, unname(expected_genotyped))
            expect_equal(prevalence$n_mutated, unname(expected_mutated))
            expect_equal(
                prevalence$pct_mutated,
                unname(100 * expected_mutated / expected_genotyped)
            )
        }
    }
    # A variant that is never genotyped has no percentage
    expect_true(is.na(compute_raw_variant_prevalence(
        filter_test_object(filter_test_data(60, 150, seed = 3))$mae
    )$pct_mutated[1]))
})

test_that("the affected cells are those with at least one mutated selected variant", {
    # 20 cells: chr1:100:A/G is HET in c1-c10; chr1:100:A/T is HOM in c1-c2, reference in
    # c3-c10 and missing elsewhere; chr1:130:C/ is missing everywhere; the others are reference
    mae <- selection_test_object()$mae_raw
    affected <- function(...) selected_variants_affected_cells(mae, c(...))

    expect_identical(affected("chr1:100:A/G")$n_affected, 10L)
    expect_identical(affected("chr1:100:A/G")$n_cells, 20L)
    expect_equal(affected("chr1:100:A/G")$pct_affected, 50)
    expect_equal(affected("chr1:100:A/T")$pct_affected, 10)
    # The union of the cells, not the sum (12 cells, 60 %): c1-c2 carry both
    expect_identical(affected("chr1:100:A/G", "chr1:100:A/T")$n_affected, 10L)
    expect_equal(affected("chr1:100:A/G", "chr1:100:A/T")$pct_affected, 50)
    # Missing and reference calls are not mutations
    expect_identical(affected("chr1:130:C/")$n_affected, 0L)
    expect_equal(affected("chr2:500:C/T")$pct_affected, 0)
    expect_equal(affected("chr1:130:C/", "chr2:500:C/T", "chr2:520:G/A")$pct_affected, 0)
    # The order and the repeats of the identifiers do not matter
    expect_identical(
        affected("chr1:100:A/T", "chr1:100:A/G", "chr1:100:A/T"),
        affected("chr1:100:A/G", "chr1:100:A/T")
    )
})

test_that("the affected cells match a recount, whatever the block size and the storage", {
    data <- filter_test_data(n_variants = 60, n_cells = 150, seed = 3)
    mutated <- data$gt == 1L | data$gt == 2L
    selections <- list(
        c(1L),
        c(3L, 10L, 40L),
        c(40L, 10L, 3L, 10L),
        seq_len(60L)
    )
    for (backing in c("memory", "hdf5")) {
        mae <- filter_test_object(data, backing = backing)$mae
        for (rows in selections) {
            expected <- sum(colSums(mutated[unique(rows), , drop = FALSE]) > 0)
            for (block in list(NULL, 1, 7, 64, 150)) {
                result <- selected_variants_affected_cells(
                    mae,
                    sprintf("v%03d", rows),
                    block_cells = block
                )
                expect_identical(result$n_affected, as.integer(expected))
                expect_identical(result$n_cells, 150L)
                expect_equal(result$pct_affected, 100 * expected / 150)
            }
        }
    }
    # A variant that is never genotyped affects no cell
    mae <- filter_test_object(data)$mae
    expect_identical(selected_variants_affected_cells(mae, "v001")$n_affected, 0L)
})

test_that("an NA genotype is not a mutation", {
    gt <- matrix(
        c(1L, NA, 3L, 0L, 2L, NA),
        nrow = 2,
        byrow = TRUE,
        dimnames = list(c("chr1:1:A/G", "chr1:2:C/T"), c("a", "b", "c"))
    )
    mae <- MultiAssayExperiment::MultiAssayExperiment(
        experiments = list(
            dna_variants = SingleCellExperiment::SingleCellExperiment(assays = list(gt = gt))
        ),
        colData = S4Vectors::DataFrame(row.names = c("a", "b", "c"))
    )
    # chr1:1:A/G: a HET, b NA, c missing; chr1:2:C/T: a reference, b HOM, c NA
    expect_identical(selected_variants_affected_cells(mae, "chr1:1:A/G")$n_affected, 1L)
    expect_identical(selected_variants_affected_cells(mae, "chr1:2:C/T")$n_affected, 1L)
    expect_identical(
        selected_variants_affected_cells(mae, rownames(gt))$n_affected,
        2L
    )
})

test_that("an empty or unknown selection is an error", {
    mae <- selection_test_object()$mae_raw
    expect_error(selected_variants_affected_cells(mae, character()), "selection is empty")
    expect_error(
        selected_variants_affected_cells(mae, c("chr1:100:A/G", "chr9:9:A/C")),
        "Unknown variants in the selection \\(1\\): chr9:9:A/C"
    )
    expect_error(
        selected_variants_affected_cells(mae, sprintf("chr9:%d:A/C", 1:7)),
        "\\(7\\): chr9:1:A/C.*, \\.\\.\\."
    )
})
