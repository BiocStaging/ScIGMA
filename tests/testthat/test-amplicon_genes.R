synthetic_genes <- function() {
    GenomicRanges::GRanges(
        seqnames = c("1", "1", "1", "2", "2", "3", "3", "4", "4"),
        ranges = IRanges::IRanges(
            start = c(100, 100, 5000, 100, 100, 100, 1000, 1, 100),
            end = c(900, 400, 6000, 900, 150, 900, 2000, 10000, 150)
        ),
        symbol = c("NRAS", "LRG_92", "NRASAS1", "KIT", "TET2", "XYZ", "LRG_5", "BIG", "SMALL"),
        gene_biotype = c(
            "protein_coding", "LRG_gene", "lncRNA", "protein_coding", "protein_coding",
            "lncRNA", "LRG_gene", "lncRNA", "protein_coding"
        ),
        gene_id = paste0("G", 1:9)
    )
}

test_that("resolve_amplicon_genes() applies the precedence rules", {
    amplicons <- data.frame(
        dna_id = c("AML_v2_NRAS_150", "AMPL1_kit_2", "AMPL2", "AMPL3", "AMPL4", "AMPL5", "AMPL6", "AMPL7"),
        chrom = c("1", "chr2", "2", "3", "1", "1", "3", "4"),
        start_pos = c(150, 120, 100, 120, 7000, 5100, 1100, 100),
        end_pos = c(300, 180, 140, 200, 7100, 5200, 1200, 200)
    )
    res <- resolve_amplicon_genes(amplicons, genes_gr = synthetic_genes())

    expect_identical(
        res$symbol,
        c("NRAS", "KIT", "KIT", "XYZ", "Unknown", "NRASAS1", "Unknown", "SMALL")
    )
    expect_identical(
        res$gene_source,
        c(
            "panel_id", "panel_id", "ensembl_protein_coding", "ensembl_other",
            "none", "ensembl_other", "none", "ensembl_protein_coding"
        )
    )
    # LRG records are never counted nor returned
    expect_identical(res$n_genes_overlapping, c(1L, 2L, 2L, 1L, 0L, 1L, 0L, 2L))
    expect_identical(
        res$genes_all,
        c("NRAS", "KIT;TET2", "KIT;TET2", "XYZ", NA, "NRASAS1", NA, "BIG;SMALL")
    )
    expect_identical(res[, colnames(amplicons)], amplicons)
})

test_that("the panel gene wins over a larger overlap and the choice is deterministic", {
    # BIG (protein coding) and SMALL overlap the amplicon; the ID names SMALL
    genes <- synthetic_genes()
    genes$gene_biotype[genes$symbol == "BIG"] <- "protein_coding"
    amplicon <- data.frame(dna_id = "P_SMALL_1", chrom = "4", start_pos = 100, end_pos = 200)

    first <- resolve_amplicon_genes(amplicon, genes_gr = genes)
    second <- resolve_amplicon_genes(amplicon, genes_gr = rev(genes))

    expect_identical(first$symbol, "SMALL")
    expect_identical(first$gene_source, "panel_id")
    expect_identical(first, second)
})

test_that("chromosome helpers give the genomic order", {
    expect_identical(
        normalize_chrom(c("chr1", "X", "chrX", "M", "chrM", "12")),
        c("1", "X", "X", "MT", "MT", "12")
    )
    chroms <- c("12", "2", "X", "1", "MT", "KI270", "11", "Y")
    expect_identical(
        chroms[order(chrom_rank(chroms))],
        c("1", "2", "11", "12", "X", "Y", "MT", "KI270")
    )
})
