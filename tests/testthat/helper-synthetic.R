# Small synthetic inputs with known structure, shared by the tests.

# Protein counts (cells x antibodies): three abundant antibodies on a low background.
synthetic_protein_counts <- function(n_cells = 80, n_proteins = 8, seed = 1) {
    set.seed(seed)
    high <- matrix(stats::rpois(n_cells * 3, lambda = 300), nrow = n_cells)
    low <- matrix(
        stats::rpois(n_cells * (n_proteins - 3), lambda = 3),
        nrow = n_cells
    )
    counts <- cbind(high, low)
    colnames(counts) <- paste0("AB", seq_len(n_proteins))
    rownames(counts) <- paste0("cell", seq_len(n_cells))
    counts
}

# Inputs of run_compass_mcmc(): 5 loci on 2 regions, with missing genotypes.
synthetic_compass_inputs <- function(n_cells = 60, seed = 1) {
    set.seed(seed)
    n_loci <- 5L
    cells <- paste0("cell", seq_len(n_cells))
    make <- function(max_value) {
        matrix(
            sample(0L:max_value, n_loci * n_cells, replace = TRUE),
            nrow = n_loci,
            dimnames = list(paste0("v", seq_len(n_loci)), cells)
        )
    }
    genotypes <- matrix(
        sample(0L:2L, n_loci * n_cells, replace = TRUE),
        nrow = n_loci,
        dimnames = list(paste0("v", seq_len(n_loci)), cells)
    )
    genotypes[sample(length(genotypes), 0.1 * length(genotypes))] <- NA_integer_
    list(
        variant_matrices = list(REF = make(50L), ALT = make(10L), GT = genotypes),
        locus_regions = c(0L, 0L, 0L, 1L, 1L),
        region_matrix = matrix(
            sample(50L:200L, 2L * n_cells, replace = TRUE),
            nrow = 2L,
            dimnames = list(c("1_GENE_A", "2_GENE_B"), cells)
        ),
        locus_names = paste0("GENE", seq_len(n_loci)),
        locus_chromosomes = c("1", "1", "1", "2", "2"),
        region_names = c("1_GENE_A", "2_GENE_B"),
        region_chromosomes = c("1", "2"),
        patient_sex = "female"
    )
}

# A ScIGMA object built in memory (no HDF5 file): 8 amplicons on chromosomes whose
# alphabetical order (1, 11, 12, 2, 3, 4, X) differs from the genomic one, listed
# in no particular order, with the gene already resolved, plus 3 variants.
synthetic_scigma_object <- function(n_cells = 30, seed = 1) {
    set.seed(seed)
    cells <- paste0("cell", seq_len(n_cells))
    amplicon_ids <- c(
        "A_KIT_1", "A_WT1_1", "A_NRAS_1", "A_KRAS_1",
        "A_DNMT3A_1", "A_BCOR_1", "A_NRAS_2", "A_ORPHAN_1"
    )
    amplicons <- S4Vectors::DataFrame(
        dna_id = amplicon_ids,
        chrom = c("4", "11", "1", "12", "2", "X", "1", "3"),
        start_pos = c(100, 100, 100, 100, 100, 100, 900, 100),
        end_pos = c(200, 200, 200, 200, 200, 200, 1000, 200),
        symbol = c("KIT", "WT1", "NRAS", "KRAS", "DNMT3A", "BCOR", "NRAS", "Unknown"),
        row.names = amplicon_ids
    )
    counts <- matrix(
        stats::rpois(length(amplicon_ids) * n_cells, 100),
        nrow = length(amplicon_ids),
        dimnames = list(amplicon_ids, cells)
    )

    variant_ids <- c("v_kit", "v_nras", "v_bcor")
    variants <- S4Vectors::DataFrame(
        amplicon = c("A_KIT_1", "A_NRAS_2", "A_BCOR_1"),
        gene = c("KIT", "NRAS", "BCOR"),
        chrom = c("4", "1", "X"),
        row.names = variant_ids
    )
    variant_matrix <- function(value) {
        matrix(value, nrow = 3, ncol = n_cells, dimnames = list(variant_ids, cells))
    }

    mae <- MultiAssayExperiment::MultiAssayExperiment(
        experiments = list(
            dna_variants = SummarizedExperiment::SummarizedExperiment(
                assays = list(dp = variant_matrix(50L), vaf = variant_matrix(50), gt = variant_matrix(1L)),
                rowData = variants
            ),
            amplicons = SummarizedExperiment::SummarizedExperiment(
                assays = list(counts = counts),
                rowData = amplicons
            )
        ),
        colData = S4Vectors::DataFrame(row.names = cells),
        metadata = list(
            name = "synthetic",
            genome_version = "hg38",
            empty_drops_mtx = matrix(1:4, nrow = 2)
        )
    )
    ScIGMA_object$new(mae = mae, filetype = "DNA")
}
