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
