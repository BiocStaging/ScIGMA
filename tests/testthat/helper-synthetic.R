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

# Genotypes with a per-variant and a per-cell pass rate, and values sitting
# exactly on the thresholds (depth 10, quality 30, frequencies 5, 30, 35, 95).
filter_test_data <- function(n_variants = 200, n_cells = 300, seed = 1) {
    set.seed(seed)
    n <- n_variants * n_cells
    p_pass <- outer(
        stats::runif(n_variants, 0.1, 0.95),
        stats::runif(n_cells, 0.2, 1)
    )
    passes <- matrix(stats::runif(n) < p_pass, n_variants)

    dp <- matrix(sample(c(0L, 5L, 9L, 10L, 11L, 80L), n, TRUE), n_variants)
    gq <- matrix(sample(c(0L, 29L, 30L, 31L, 99L), n, TRUE), n_variants)
    vaf <- matrix(
        sample(c(0, 4, 5, 6, 29, 30, 31, 34, 35, 36, 50, 94, 95, 96, 100), n, TRUE),
        n_variants
    )
    gt <- matrix(sample(c(0L, 1L, 2L, 3L), n, TRUE, prob = c(5, 2, 2, 1)), n_variants)

    # Entries that pass every filter with a consistent call
    good_gt <- matrix(sample(0:2, n, TRUE), n_variants)
    good_vaf <- ifelse(good_gt == 0L, 2, ifelse(good_gt == 1L, 50, 99))
    dp[passes] <- 40L
    gq[passes] <- 99L
    gt[passes] <- good_gt[passes]
    vaf[passes] <- good_vaf[passes]

    # A variant that is never genotyped and one that never has enough depth
    gt[1, ] <- 3L
    dp[2, ] <- 0L
    list(vaf = vaf, gt = gt, dp = dp, gq = gq)
}

filter_test_object <- function(data, backing = c("memory", "hdf5")) {
    backing <- match.arg(backing)
    ids <- sprintf("v%03d", seq_len(nrow(data$gt)))
    cells <- sprintf("c%03d", seq_len(ncol(data$gt)))
    layer <- function(name, values, storage_mode) {
        if (backing == "memory") {
            x <- DelayedArray::DelayedArray(values)
        } else {
            file <- tempfile(fileext = ".h5")
            rhdf5::h5createFile(file)
            rhdf5::h5createDataset(
                file, "/layer",
                dims = dim(values),
                storage.mode = storage_mode,
                chunk = pmin(c(64, 64), dim(values)),
                level = 4
            )
            rhdf5::h5write(values, file, "/layer")
            x <- HDF5Array::HDF5Array(file, "/layer")
        }
        dimnames(x) <- list(ids, cells)
        x
    }
    experiment <- SingleCellExperiment::SingleCellExperiment(
        assays = list(
            vaf = layer("vaf", data$vaf, "double"),
            gt = layer("gt", data$gt, "integer"),
            dp = layer("dp", data$dp, "integer"),
            gq = layer("gq", data$gq, "integer")
        )
    )
    mae <- MultiAssayExperiment::MultiAssayExperiment(
        experiments = list(dna_variants = experiment),
        colData = S4Vectors::DataFrame(row.names = cells)
    )
    ScIGMA_object$new(mae = mae)
}

# A raw object for the variant pre-selection: 8 variants on 3 amplicons (NRAS,
# TP53, and one without gene) with genotypes of known prevalence.
#   chr1:100:A/G   genotyped in 20 cells, mutated in 10
#   chr1:100:A/T   genotyped in 10 cells, mutated in 2
#   chr1:130:C/    never genotyped
#   others         genotyped in 20 cells, mutated in 0
selection_test_object <- function(n_cells = 20) {
    cells <- paste0("cell", seq_len(n_cells))
    ids <- c(
        "chr1:100:A/G", "chr1:100:A/T", "chr1:130:C/", "chr1:160:G/C",
        "chr2:500:C/T", "chr2:520:G/A", "chr2:560:T/C", "chr3:10:G/A"
    )
    gt <- matrix(0L, nrow = length(ids), ncol = n_cells, dimnames = list(ids, cells))
    gt["chr1:100:A/G", 1:10] <- 1L
    gt["chr1:100:A/T", ] <- 3L
    gt["chr1:100:A/T", 1:10] <- 0L
    gt["chr1:100:A/T", 1:2] <- 2L
    gt["chr1:130:C/", ] <- 3L

    variants <- SingleCellExperiment::SingleCellExperiment(
        assays = list(gt = gt),
        rowData = S4Vectors::DataFrame(
            amplicon = c(rep("A_NRAS_1", 4), rep("A_TP53_1", 3), "A_ORPHAN_1"),
            chrom = c("1", "1", "1", "1", "2", "2", "2", "3"),
            pos = c(100, 100, 130, 160, 500, 520, 560, 10),
            row.names = ids
        )
    )
    amplicon_ids <- c("A_NRAS_1", "A_TP53_1", "A_ORPHAN_1")
    amplicons <- SummarizedExperiment::SummarizedExperiment(
        assays = list(counts = matrix(10L, 3, n_cells, dimnames = list(amplicon_ids, cells))),
        rowData = S4Vectors::DataFrame(
            dna_id = amplicon_ids,
            chrom = c("1", "2", "3"),
            start_pos = c(90, 490, 1),
            end_pos = c(200, 600, 20),
            symbol = c("NRAS", "TP53", "Unknown"),
            row.names = amplicon_ids
        )
    )
    mae <- MultiAssayExperiment::MultiAssayExperiment(
        experiments = list(dna_variants = variants, amplicons = amplicons),
        colData = S4Vectors::DataFrame(row.names = cells)
    )
    ScIGMA_object$new(mae = mae, mae_raw = mae)
}

# Object with a protein experiment and DNA clones, for the protein heatmap.
# 18 cells: clone_02 (6, two interleaved profiles), clone_01 (4), clone_03 (1),
# unassigned (2), small (2), and 3 cells that have no DNA clone at all.
# Proteins: P1 and P2 vary, P3 is constant (no variation), P4 is on a count scale.
protein_heatmap_object <- function(with_normalized = FALSE, extra_proteins = 0L) {
    cells <- paste0("cell", 1:18)
    clone <- c(
        rep("clone_02", 6), rep("clone_01", 4), "clone_03",
        rep("unassigned", 2), rep("small", 2)
    )
    counts <- rbind(
        P1 = c(10, 90, 10, 90, 10, 90, 40, 45, 35, 50, 5, 60, 20, 30, 40, 50, 60, 70),
        P2 = c(5, 5, 6, 6, 5, 5, 80, 85, 78, 82, 20, 25, 30, 35, 40, 45, 50, 55),
        P3 = rep(7, 18),
        P4 = c(100, 120, 110, 105, 95, 115, 300, 310, 290, 305, 200, 210, 220, 230, 240, 250, 260, 270)
    )
    colnames(counts) <- cells
    if (extra_proteins > 0L) {
        # More rows, all varying (deterministic values)
        extra <- t(vapply(
            seq_len(extra_proteins),
            function(i) ((seq_along(cells) * i) %% 7) + i,
            numeric(length(cells))
        ))
        dimnames(extra) <- list(paste0("X", seq_len(extra_proteins)), cells)
        counts <- rbind(counts, extra)
    }
    assays <- list(counts = counts)
    if (with_normalized) {
        assays$normalized <- log1p(counts)
    }
    mae <- MultiAssayExperiment::MultiAssayExperiment(
        experiments = list(
            proteins = SummarizedExperiment::SummarizedExperiment(assays = assays)
        ),
        colData = S4Vectors::DataFrame(row.names = cells)
    )
    obj <- ScIGMA_object$new(mae = mae, filetype = "DNA & Protein")
    # DNA clones are known for the first 15 cells only (a named factor, by barcode)
    obj$dna.clones <- stats::setNames(factor(clone), cells[seq_along(clone)])
    obj$dna_clone_colors <- c(
        clone_02 = "#112233", clone_01 = "#445566", clone_03 = "#778899",
        unassigned = "#aaaaaa", small = "#00000019"
    )
    obj
}

# Object with only a protein experiment (proteins x cells), for the protein PCA.
# With `with_empty_drops`, the metadata hold a matrix of empty droplets so that
# DSB can run.
protein_pca_object <- function(n_cells = 120, with_empty_drops = FALSE) {
    # Two kinds of cells that differ on some proteins, above the background of the
    # empty droplets (lambda 6) so that DSB keeps positive means, and low enough for
    # the DSB values to stay below the clipping of ScaleData (10)
    set.seed(1)
    lambda <- c(9, 12, 15, 20, 25, 30, 40, 50)
    other_kind <- c(2, 1, 1, 0.5, 1, 1, 2, 1)
    kind <- rep(c(1, 2), length.out = n_cells)
    # plus a variation of each protein in each cell, so that no direction is degenerate
    counts <- vapply(
        kind,
        function(k) {
            mean_counts <- lambda * (if (k == 1) 1 else other_kind) * exp(stats::rnorm(8, 0, 0.35))
            stats::rpois(8, mean_counts)
        },
        numeric(8)
    )
    dimnames(counts) <- list(paste0("AB", 1:8), paste0("cell", seq_len(n_cells)))
    metadata <- list()
    if (with_empty_drops) {
        set.seed(2)
        empty <- matrix(
            stats::rpois(8 * 200, lambda = 6),
            nrow = 8,
            dimnames = list(rownames(counts), paste0("empty", 1:200))
        )
        metadata$empty_drops_mtx <- empty
    }
    mae <- MultiAssayExperiment::MultiAssayExperiment(
        experiments = list(
            proteins = SummarizedExperiment::SummarizedExperiment(
                assays = list(counts = counts)
            )
        ),
        colData = S4Vectors::DataFrame(row.names = colnames(counts)),
        metadata = metadata
    )
    ScIGMA_object$new(mae = mae, filetype = "DNA & Protein")
}

# Seurat object with clusters, in an ScIGMA object, for the clone barplots.
# 12 cells in two clusters; the clones are known for cells 1 to 9 only.
barplot_test_object <- function() {
    cells <- paste0("cell", 1:12)
    counts <- Matrix::Matrix(
        1,
        nrow = 3,
        ncol = 12,
        sparse = TRUE,
        dimnames = list(paste0("P", 1:3), cells)
    )
    seurat <- Seurat::CreateSeuratObject(counts = counts)
    seurat$seurat_clusters <- factor(rep(c("0", "1"), each = 6), levels = c("0", "1"))
    obj <- ScIGMA_object$new()
    obj$seurat_object <- seurat
    obj$dna.clones <- stats::setNames(
        factor(
            c(rep("clone_01", 4), rep("clone_02", 2), rep("clone_01", 2), "clone_02"),
            levels = c("clone_01", "clone_02")
        ),
        cells[1:9]
    )
    obj$dna_clone_colors <- c(clone_01 = "#112233", clone_02 = "#445566")
    obj
}
