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

# ---- Genotype origin (native, imputed) after COMPASS --------------------------
# 5 variants: v1-v4 are given to COMPASS, v5 is not. 8 singlets (c1-c8), plus 2
# doublets (d1, d2) that COMPASS removes. The tree has 3 nodes whose genotypes at
# v1-v4 are: node 0 (0,0,0,0), node 1 (1,0,0,0), node 2 (1,1,0,2); c1-c3 sit in
# node 0, c4-c6 in node 1, c7-c8 in node 2.
#
# cell native gt (v1-v4)  FILTER_MASK   origin (N native, I imputed; i = a usable native    % native
#                                         call that the tree changes, imputed too)
#  c1  0 0 0 0            -             N N N N                                         100
#  c2  3 3 0 0            -             I I N N                                          50
#  c3  0 1 0 0            -             N i N N                                          75
#  c4  1 0 0 0            -             N N N N                                         100
#  c5  1 0 0 0            v1 flagged    I N N N                                          75
#  c6  0 0 3 3            -             i N I I                                          25
#  c7  1 1 0 2            -             N N N N                                         100
#  c8  3 3 3 3            -             I I I I                                           0
# Totals: 21 native, 11 imputed out of 32 calls (9 without a usable native call and
# 2, c3-v2 and c6-v1, where the tree changes a usable native call).
origin_variant_ids <- function() {
    c("chr1:100:A/G", "chr1:200:C/T", "chr2:300:G/A", "chr2:400:T/C", "chr3:500:A/T")
}
origin_node_genotypes <- function() {
    # rows: nodes 0-2, columns: v1-v4
    rbind(
        "Node 0" = c(0L, 0L, 0L, 0L),
        "Node 1" = c(1L, 0L, 0L, 0L),
        "Node 2" = c(1L, 1L, 0L, 2L)
    )
}
origin_cell_nodes <- function() {
    c(c1 = 0L, c2 = 0L, c3 = 0L, c4 = 1L, c5 = 1L, c6 = 1L, c7 = 2L, c8 = 2L)
}
origin_native_gt <- function() {
    cells <- c(paste0("c", 1:8), "d1", "d2")
    values <- c(
        0, 0, 0, 0, 0, # c1 (v1-v5)
        3, 3, 0, 0, 0, # c2
        0, 1, 0, 0, 0, # c3
        1, 0, 0, 0, 0, # c4
        1, 0, 0, 0, 0, # c5
        0, 0, 3, 3, 0, # c6
        1, 1, 0, 2, 0, # c7
        3, 3, 3, 3, 0, # c8
        0, 0, 0, 0, 0, # d1
        1, 1, 0, 0, 0 # d2
    )
    matrix(
        as.integer(values),
        nrow = 5,
        dimnames = list(origin_variant_ids(), cells)
    )
}
origin_filter_mask <- function() {
    mask <- matrix(0L, nrow = 5, ncol = 10, dimnames = dimnames(origin_native_gt()))
    mask["chr1:100:A/G", "c5"] <- 1L
    mask
}
# What apply_compass_results() stores in `compass_imputed` (variants x singlets, 3 = not given)
origin_compass_imputed <- function() {
    cells <- names(origin_cell_nodes())
    imputed <- matrix(3L, nrow = 5, ncol = 8, dimnames = list(origin_variant_ids(), cells))
    nodes <- origin_node_genotypes()
    for (cell in cells) {
        imputed[1:4, cell] <- nodes[paste("Node", origin_cell_nodes()[[cell]]), ]
    }
    imputed
}
origin_clones <- function() {
    stats::setNames(
        factor(
            c("clone_01", "clone_01", "clone_01", "clone_02", "clone_02", "clone_02", "clone_03", "clone_03"),
            levels = c("clone_01", "clone_02", "clone_03")
        ),
        names(origin_cell_nodes())
    )
}
# The clones built from the native calls of precompass_origin_object(), as the DNA heatmap
# gives them (cells whose four target calls are all native and usable: c1, c3, c4, c7, d1, d2;
# signatures, ties broken in the C locale: c1 and d1 all WT; c7 HET-HET-WT-HOM; d2 HET-HET-WT-WT;
# c4 HET-WT-WT-WT; c3 WT-HET-WT-WT). The doublets d1 and d2 are not in compass_origin_object().
origin_native_clones <- function() {
    stats::setNames(
        factor(
            c("clone_01", "clone_01", "clone_02", "clone_03", "clone_04", "clone_05"),
            levels = sprintf("clone_%02d", 1:5)
        ),
        c("c1", "d1", "c7", "d2", "c4", "c3")
    )
}
origin_variants_filtered <- function() {
    ids <- origin_variant_ids()[1:4]
    # A data frame, as the DNA tab builds it from the annotation of the variants
    data.frame(
        variant_id = paste0(c("KIT", "NRAS", "TP53", "WT1"), ":", ids),
        gene = c("KIT", "NRAS", "TP53", "WT1"),
        cdna = c("c.1A>G", "c.2C>T", "c.3G>A", "c.4T>C"),
        label = paste0("p.", c("A", "B", "C", "D"), " / c.", 1:4),
        row.names = ids
    )
}

# The state after COMPASS: `compass_imputed` and the metadata are in place, as is
# `dna.clones`. With `with_origin`, the origin is stored as apply_compass_results() does.
compass_origin_object <- function(with_origin = FALSE) {
    cells <- names(origin_cell_nodes())
    native <- origin_native_gt()[, cells]
    mae <- MultiAssayExperiment::MultiAssayExperiment(
        experiments = list(
            dna_variants = SummarizedExperiment::SummarizedExperiment(
                assays = list(
                    gt = native,
                    variant_filter_mask = origin_filter_mask()[, cells],
                    compass_imputed = origin_compass_imputed()
                ),
                rowData = S4Vectors::DataFrame(
                    gene = c("KIT", "NRAS", "TP53", "WT1", "BCOR"),
                    row.names = origin_variant_ids()
                )
            )
        ),
        colData = S4Vectors::DataFrame(row.names = cells)
    )
    compass <- list(target_variants = origin_variant_ids()[1:4], seed = 1L)
    if (with_origin) {
        compass$origin <- compute_genotype_origin(
            native[1:4, ],
            origin_filter_mask()[1:4, cells],
            origin_compass_imputed()[1:4, ]
        )
        compass$origin_levels <- genotype_origin_levels
    }
    S4Vectors::metadata(mae)$compass <- compass
    obj <- ScIGMA_object$new(mae = mae, filetype = "DNA")
    obj$variants.filtered <- origin_variants_filtered()
    obj$dna.clones <- origin_clones()
    obj
}

expected_origin <- function() {
    # variants v1-v4 (rows) x cells c1-c8 (columns), as in the table of the helper
    matrix(
        c(
            1, 1, 1, 1, # c1
            2, 2, 1, 1, # c2
            1, 2, 1, 1, # c3: v2 is a native call that the tree changes
            1, 1, 1, 1, # c4
            2, 1, 1, 1, # c5
            2, 1, 2, 2, # c6: v1 is a native call that the tree changes
            1, 1, 1, 1, # c7
            2, 2, 2, 2 # c8
        ),
        nrow = 4,
        dimnames = list(origin_variant_ids()[1:4], paste0("c", 1:8))
    ) |>
        `storage.mode<-`("integer")
}

# The state before COMPASS: 10 cells (the 2 doublets d1 and d2 included), the
# native assays only, and the variants chosen for COMPASS.
precompass_origin_object <- function() {
    mae <- MultiAssayExperiment::MultiAssayExperiment(
        experiments = list(
            dna_variants = SummarizedExperiment::SummarizedExperiment(
                assays = list(
                    gt = origin_native_gt(),
                    variant_filter_mask = origin_filter_mask()
                ),
                rowData = S4Vectors::DataFrame(
                    variant_id = paste0(c("KIT", "NRAS", "TP53", "WT1", "BCOR"), ":", origin_variant_ids()),
                    gene = c("KIT", "NRAS", "TP53", "WT1", "BCOR"),
                    protein = paste0("p.", c("A", "B", "C", "D", "E")),
                    cdna = paste0("c.", 1:5),
                    clinvar = "Pathogenic",
                    cell_proportion = c(0.9, 0.8, 0.7, 0.6, 0.1),
                    row.names = origin_variant_ids()
                )
            )
        ),
        colData = S4Vectors::DataFrame(row.names = colnames(origin_native_gt()))
    )
    obj <- ScIGMA_object$new(mae = mae, mae_raw = mae, filetype = "DNA")
    obj$variants.filtered <- origin_variants_filtered()
    obj
}

# Writes the files that COMPASS leaves for apply_compass_results(): the genotypes of
# the nodes (columns named by gene symbol, duplicated as in the real file) and the
# assignment of the cells (d1 and d2 are doublets).
write_fake_compass_output <- function(prefix) {
    nodes <- origin_node_genotypes()
    header <- paste(c("node", "KIT", "KIT", "TP53", "TP53"), collapse = "\t")
    rows <- paste(rownames(nodes), apply(nodes, 1, paste, collapse = "\t"), sep = "\t")
    writeLines(c(header, rows), paste0(prefix, "_nodes_genotypes.tsv"))
    assignment <- data.frame(
        cell = c(names(origin_cell_nodes()), "d1", "d2"),
        node = c(unname(origin_cell_nodes()), 0L, 1L),
        doublet = c(rep("no", 8), "yes", "yes")
    )
    utils::write.table(
        assignment,
        paste0(prefix, "_cellAssignments.tsv"),
        sep = "\t",
        quote = FALSE,
        row.names = FALSE
    )
    invisible(prefix)
}
