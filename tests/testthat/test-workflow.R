# The exported steps of the analysis, run on the example data of the package (400 cells, 1,000 variants,
# 127 amplicons, 10 antibodies, 2,000 empty droplets). The answers are checked against the file itself or
# against an independent computation, not only against the output of the code.

example_h5 <- function() system.file("extdata", "ScIGMA_example.h5", package = "ScIGMA", mustWork = TRUE)
example_vep <- function() readRDS(system.file("extdata", "ScIGMA_example_vep.rds", package = "ScIGMA", mustWork = TRUE))
tp53_ids <- c("TP53:chr17:7577581:A/G", "TP53:chr17:7578176:C/T", "TP53:chr17:7578211:C/T", "TP53:chr17:7578523:T/TG")

read_example <- function(omic_type = "DNA+protein") {
    suppressMessages(read_tapestri_h5(example_h5(), sample_name = "example", omic_type = omic_type))
}
filtered_example <- function() {
    suppressMessages(filter_annotate_variants(
        read_example(),
        min_cell_pt = 50, min_mut_cell_pt = 1,
        annotation = example_vep()
    ))
}

test_that("read_tapestri_h5 reads the cells, the variants, the amplicons, the antibodies and the empty droplets", {
    obj <- read_example()
    expect_s3_class(obj, "ScIGMA_object")
    expect_identical(dim(obj$mae[["dna_variants"]]), c(1000L, 400L))
    expect_identical(dim(obj$mae[["amplicons"]]), c(127L, 400L))
    expect_identical(dim(obj$mae[["proteins"]]), c(10L, 400L))
    expect_identical(dim(S4Vectors::metadata(obj$mae)$empty_drops_mtx), c(10L, 2000L))
    expect_identical(S4Vectors::metadata(obj$mae)$genome_version, "hg19")

    # Known answer: the values are those of the file
    variants <- rhdf5::h5read(example_h5(), "/assays/dna_variants/ca/id")
    cells <- rhdf5::h5read(example_h5(), "/assays/dna_variants/ra/barcode")
    expect_identical(rownames(obj$mae[["dna_variants"]]), as.character(variants))
    expect_identical(colnames(obj$mae[["dna_variants"]]), as.character(cells))
    genotype <- rhdf5::h5read(example_h5(), "/assays/dna_variants/layers/NGT", index = list(1:20, 1:15))
    expect_equal(
        unname(as.matrix(SummarizedExperiment::assay(obj$mae[["dna_variants"]], "gt")[1:20, 1:15])),
        unname(genotype)
    )
})

test_that("read_tapestri_h5 without proteins has no protein experiment, and a missing file is refused", {
    obj <- read_example("DNA")
    expect_null(obj$mae[["proteins"]])
    expect_error(read_tapestri_h5(file.path(tempdir(), "absent.h5"), "x"))
})

test_that("filter_annotate_variants keeps the covered, mutated variants and uses the annotation given, not the network", {
    testthat::local_mocked_bindings(
        fetch_clinical_vep_annotations = function(...) stop("the annotation service must not be contacted")
    )
    obj <- filtered_example()
    rows <- SummarizedExperiment::rowData(obj$mae[["dna_variants"]])
    expect_identical(nrow(rows), 30L)
    expect_false(any(grepl("^Unmapped", rows$variant_id)))
    expect_true(all(tp53_ids %in% rows$variant_id))
    expect_identical(rows$gene[match(tp53_ids, rows$variant_id)], rep("TP53", 4L))
    expect_identical(S4Vectors::metadata(obj$mae)$variant_filter, "filtered")
    expect_identical(ncol(obj$mae[["dna_variants"]]), 397L) # the cells that stay covered
})

test_that("filter_annotate_variants refuses an annotation that is not in the format of the query", {
    expect_error(
        filter_annotate_variants(read_example(), annotation = data.frame(gene = "TP53")),
        "original_variant"
    )
    expect_error(filter_annotate_variants(read_example(), annotation = "annotation.rds"), "data frame")
})

test_that("select_variants builds the native clones, and a clone with no variant is the cells that have none", {
    obj <- select_variants(filtered_example(), tp53_ids)
    clones <- obj$dna.clones
    expect_identical(levels(clones), c("clone_01", "clone_02", "clone_03", "clone_04", "small"))
    expect_identical(as.integer(table(clones)), c(48L, 32L, 27L, 23L, 5L))
    expect_identical(obj$variants.filtered$label[1], "TP53:p.Y234H / c.700T>C")
    expect_identical(rownames(obj$variants.filtered), sub("^TP53:", "", tp53_ids))

    # Independent check: clone_03 is exactly the cells that are wild type at the four variants
    genotype <- as.matrix(SummarizedExperiment::assay(obj$mae[["dna_variants"]], "gt"))
    wild_type <- names(which(colSums(genotype[rownames(obj$variants.filtered), ] == 0L) == 4L))
    expect_setequal(names(clones)[clones %in% "clone_03"], wild_type)
    # Every clone has a colour (the palette also has "Missing", for the cells without clone)
    expect_true(all(levels(clones) %in% names(obj$dna_clone_colors)))
    expect_true("Missing" %in% names(obj$dna_clone_colors))

    # The variants can be named by their row names as well
    by_row_name <- select_variants(filtered_example(), rownames(obj$variants.filtered))
    expect_identical(as.character(by_row_name$dna.clones), as.character(clones))
})

test_that("select_variants refuses what it cannot select", {
    obj <- filtered_example()
    expect_error(select_variants(obj, "TP53:chr17:1:A/T"), "absent after the filters: TP53:chr17:1:A/T")
    expect_error(select_variants(obj, character()), "character vector")
    expect_error(select_variants(obj, 1:3), "character vector")
    expect_null(obj$dna.clones) # nothing was changed by the failures
})

test_that("run_cnv_analysis gives each clone a ploidy relative to the diploid reference, which is 2 everywhere", {
    obj <- select_variants(filtered_example(), tp53_ids)
    obj <- suppressMessages(run_cnv_analysis(obj, diploid_reference = "clone_03"))
    expect_identical(colnames(obj$ploidy.mtx), c("clone_01", "clone_02", "clone_03", "clone_04"))
    expect_identical(nrow(obj$ploidy.mtx), 119L)
    expect_equal(unique(round(obj$ploidy.mtx[, "clone_03"], 8)), 2)
    expect_true(obj$is_cnv_filtered)
    expect_identical(length(obj$cnv.active.clones), 135L)

    expect_error(run_cnv_analysis(filtered_example(), diploid_reference = "clone_03"), "Select the variants first")
})

test_that("run_protein_pca normalizes, makes the markers safe and logs the seed", {
    obj <- suppressMessages(run_protein_pca(read_example(), norm_method = "CLR", seed = 42))
    expect_equal(dim(obj$seurat_object), c(10, 400)) # Seurat gives doubles
    expect_identical(rownames(obj$seurat_object)[10], "Mouse-IgG1k") # "Mouse IgG1k" in the file
    expect_identical(S4Vectors::metadata(obj$mae)$protein_normalize_method, "CLR normalized")
    expect_true("normalized" %in% SummarizedExperiment::assayNames(obj$mae[["proteins"]]))
    expect_identical(obj$seed_log[["Protein PCA"]], 42L)
    expect_error(run_protein_pca(read_example(), norm_method = "TPM"), "should be one of")
})

test_that("run_protein_pca drops the known Seurat fit warnings and passes every other warning on", {
    expect_no_warning(suppressMessages(run_protein_pca(read_example(), norm_method = "CLR", seed = 42)))
    expect_no_warning(muffle_seurat_fit_warnings(warning("span too small.   fewer data values than degrees of freedom.")))
    expect_no_warning(muffle_seurat_fit_warnings(warning("Data is of class matrix. Coercing to dgCMatrix.")))
    expect_warning(muffle_seurat_fit_warnings(warning("something else")), "something else")
    # "NaNs produced" is dropped only when it comes from the loess call
    loess_residual_sd <- function(sum.squares, one.delta) sqrt(sum.squares / one.delta)
    other_sqrt <- function(x) sqrt(x)
    expect_no_warning(muffle_seurat_fit_warnings(loess_residual_sd(-1, 1)))
    expect_warning(muffle_seurat_fit_warnings(other_sqrt(-1)))
    expect_identical(muffle_seurat_fit_warnings({
        warning("pseudoinverse used at 0.3")
        42
    }), 42) # the computation goes on after a muffled warning
})

test_that("run_protein_umap needs the PCA, and its embedding depends on the seed and on nothing else", {
    expect_error(run_protein_umap(read_example()), "run_protein_pca")
    umap_with <- function(seed) {
        obj <- suppressMessages(run_protein_pca(read_example(), "CLR", seed = 42))
        obj <- suppressMessages(run_protein_umap(obj, seed = seed))
        list(embedding = obj$seurat_object@reductions$umap@cell.embeddings, logged = obj$seed_log[["UMAP"]])
    }
    first <- umap_with(42)
    second <- umap_with(42)
    other <- umap_with(7)
    expect_identical(dim(first$embedding), c(400L, 2L))
    expect_equal(first$embedding, second$embedding) # the same seed, the same embedding
    expect_false(isTRUE(all.equal(first$embedding, other$embedding))) # another seed, another one
    expect_identical(c(first$logged, other$logged), c(42L, 7L)) # the seed is recorded
})

test_that("set_protein_gates stores named gates of cells and refuses unknown cells and unnamed gates", {
    obj <- read_example()
    cells <- colnames(obj$mae[["proteins"]])
    obj <- set_protein_gates(obj, list(first = cells[1:10], second = cells[11:15]))
    expect_identical(lengths(obj$protein_gates), c(first = 10L, second = 5L))
    expect_error(set_protein_gates(obj, list(cells[1:3])), "named list")
    expect_error(set_protein_gates(obj, list(bad = c(cells[1], "NOT-A-CELL"))), "Gate `bad` has 1 barcode")
    expect_identical(lengths(obj$protein_gates), c(first = 10L, second = 5L)) # unchanged by the failures
})

test_that("example_scigma_object is a complete analysis, kept for the session", {
    obj <- example_scigma_object()
    expect_s3_class(obj, "ScIGMA_object")
    expect_identical(levels(obj$dna.clones), c("clone_01", "clone_02", "clone_03", "clone_04"))
    expect_true(has_compass(obj)) # COMPASS ran: the clones are the COMPASS clones
    expect_false(identical(as.character(obj$dna.clones), as.character(obj$dna.clones_pre_compass)))
    expect_identical(dim(obj$ploidy.mtx), c(119L, 4L))
    expect_true("seurat_clusters" %in% colnames(obj$seurat_object@meta.data))
    expect_identical(names(obj$protein_gates), c("CD19_high", "CD34_high"))
    expect_true(!is.null(obj$seurat_object@reductions$umap))
    expect_identical(example_scigma_object(), obj) # the same object, not a recomputation
    expect_false(identical(example_scigma_object(refresh = TRUE), obj))
})
