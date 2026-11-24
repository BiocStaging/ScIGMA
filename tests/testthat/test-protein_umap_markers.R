# The UMAP of the markers shows the z-score of each marker, bounded for the colours.

# 12 cells, three markers: A is 0 everywhere but in the last cell (100), B goes from 1 to 12,
# C is flat. By hand: A in the last cell is (100 - 100 / 12) / sd(A) = 11 / sqrt(12) = 3.1754
# (beyond 3); B goes from -1.5254 to 1.5254; C is 0.
umap_marker_object <- function(n_umap_cells = 12L, with_normalized = FALSE) {
    cells <- paste0("c", 1:12)
    counts <- rbind(
        A = c(rep(0, 11), 100),
        B = as.numeric(1:12),
        C = rep(5, 12)
    )
    colnames(counts) <- cells
    assays <- list(counts = counts)
    if (with_normalized) {
        assays$normalized <- counts * 0 + rep(c(1, 2), length.out = 12)[col(counts)] + (row(counts) == 1) * (1:12)[col(counts)]
    }
    mae <- MultiAssayExperiment::MultiAssayExperiment(
        experiments = list(proteins = SummarizedExperiment::SummarizedExperiment(assays = assays)),
        colData = S4Vectors::DataFrame(row.names = cells)
    )
    shown <- cells[seq_len(n_umap_cells)]
    seurat <- Seurat::CreateSeuratObject(counts = Matrix::Matrix(counts[, shown] + 1, sparse = TRUE))
    seurat[["umap"]] <- Seurat::CreateDimReducObject(
        embeddings = matrix(
            c(seq_len(n_umap_cells), rev(seq_len(n_umap_cells))),
            ncol = 2,
            dimnames = list(shown, c("umap_1", "umap_2"))
        ),
        key = "umap_",
        assay = "RNA"
    )
    obj <- ScIGMA_object$new(mae = mae, filetype = "DNA & Protein")
    obj$seurat_object <- seurat
    obj
}
z_of <- function(x) (x - mean(x)) / stats::sd(x)
value_of <- function(p, marker) {
    d <- p$data[p$data$marker == marker, ]
    stats::setNames(d$ptn_expression, d$barcode)[paste0("c", 1:12)]
}

test_that("the markers are z-scored, one scale for all of them, bounded at 3", {
    withr::local_pdf(tempfile(fileext = ".pdf"))
    obj <- umap_marker_object()
    p <- generate_protein_umap_markers(obj, c("A", "B", "C"))
    expect_s3_class(p, "ggplot")
    expect_setequal(unique(p$data$marker), c("A", "B", "C"))

    # B: the z-score, from -1.5254 to 1.5254
    expect_equal(unname(value_of(p, "B")), z_of(1:12))
    expect_equal(range(value_of(p, "B")), c(-1.5254, 1.5254), tolerance = 1e-4)
    # A: the last cell is 3.1754 and saturates at 3; the others are the z-scores
    expect_equal(unname(value_of(p, "A")[12]), 3)
    expect_equal(unname(value_of(p, "A")[1:11]), rep(z_of(c(rep(0, 11), 100))[1], 11))
    # C does not vary: 0, not NaN
    expect_equal(unname(value_of(p, "C")), rep(0, 12))

    # One colour scale, in z-score units, over [-3, 3]
    scale <- p$scales$get_scales("colour")
    expect_identical(scale$name, "z-score")
    expect_equal(scale$limits, c(-3, 3))
    expect_s3_class(p$facet, "FacetWrap")
    expect_no_error(suppressWarnings(ggplot2::ggplotGrob(p)))
})

test_that("the bound can be changed or removed", {
    withr::local_pdf(tempfile(fileext = ".pdf"))
    obj <- umap_marker_object()
    narrow <- generate_protein_umap_markers(obj, c("A", "B"), clip = 1)
    expect_equal(range(value_of(narrow, "B")), c(-1, 1))
    expect_equal(narrow$scales$get_scales("colour")$limits, c(-1, 1))

    unbounded <- generate_protein_umap_markers(obj, "A", clip = Inf)
    expect_equal(unname(value_of(unbounded, "A")[12]), 11 / sqrt(12))
    expect_null(unbounded$scales$get_scales("colour")$limits)

    expect_error(generate_protein_umap_markers(obj, "A", clip = 0), "single positive number")
    expect_error(generate_protein_umap_markers(obj, "A", clip = c(1, 2)), "single positive number")
})

test_that("the z-score is computed over every cell of the proteins, not only the cells of the UMAP", {
    withr::local_pdf(tempfile(fileext = ".pdf"))
    full <- generate_protein_umap_markers(umap_marker_object(), "B")
    fewer <- generate_protein_umap_markers(umap_marker_object(n_umap_cells = 8L), "B")
    expect_identical(nrow(fewer$data), 8L)
    kept <- fewer$data$barcode
    expect_equal(
        fewer$data$ptn_expression,
        full$data$ptn_expression[match(kept, full$data$barcode)]
    )
    # The mean of B over the 8 cells would give other values
    expect_false(isTRUE(all.equal(fewer$data$ptn_expression, z_of(1:8))))
})

test_that("the normalized assay is used when it exists", {
    withr::local_pdf(tempfile(fileext = ".pdf"))
    obj <- umap_marker_object(with_normalized = TRUE)
    normalized <- as.matrix(SummarizedExperiment::assay(obj$mae[["proteins"]], "normalized"))
    p <- generate_protein_umap_markers(obj, "B", clip = Inf)
    expect_equal(unname(value_of(p, "B")), unname(z_of(normalized["B", ])))
    # not the one of the counts
    expect_false(isTRUE(all.equal(unname(value_of(p, "B")), z_of(1:12))))
})

test_that("what cannot be drawn is said", {
    obj <- umap_marker_object()
    expect_error(generate_protein_umap_markers(obj, c("A", "Z", "Y")), "Unknown markers: Z, Y")
    no_umap <- umap_marker_object()
    no_umap$seurat_object <- NULL
    expect_error(generate_protein_umap_markers(no_umap, "A"), "UMAP not computed")
})

test_that("the protein tab draws the figure of the API for the markers that are chosen", {
    obj <- origin_module_object()
    S4Vectors::metadata(obj$mae)$variant_filter <- "filtered"
    flags <- c(
        "dnaVariant_filtered", "compass_completed", "umap_computed", "dataLoaded", "dnaVariant_selected",
        "dna_clones_renamed", "protein_normalized", "launch_umap", "clusters_computed", "gating_updated"
    )
    withCallingHandlers(
        shiny::testServer(
            mod_analysis_Protein_server,
            args = list(ScIGMA_data = obj),
            {
                do.call(gargoyle::init, as.list(flags))
                session$flushReact()
                session$setInputs(protein_umap_markers = c("P1", "P3"), protein_umap_markers_bttn = 1)
                shown <- ScIGMA_data$umaps$umap_protein_markers
                expect_s3_class(shown, "ggplot")
                withr::local_pdf(tempfile(fileext = ".pdf"))
                sorted <- function(d) {
                    d <- d[order(d$marker, d$barcode), c("barcode", "marker", "ptn_expression")]
                    rownames(d) <- NULL
                    d
                }
                expect_equal(sorted(shown$data), sorted(generate_protein_umap_markers(obj, c("P1", "P3"))$data))
                expect_identical(nrow(shown$data), 16L) # 8 cells x 2 markers
                expect_identical(shown$scales$get_scales("colour")$name, "z-score")
                expect_equal(shown$scales$get_scales("colour")$limits, c(-3, 3))

                # No marker: an empty figure, with the same scale name
                session$setInputs(protein_umap_markers = "None", protein_umap_markers_bttn = 2)
                none <- ScIGMA_data$umaps$umap_protein_markers
                expect_identical(unique(none$data$marker), "No marker selected")
                expect_identical(none$scales$get_scales("colour")$name, "z-score")
            }
        ),
        warning = function(w) {
            if (grepl("plotly_selected", conditionMessage(w), fixed = TRUE)) {
                invokeRestart("muffleWarning")
            }
        }
    )
})
