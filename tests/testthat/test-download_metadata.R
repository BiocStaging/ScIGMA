# The cell metadata of the exports, by barcode.

test_that("the metadata of a cell follows its barcode, whatever the order of the cells", {
    meta <- data.frame(
        Cell_Barcode = c("a", "b", "c"),
        Value = c(10, 20, 30),
        stringsAsFactors = FALSE
    )
    # The table has the row names 1, 2, 3: only the barcode says whose row it is
    aligned <- align_cell_metadata(meta, c("c", "a"))
    expect_identical(rownames(aligned), c("c", "a"))
    expect_identical(aligned$Value, c(30, 10))
    # A cell that is not in the table gets NA, and keeps its name
    with_unknown <- align_cell_metadata(meta, c("b", "zz", "a"))
    expect_identical(rownames(with_unknown), c("b", "zz", "a"))
    expect_identical(with_unknown$Value, c(20, NA, 10))
    expect_identical(with_unknown$Cell_Barcode, c("b", NA, "a"))
})

test_that("the Seurat export carries the clone, cluster and gate of each cell", {
    obj <- origin_module_object()
    run_download(obj, function(env) {
        with(env, {
            session$setInputs(export_omics_selection = c("metadata", "dna"), export_use_compass_clones = TRUE)
            seurat <- readRDS(output$btn_download_seurat)
            cells <- paste0("c", 1:8)
            expect_identical(unname(seurat$Cell_Barcode[cells]), cells)
            expect_identical(
                unname(seurat$DNA_Clone[cells]),
                c(rep("clone_01", 3), rep("clone_02", 3), rep("clone_03", 2))
            )
            expect_identical(unname(seurat$Protein_UMAP_Cluster[cells]), rep(c("0", "1"), each = 4))
            expect_identical(unname(seurat$scADT_seq_Gate[cells]), rep(c("G1", "G2"), each = 4))
            expect_false(anyNA(seurat@meta.data[, c("Cell_Barcode", "DNA_Clone", "Protein_UMAP_Cluster", "scADT_seq_Gate")]))

            # The same as the table of the CSV export
            dir <- unzip_export(output$btn_download_csv)
            csv <- utils::read.csv(file.path(dir, "metadata_cells.csv"))
            expect_identical(unname(seurat$DNA_Clone[csv$Cell_Barcode]), csv$DNA_Clone)
            expect_identical(unname(seurat$scADT_seq_Gate[csv$Cell_Barcode]), csv$scADT_seq_Gate)
        })
    })
})
