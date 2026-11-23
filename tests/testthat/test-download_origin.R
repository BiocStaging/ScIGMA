# The three exports (Seurat, MultiAssayExperiment, CSV tables) carry the origin of the COMPASS
# genotypes when the user exports them. Answers from the fixture of test-genotype_export.R.

test_that("the CSV tables give the origin of each genotype, the cell metadata and the support of the clones", {
    for (stored in c(FALSE, TRUE)) { # an object saved before the origin was stored gives the same tables
        obj <- origin_module_object(with_origin = stored)
        # Clones built before COMPASS, from other cells: the support is that of the COMPASS clones
        obj$dna.clones_pre_compass <- stats::setNames(
            factor(c("clone_01", "clone_01", "clone_02", "clone_02")), c("c1", "c3", "c4", "c7")
        )
        run_download(obj, function(env) {
            with(env, {
                session$setInputs(export_omics_selection = c("metadata", "dna"), export_use_compass_clones = TRUE)
                dir <- unzip_export(output$btn_download_csv)
                expect_setequal(
                    list.files(dir),
                    c(
                        "metadata_cells.csv", "matrix_dna_genotypes_imputed.csv",
                        "matrix_dna_genotypes_origin.csv", "clone_native_support.csv", "run_info.txt"
                    )
                )

                origin <- utils::read.csv(file.path(dir, "matrix_dna_genotypes_origin.csv"), row.names = 1, check.names = FALSE)
                expect_identical(dim(origin), c(4L, 8L))
                expect_identical(rownames(origin), origin_variant_ids()[1:4])
                expect_identical(origin[origin_variant_ids()[1], "c6"], "imputed") # native WT, tree HET
                expect_false("contradicted" %in% unlist(origin))
                expect_identical(origin[origin_variant_ids()[1], "c5"], "imputed")
                expect_identical(origin[origin_variant_ids()[4], "c8"], "imputed")

                meta <- utils::read.csv(file.path(dir, "metadata_cells.csv"))
                expect_identical(meta$Cell_Barcode, paste0("c", 1:8))
                expect_identical(meta$Genotypes_Native, c(4L, 2L, 3L, 4L, 3L, 1L, 4L, 0L))
                expect_identical(meta$Genotypes_Imputed, c(0L, 2L, 1L, 0L, 1L, 3L, 0L, 4L))
                expect_false("Genotypes_Contradicted" %in% colnames(meta))
                expect_equal(meta$Pct_Native, c(100, 50, 75, 100, 75, 25, 100, 0))

                support <- utils::read.csv(file.path(dir, "clone_native_support.csv"))
                expect_identical(support$Clone, c("clone_01", "clone_02", "clone_03"))
                expect_identical(support$N_Cells, c(3L, 3L, 2L))
                expect_equal(support$Pct_Native, c(75, 100 * 8 / 12, 50))

                info <- readLines(file.path(dir, "run_info.txt"))
                expect_true("Genotype origin (COMPASS genotypes):" %in% info)
                expect_true("  Codes: 0 = not inferred, 1 = native, 2 = imputed." %in% info)
            })
        })
    }
})

test_that("without the COMPASS genotypes the exports have no origin to give", {
    obj <- origin_module_object()
    run_download(obj, function(env) {
        with(env, {
            session$setInputs(export_omics_selection = c("metadata", "dna"), export_use_compass_clones = FALSE)
            dir <- unzip_export(output$btn_download_csv)
            expect_setequal(
                list.files(dir),
                c("metadata_cells.csv", "matrix_dna_genotypes_raw.csv", "run_info.txt")
            )
            meta <- utils::read.csv(file.path(dir, "metadata_cells.csv"))
            expect_false(any(c("Genotypes_Native", "Pct_Native") %in% colnames(meta)))
            expect_false(any(grepl("Genotype origin", readLines(file.path(dir, "run_info.txt")), fixed = TRUE)))
        })
    })

    # Before COMPASS the switch is off and there is nothing to give either
    no_compass <- origin_module_object()
    S4Vectors::metadata(no_compass$mae)$compass <- NULL
    run_download(no_compass, function(env) {
        with(env, {
            session$setInputs(export_omics_selection = c("metadata", "dna"), export_use_compass_clones = TRUE)
            dir <- unzip_export(output$btn_download_csv)
            expect_false("matrix_dna_genotypes_origin.csv" %in% list.files(dir))
            expect_false("clone_native_support.csv" %in% list.files(dir))
        })
    })
})

test_that("the Seurat object has an assay of the origin with the rows and cells of the genotypes", {
    obj <- origin_module_object()
    run_download(obj, function(env) {
        with(env, {
            session$setInputs(export_omics_selection = c("metadata", "dna"), export_use_compass_clones = TRUE)
            seurat <- readRDS(output$btn_download_seurat)
            expect_true(all(c("DNA_Imputed", "DNA_Origin") %in% Seurat::Assays(seurat)))
            codes <- as.matrix(Seurat::GetAssayData(seurat, assay = "DNA_Origin", layer = "counts"))
            genotypes <- as.matrix(Seurat::GetAssayData(seurat, assay = "DNA_Imputed", layer = "counts"))
            expect_identical(dim(codes), dim(genotypes))
            expect_identical(rownames(codes), rownames(genotypes))
            expect_identical(colnames(codes), paste0("c", 1:8))
            expect_equal(unname(codes), unname(expected_origin())) # the codes of the fixture (stored as doubles)
            expect_equal(unname(codes["p.A / c.1", "c6"]), 2) # a native call that the tree changes: imputed
            expect_false(any(codes == 3))
            # The run information and the per-cell columns travel with it
            expect_identical(seurat@misc$ScIGMA_run$genotype_origin$codes, genotype_origin_levels)
            expect_identical(seurat$Genotypes_Native[colnames(seurat)], stats::setNames(c(4L, 2L, 3L, 4L, 3L, 1L, 4L, 0L), paste0("c", 1:8)))
            expect_equal(unname(seurat$Pct_Native), c(100, 50, 75, 100, 75, 25, 100, 0))

            # Native genotypes: no assay of the origin
            session$setInputs(export_use_compass_clones = FALSE)
            native <- readRDS(output$btn_download_seurat)
            expect_false("DNA_Origin" %in% Seurat::Assays(native))
            expect_true("DNA_Raw" %in% Seurat::Assays(native))
            expect_null(native@misc$ScIGMA_run$genotype_origin)
            expect_false("Pct_Native" %in% colnames(native@meta.data))
        })
    })
})

test_that("the MultiAssayExperiment carries the origin, computed when it was not stored", {
    for (stored in c(TRUE, FALSE)) {
        obj <- origin_module_object(with_origin = stored)
        expect_identical(!is.null(S4Vectors::metadata(obj$mae)$compass$origin), stored)
        run_download(obj, function(env) {
            with(env, {
                session$setInputs(export_omics_selection = c("metadata", "dna"), export_use_compass_clones = TRUE)
                exported <- readRDS(output$btn_download_mae)
                compass <- S4Vectors::metadata(exported)$compass
                expect_identical(dimnames(compass$origin), dimnames(expected_origin()))
                expect_identical(unname(compass$origin), unname(expected_origin()))
                expect_identical(compass$origin_levels, genotype_origin_levels)
                colData <- as.data.frame(SummarizedExperiment::colData(exported))
                expect_equal(colData$Pct_Native, c(100, 50, 75, 100, 75, 25, 100, 0))
                expect_true(!is.null(S4Vectors::metadata(exported)$ScIGMA_run$genotype_origin))
            })
        })
        # The object of the session is left as it was
        expect_identical(!is.null(S4Vectors::metadata(obj$mae)$compass$origin), stored)
    }
})

test_that("an object saved with the code of contradicted exports it as imputed", {
    obj <- origin_module_object(with_origin = TRUE)
    # What apply_compass_results() stored until 0.99.6: code 3 where the tree changes a native call
    mae <- obj$mae
    compass <- S4Vectors::metadata(mae)$compass
    compass$origin["chr1:100:A/G", "c6"] <- 3L
    compass$origin["chr1:200:C/T", "c3"] <- 3L
    S4Vectors::metadata(mae)$compass <- compass
    obj$mae <- mae
    run_download(obj, function(env) {
        with(env, {
            session$setInputs(export_omics_selection = c("metadata", "dna"), export_use_compass_clones = TRUE)
            exported <- readRDS(output$btn_download_mae)
            stored <- S4Vectors::metadata(exported)$compass
            expect_identical(unname(stored$origin), unname(expected_origin()))
            expect_false(any(stored$origin == 3L))
            expect_identical(stored$origin_levels, genotype_origin_levels)
            colData <- as.data.frame(SummarizedExperiment::colData(exported))
            expect_identical(colData$Genotypes_Imputed, c(0L, 2L, 1L, 0L, 1L, 3L, 0L, 4L))
        })
    })
})
