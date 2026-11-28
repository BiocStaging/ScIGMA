# The real apply_compass_results(), on the files that COMPASS leaves, stores the
# origin of the genotypes; a new selection of variants removes every COMPASS result.

apply_fixture <- function(obj = precompass_origin_object()) {
    prefix <- file.path(withr::local_tempdir(.local_envir = parent.frame()), "compass")
    write_fake_compass_output(prefix)
    suppressMessages(apply_compass_results(
        obj,
        prefix = prefix,
        target_vars = origin_variant_ids()[1:4],
        seed = 1L,
        chains = 2L,
        chain_length = 10L
    ))
    obj
}

test_that("the origin is stored with the results, for the singlets and the target variants", {
    obj <- apply_fixture()

    expect_identical(colnames(obj$mae[["dna_variants"]]), paste0("c", 1:8)) # d1 and d2 are gone
    imputed <- SummarizedExperiment::assay(obj$mae[["dna_variants"]], "compass_imputed")
    expect_identical(imputed, origin_compass_imputed())

    compass <- S4Vectors::metadata(obj$mae)$compass
    expect_identical(compass$origin, expected_origin())
    expect_identical(compass$origin_levels, genotype_origin_levels)
    expect_identical(compass$target_variants, origin_variant_ids()[1:4])
    expect_true(has_compass(obj))

    # What is stored is what is computed from the assays, and what the summaries read
    expect_identical(compute_compass_origin(obj$mae), compass$origin)
    overall <- summarise_genotype_origin(obj)
    expect_identical(c(overall$N_Native, overall$N_Imputed), c(21L, 11L))
    expect_equal(summarise_genotype_origin(obj, by = "cell")$Pct_Native, c(100, 50, 75, 100, 75, 25, 100, 0))

    # The positional assignment of the node genotypes survives the duplicated gene names of the file
    expect_identical(unname(imputed["chr1:200:C/T", c("c1", "c7")]), c(0L, 1L))
})

test_that("the clones come from the imputed genotypes, one per node", {
    obj <- apply_fixture()
    clones <- obj$dna.clones
    expect_identical(sort(as.integer(table(clones))), c(2L, 3L, 3L))
    same_clone <- function(cells) length(unique(as.character(clones[cells]))) == 1L
    expect_true(same_clone(c("c1", "c2", "c3")))
    expect_true(same_clone(c("c4", "c5", "c6")))
    expect_true(same_clone(c("c7", "c8")))
    per_clone <- summarise_genotype_origin(obj, by = "clone")
    expect_identical(sort(per_clone$N_Cells), c(2L, 3L, 3L))
    expect_equal(sort(per_clone$Pct_Native), sort(c(75, 100 * 8 / 12, 50)))
})

test_that("applying the results leaves the raw object alone", {
    obj <- precompass_origin_object()
    apply_fixture(obj)
    raw <- obj$mae_raw[["dna_variants"]]
    expect_identical(dim(raw), c(5L, 10L))
    expect_false("compass_imputed" %in% SummarizedExperiment::assayNames(raw))
    expect_null(S4Vectors::metadata(obj$mae_raw)$compass)
})

test_that("resetting the analysis forgets the COMPASS results", {
    obj <- apply_fixture()
    expect_true(has_compass(obj))
    obj$reset_analysis()
    expect_false(has_compass(obj))
    experiment <- obj$mae[["dna_variants"]]
    expect_false("compass_imputed" %in% SummarizedExperiment::assayNames(experiment))
    expect_null(S4Vectors::metadata(obj$mae)$compass)
    expect_identical(dim(experiment), c(5L, 10L)) # the doublets are back
    expect_null(obj$dna.clones)
})

test_that("dropping the COMPASS results removes the genotypes, the metadata and the clones", {
    obj <- apply_fixture()
    obj$dna_clones_renamed <- obj$dna.clones
    obj$cnv.active.clones <- obj$dna.clones
    drop_compass_results(obj)

    expect_false(has_compass(obj))
    expect_false("compass_imputed" %in% SummarizedExperiment::assayNames(obj$mae[["dna_variants"]]))
    expect_null(S4Vectors::metadata(obj$mae)$compass)
    expect_null(obj$dna.clones)
    expect_null(obj$dna_clones_renamed)
    expect_null(obj$cnv.active.clones)
    # The native assays stay
    expect_true(all(c("gt", "variant_filter_mask") %in% SummarizedExperiment::assayNames(obj$mae[["dna_variants"]])))
    expect_error(get_genotype_origin(obj), "COMPASS has not been run")

    # Idempotent, and harmless on an object that never ran COMPASS
    expect_no_error(drop_compass_results(obj))
    expect_no_error(drop_compass_results(precompass_origin_object()))

    # An imputed assay that outlived the metadata is removed too
    stale <- compass_origin_object()
    S4Vectors::metadata(stale$mae)$compass <- NULL
    expect_true("compass_imputed" %in% SummarizedExperiment::assayNames(stale$mae[["dna_variants"]]))
    drop_compass_results(stale)
    expect_false("compass_imputed" %in% SummarizedExperiment::assayNames(stale$mae[["dna_variants"]]))
})

test_that("a new selection of variants in the DNA tab removes the stale COMPASS results", {
    obj <- compass_origin_object(with_origin = TRUE)
    # Annotation columns that the selection reads
    rowdata <- S4Vectors::DataFrame(
        variant_id = paste0(c("KIT", "NRAS", "TP53", "WT1", "BCOR"), ":", origin_variant_ids()),
        gene = c("KIT", "NRAS", "TP53", "WT1", "BCOR"),
        protein = paste0("p.", c("A", "B", "C", "D", "E")),
        cdna = paste0("c.", 1:5),
        transcript_id = paste0("ENST", 1:5),
        variant_type = "SNV",
        gene_function = "kinase",
        clinvar = "Pathogenic",
        cell_proportion = c(0.9, 0.8, 0.7, 0.6, 0.1),
        row.names = origin_variant_ids()
    )
    experiment <- obj$mae[["dna_variants"]]
    SummarizedExperiment::rowData(experiment) <- rowdata
    obj$mae[["dna_variants"]] <- experiment
    obj$dna_clones_renamed <- obj$dna.clones
    obj$cnv.active.clones <- obj$dna.clones
    stale_clones <- obj$dna.clones

    local_mocked_bindings(
        showNotification = function(ui, ...) invisible(NULL),
        .package = "shiny"
    )
    suppressWarnings(suppressMessages(shiny::testServer(
        mod_analysis_DNA_server,
        args = list(ScIGMA_data = obj),
        {
            gargoyle::init(
                "dataLoaded", "dnaVariant_filtered", "dnaVariant_selected",
                "dna_clones_renamed", "compass_completed"
            )
            session$flushReact()
            session$setInputs(
                variant_selection_rows_selected = 1:4,
                heatmap_include_all_samples = TRUE,
                heatmap_use_compass_imputed = FALSE,
                btn_filtrer = 1
            )
        }
    )))

    expect_false(has_compass(obj))
    expect_false("compass_imputed" %in% SummarizedExperiment::assayNames(obj$mae[["dna_variants"]]))
    expect_null(S4Vectors::metadata(obj$mae)$compass) # and with it the stored origin
    expect_null(obj$cnv.active.clones)
    expect_null(obj$dna_clones_renamed)
    # The clones are the ones of the cells whose four native calls are all there (c1, c3, c4, c7),
    # not the COMPASS clones of the eight singlets
    expect_false(identical(obj$dna.clones, stale_clones))
    expect_setequal(names(obj$dna.clones), c("c1", "c3", "c4", "c7"))
    # Four signatures of one cell each, numbered by their keys: they start the table of the names
    expect_identical(
        as.character(obj$dna.clones[c("c7", "c4", "c3", "c1")]),
        c("clone_01", "clone_02", "clone_03", "clone_04")
    )
    expect_identical(obj$dna_clone_names$Source, rep("native", 4))
    expect_setequal(obj$dna_clone_names$Clone, levels(obj$dna.clones))
})
