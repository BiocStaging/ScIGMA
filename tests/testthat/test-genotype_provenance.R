# The tables behind the "Genotype provenance" card.

test_that("the provenance tables give the overall, per-variant and per-clone counts", {
    obj <- compass_origin_object()
    tables <- genotype_provenance_tables(obj)
    expect_identical(names(tables), c("overall", "variant", "clone"))
    expect_identical(tables$overall$N_Native, 21L)

    # The variants carry the label that the user chose
    expect_identical(tables$variant$Variant, origin_variants_filtered()$label)
    expect_identical(tables$variant$Variant_ID, origin_variant_ids()[1:4])
    expect_identical(tables$variant$N_Native, c(4L, 5L, 6L, 6L))

    expect_identical(tables$clone$Clone, levels(origin_clones()))
    expect_equal(tables$clone$Pct_Native, c(75, 100 * 8 / 12, 50))

    # No clones: no clone table; no label: the id
    obj$dna.clones <- NULL
    obj$variants.filtered <- NULL
    without <- genotype_provenance_tables(obj)
    expect_null(without$clone)
    expect_identical(without$variant$Variant, origin_variant_ids()[1:4])
})

test_that("a variant without a label keeps its id", {
    obj <- compass_origin_object()
    selected <- obj$variants.filtered
    selected$label[2] <- NA
    obj$variants.filtered <- selected
    expect_identical(
        provenance_variant_labels(obj, origin_variant_ids()[1:4]),
        c(origin_variants_filtered()$label[1], origin_variant_ids()[2], origin_variants_filtered()$label[3:4])
    )
    # A variant that is not in the selection keeps its id
    expect_identical(provenance_variant_labels(obj, "chr9:1:A/C"), "chr9:1:A/C")
})

test_that("the table for the screen reads count and percentage", {
    obj <- compass_origin_object()
    shown <- provenance_display_table(genotype_provenance_tables(obj)$clone)
    expect_identical(colnames(shown), c("Clone", "N_Cells", "Calls", "Native", "Imputed", "Cells_Fully_Native"))
    expect_identical(shown$Native, c("9 (75%)", "8 (67%)", "4 (50%)"))
    expect_identical(shown$Imputed, c("3 (25%)", "4 (33%)", "4 (50%)"))
    expect_identical(shown$Cells_Fully_Native, c("33%", "33%", "50%"))

    overall <- provenance_display_table(genotype_provenance_tables(obj)$overall)
    expect_identical(overall$Native, "21 (66%)")
})

test_that("the CSV has one row per level of the three tables", {
    obj <- compass_origin_object()
    csv <- provenance_csv_table(genotype_provenance_tables(obj))
    expect_identical(
        colnames(csv),
        c("Table", "Level", "N_Calls", "N_Native", "N_Imputed", "Pct_Native", "Pct_Imputed")
    )
    expect_identical(csv$Table, c("overall", rep("variant", 4), rep("clone", 3)))
    expect_identical(csv$Level[1:5], c("all calls", origin_variants_filtered()$label))
    expect_identical(csv$N_Calls, c(32L, 8L, 8L, 8L, 8L, 12L, 12L, 8L))
    expect_equal(csv$Pct_Native[1], 100 * 21 / 32)
    # Without clones the clone block is left out
    obj$dna.clones <- NULL
    expect_identical(unique(provenance_csv_table(genotype_provenance_tables(obj))$Table), c("overall", "variant"))
})

test_that("the DNA tab shows where the genotypes come from, and gives them as a CSV and the heatmap as a PDF", {
    obj <- compass_origin_object()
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

    local_mocked_bindings(showNotification = function(ui, ...) invisible(NULL), .package = "shiny")
    suppressWarnings(suppressMessages(shiny::testServer(
        mod_analysis_DNA_server,
        args = list(ScIGMA_data = obj),
        {
            gargoyle::init(
                "dataLoaded", "dnaVariant_filtered", "dnaVariant_selected",
                "dna_clones_renamed", "compass_completed"
            )
            session$flushReact()

            # The card says what COMPASS inferred
            html <- as.character(output$provenance_ui$html)
            expect_match(
                html,
                "21 (66%) native, 11 (34%) imputed, out of 32 calls.",
                fixed = TRUE
            )
            expect_match(html, "not an independent confirmation", fixed = TRUE)
            expect_match(output$provenance_variant_table, "p.A / c.1", fixed = TRUE)
            expect_match(output$provenance_clone_table, "clone_01", fixed = TRUE)
            csv <- utils::read.csv(output$btn_download_provenance)
            expect_identical(csv$Table, c("overall", rep("variant", 4), rep("clone", 3)))
            expect_identical(csv$N_Native[1], 21L)

            # The heatmap that is drawn, with the genotype origin, is what the PDF holds
            session$setInputs(
                variant_selection_rows_selected = 1:4,
                heatmap_include_all_samples = TRUE,
                heatmap_show_origin = TRUE,
                heatmap_use_compass_imputed = TRUE
            )
            expect_s4_class(current_heatmap(), "Heatmap")
            expect_identical(names(current_heatmap()@right_annotation@anno_list), "native")
            expect_identical(
                as.character(current_heatmap()@column_title),
                c("50% native", "62% native", "75% native", "75% native")
            )

            # The share of native calls of the clones can be left out
            session$setInputs(heatmap_show_clone_native = FALSE)
            expect_null(current_heatmap()@right_annotation)
            expect_length(current_heatmap()@column_title, 4L)
            session$setInputs(heatmap_show_clone_native = TRUE)
            expect_false(is.null(current_heatmap()@right_annotation))
            pdf_file <- output$btn_dna_variant_download
            expect_identical(rawToChar(readBin(pdf_file, "raw", 4L)), "%PDF")
            expect_gt(file.size(pdf_file), 2000)

            # With the switch off the heatmap shows the genotypes alone
            session$setInputs(heatmap_show_origin = FALSE)
            expect_null(current_heatmap()@right_annotation)
            expect_true(all(current_heatmap()@matrix %in% c("WT", "HET", "HOM")))
        }
    )))
})
