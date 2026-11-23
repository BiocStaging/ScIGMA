# The genotype heatmap shows where each genotype comes from: the hue is the
# genotype, the lightness the origin, and strips give the share of native calls.

# The key that each cell of the fixture must have after COMPASS: the COMPASS
# genotype and the origin, computed here from the tables of the helper.
expected_keys <- function() {
    imputed <- origin_compass_imputed()[1:4, , drop = FALSE]
    origin <- expected_origin()
    genotype <- c("WT", "HET", "HOM")[imputed + 1L]
    origin_label <- c("not inferred", "native", "imputed")[origin + 1L]
    keys <- matrix(paste(genotype, origin_label, sep = " | "), nrow = 4, dimnames = dimnames(imputed))
    t(keys) # cells x variants
}
draw_to_null <- function(heatmap) {
    grDevices::pdf(NULL)
    withr::defer(grDevices::dev.off())
    ComplexHeatmap::draw(heatmap)
}
strip_names <- function(annotation) names(annotation@anno_list)

test_that("the origin matrix is read as the percentage of native calls per cell and per variant", {
    origin <- matrix(
        c(
            1, 1, 2, 2, # cell 1: 2 native of 4
            0, 0, 0, 0, # cell 2: nothing inferred
            1, 1, 1, 1 # cell 3: all native
        ),
        nrow = 3,
        byrow = TRUE
    )
    storage.mode(origin) <- "integer"
    expect_equal(origin_pct_native(origin), c(50, NA, 100))
    expect_equal(origin_pct_native(origin, margin = 2L), c(100, 100, 50, 50)) # columns 3 and 4: imputed, native
    expect_false(exists("origin_pct_contradicted", mode = "function"))
})

test_that("the drawn cells are the genotypes, or the genotypes with their origin", {
    gt <- matrix(c(0L, 1L, 2L, NA, 1L, 0L), nrow = 2, dimnames = list(c("a", "b"), c("x", "y", "z")))
    plain <- heatmap_genotype_encoding(gt)
    expect_identical(plain$matrix, matrix(c("WT", "HET", "HOM", NA, "HET", "WT"), nrow = 2, dimnames = dimnames(gt)))
    expect_identical(names(plain$col), c("WT", "HET", "HOM"))
    expect_identical(unname(plain$col), unname(genotype_base_palette()[c("WT", "HET", "HOM")]))
    expect_identical(plain$legend$at, c("WT", "HET", "HOM"))

    origin <- matrix(c(1L, 2L, 2L, 0L, 1L, 2L), nrow = 2, dimnames = dimnames(gt))
    with_origin <- heatmap_genotype_encoding(gt, origin, title = "T")
    expect_identical(
        with_origin$matrix,
        matrix(
            c("WT | native", "HET | imputed", "HOM | imputed", NA, "HET | native", "WT | imputed"),
            nrow = 2,
            dimnames = dimnames(gt)
        )
    )
    expect_length(with_origin$col, 6L)
    expect_identical(names(with_origin$col), setdiff(genotype_key_levels(TRUE), "Missing/ADO"))
    expect_identical(with_origin$legend$at, names(with_origin$col))
    expect_identical(with_origin$legend$labels[1:3], c("WT native", "WT imputed", "HET native"))
    expect_identical(with_origin$legend$title, "T")
    expect_identical(with_origin$legend$ncol, 3L)

    # No genotype, or a genotype with no origin: nothing is drawn
    gap <- heatmap_genotype_encoding(matrix(c(1L, 1L), nrow = 1), matrix(c(0L, 1L), nrow = 1))
    expect_identical(gap$matrix, matrix(c(NA, "HET | native"), nrow = 1))
    # The code that objects saved before 0.99.7 used for "contradicted" is not one of the origins
    unknown <- heatmap_genotype_encoding(matrix(2L, nrow = 1), matrix(3L, nrow = 1))
    expect_identical(unknown$matrix, matrix(NA_character_, nrow = 1))
})

test_that("after COMPASS the heatmap draws the genotype x origin of each cell, aligned with its clone", {
    obj <- compass_origin_object()
    result <- generate_dna_variant_heatmap(obj, obj$variants.filtered, use_imputed = TRUE)
    expect_identical(names(result), c("heatmap", "clones"))
    ht <- result$heatmap
    expect_s4_class(ht, "Heatmap")

    keys <- expected_keys()
    drawn <- ht@matrix
    expect_identical(sort(rownames(drawn)), paste0("c", 1:8))
    expect_identical(colnames(drawn), origin_variant_ids()[1:4])
    # Every cell has the right key, whatever the order of the rows
    expect_identical(drawn, keys[rownames(drawn), colnames(drawn)])
    expect_identical(drawn["c6", origin_variant_ids()[1]], "HET | imputed") # native WT, tree HET
    expect_identical(drawn["c5", origin_variant_ids()[1]], "HET | imputed") # flagged by the filter mask
    expect_identical(drawn["c8", origin_variant_ids()[4]], "HOM | imputed")

    # Inside a clone the cells run from the most native to the least native
    rows <- paste(rownames(drawn), collapse = ",")
    expect_match(rows, "c1,c3,c2", fixed = TRUE) # 100, 75, 50 % native
    expect_match(rows, "c4,c5,c6", fixed = TRUE) # 100, 75, 25
    expect_match(rows, "c7,c8", fixed = TRUE) # 100, 0
    # The clones that the figure returns are the ones of the cells it shows
    expect_setequal(names(result$clones), paste0("c", 1:8))

    # Six colours, the legend, the strips and the titles of the clones
    # ComplexHeatmap keeps the colours and the legend entries of the keys that occur
    # (all of them in the fixture), in the order of the palette
    occurring <- intersect(names(genotype_origin_palette())[-(1:4)], unique(as.vector(drawn)))
    expect_length(occurring, 6L)
    expect_setequal(names(ht@matrix_color_mapping@colors), occurring)
    expect_identical(ht@matrix_legend_param$at, occurring)
    expect_identical(strip_names(ht@right_annotation), "% native")
    expect_identical(strip_names(ht@top_annotation), "Native (%)")
    titles <- as.character(ht@row_title)
    expect_length(titles, 3L)
    expect_true(all(grepl("% native", titles)))
    expect_setequal(sub("\n.*", "", titles), levels(result$clones))
    expect_match(ht@matrix_legend_param$title, "COMPASS: 66% native", fixed = TRUE)

    expect_no_error(draw_to_null(ht))
})

test_that("the share of native calls of each clone is the one computed from the origin", {
    obj <- compass_origin_object()
    result <- generate_dna_variant_heatmap(obj, obj$variants.filtered, use_imputed = TRUE)
    titles <- as.character(result$heatmap@row_title)
    by_clone <- summarise_genotype_origin(obj, by = "clone", clones = result$clones)
    for (i in seq_len(nrow(by_clone))) {
        title <- titles[startsWith(titles, paste0(by_clone$Clone[i], "\n"))]
        expect_identical(title, sprintf("%s\n%.0f%% native", by_clone$Clone[i], by_clone$Pct_Native[i]))
    }
})

test_that("clones renamed by the user keep their cells and their origin", {
    obj <- compass_origin_object()
    renamed <- stats::setNames(
        factor(c(rep("tumour", 3), rep("subclone", 3), rep("rare", 2)), levels = c("tumour", "subclone", "rare")),
        paste0("c", 1:8)
    )
    obj$dna_clones_renamed <- renamed
    result <- generate_dna_variant_heatmap(obj, obj$variants.filtered, use_imputed = TRUE)
    drawn <- result$heatmap@matrix
    expect_identical(drawn, expected_keys()[rownames(drawn), colnames(drawn)])
    expect_match(paste(rownames(drawn), collapse = ","), "c1,c3,c2,c4,c5,c6,c7,c8", fixed = TRUE)
    expect_setequal(sub("\n.*", "", as.character(result$heatmap@row_title)), c("tumour", "subclone", "rare"))
})

test_that("without the origin the heatmap shows the COMPASS genotypes alone, in the order of the clones", {
    obj <- compass_origin_object()
    with_origin <- generate_dna_variant_heatmap(obj, obj$variants.filtered, use_imputed = TRUE)
    plain <- generate_dna_variant_heatmap(obj, obj$variants.filtered, use_imputed = TRUE, show_origin = FALSE)
    ht <- plain$heatmap
    drawn <- ht@matrix
    genotypes <- sub(" \\| .*", "", expected_keys())
    expect_identical(drawn, genotypes[rownames(drawn), colnames(drawn)])
    expect_true(all(drawn %in% c("WT", "HET", "HOM")))
    expect_null(ht@right_annotation)
    expect_null(ht@top_annotation)
    expect_identical(sort(names(ht@matrix_color_mapping@colors)), c("HET", "HOM", "WT"))
    expect_false(grepl("native", ht@matrix_legend_param$title))
    # The clones do not depend on whether the origin is shown
    expect_identical(plain$clones, with_origin$clones)
    expect_no_error(draw_to_null(ht))
})

test_that("with the native calls the heatmap says so and has no origin to show", {
    obj <- compass_origin_object()
    for (include_all in c(TRUE, FALSE)) {
        result <- generate_dna_variant_heatmap(
            obj, obj$variants.filtered,
            heatmap_include_all_samples = include_all, use_imputed = FALSE
        )
        ht <- result$heatmap
        drawn <- ht@matrix
        expect_true(all(drawn %in% c("WT", "HET", "HOM", NA)))
        expect_null(ht@right_annotation)
        expect_match(ht@matrix_legend_param$title, "native calls", fixed = TRUE)
        # Only the cells with the four native calls are clustered: c1, c3, c4, c7
        expect_setequal(rownames(drawn)[1:4], c("c1", "c3", "c4", "c7"))
        expect_equal(nrow(drawn), if (include_all) 8L else 4L)
        expect_no_error(draw_to_null(ht))
    }
    # c3 has HET at v2 natively, and the native heatmap shows it as such
    shown <- generate_dna_variant_heatmap(obj, obj$variants.filtered, use_imputed = FALSE)$heatmap@matrix
    expect_identical(shown["c3", origin_variant_ids()[2]], "HET")
})

test_that("a variant that COMPASS was not given is drawn as missing, without an origin", {
    obj <- compass_origin_object()
    five <- S4Vectors::DataFrame(
        variant_id = paste0(c("KIT", "NRAS", "TP53", "WT1", "BCOR"), ":", origin_variant_ids()),
        gene = c("KIT", "NRAS", "TP53", "WT1", "BCOR"),
        cdna = paste0("c.", 1:5),
        row.names = origin_variant_ids()
    )
    result <- generate_dna_variant_heatmap(obj, five, use_imputed = TRUE)
    drawn <- result$heatmap@matrix
    expect_true(all(is.na(drawn[, origin_variant_ids()[5]])))
    expect_true(all(!is.na(drawn[, origin_variant_ids()[1:4]])))
    expect_no_error(draw_to_null(result$heatmap))
})

test_that("an object that has no COMPASS results cannot draw the imputed heatmap", {
    obj <- compass_origin_object()
    S4Vectors::metadata(obj$mae)$compass <- NULL # the assay outlives the metadata
    expect_error(
        generate_dna_variant_heatmap(obj, obj$variants.filtered, use_imputed = TRUE),
        "COMPASS"
    )
})
