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
# The texts at the right of the heatmap (one per clone, in the order of the slices)
right_labels <- function(heatmap) heatmap@right_annotation@anno_list[[1L]]@fun@var_env$labels
# The colours of the bar of the clones at the left, as #RRGGBB (ComplexHeatmap adds an alpha)
cluster_bar_colours <- function(heatmap) {
    toupper(substr(heatmap@left_annotation@anno_list[["Cluster"]]@color_mapping@colors, 1, 7))
}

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
    expect_false(exists("heatmap_origin_annotations", mode = "function")) # the bars are gone
})

test_that("the share of native calls is written as text, for a clone, a variant and a block without call", {
    origin <- matrix(
        c(
            1L, 1L, 2L, 2L, # cell 1: 2 native of 4
            1L, 0L, 0L, 2L, # cell 2: 1 native, 1 imputed, 2 not inferred
            1L, 1L, 1L, 1L, # cell 3: all native
            0L, 0L, 0L, 0L # cell 4: nothing inferred
        ),
        nrow = 4,
        byrow = TRUE,
        dimnames = list(paste0("cell", 1:4), paste0("v", 1:4))
    )
    expect_identical(native_share_label(origin[1, , drop = FALSE]), "50% native")
    expect_identical(native_share_label(origin), "70% native") # 7 native of 10 inferred calls
    expect_identical(native_share_label(origin[4, , drop = FALSE]), "")
    # An exact half goes to the even number on every platform: 5 of 8 is 62.5
    expect_identical(native_share_label(matrix(c(rep(1L, 5L), rep(2L, 3L)), nrow = 1)), "62% native")
    expect_identical(native_share_label(matrix(c(1L, 2L, 2L, 2L, 2L, 2L, 2L, 2L), nrow = 1)), "12% native")

    # Per clone (rows): clone A = cells 1 and 2 (3 native of 6 calls), clone B = cell 3 (4 of 4),
    # clone C = cell 4 (no call)
    split <- factor(c("A", "A", "B", "C"), levels = c("B", "A", "C"))
    expect_identical(
        heatmap_clone_native_labels(origin, split),
        c(B = "100% native", A = "50% native", C = "")
    )
    # A level without row is not a slice of the heatmap
    expect_identical(
        names(heatmap_clone_native_labels(origin, factor(c("A", "A", "B", "B"), levels = c("A", "B", "Z")))),
        c("A", "B")
    )

    # Per variant (columns), in the order of the slices: v1 3 native of 3 calls, v2 2 of 2, v3 1 of 2,
    # v4 1 of 3
    expect_identical(
        heatmap_variant_native_labels(origin, paste0("v", 1:4)),
        c(v1 = "100% native", v2 = "100% native", v3 = "50% native", v4 = "33% native")
    )
    # Two columns of one slice are pooled: v1 and v2 give 5 of 5, v3 and v4 give 2 of 5
    expect_identical(
        heatmap_variant_native_labels(origin, c("x", "x", "y", "y")),
        c(x = "100% native", y = "40% native")
    )
    # The slices keep their order of appearance
    expect_identical(names(heatmap_variant_native_labels(origin, c("y", "y", "x", "x"))), c("y", "x"))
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
    # No bar: the share of native calls is text, above each variant and at the right of each clone
    expect_null(ht@top_annotation)
    expect_identical(strip_names(ht@right_annotation), "native")
    expect_identical(as.character(ht@column_title), c("50% native", "62% native", "75% native", "75% native"))
    # The clones keep their names at the left, without a share
    expect_identical(as.character(ht@row_title), levels(result$clones))
    # c4-c6 (clone_01 of the heatmap): 8 native of 12; c1-c3: 9 of 12; c7-c8: 4 of 8
    expect_identical(right_labels(ht), c("67% native", "75% native", "50% native"))
    expect_match(ht@matrix_legend_param$title, "COMPASS: 66% native", fixed = TRUE)

    expect_no_error(draw_to_null(ht))
})

test_that("the share of native calls of each clone is the one computed from the origin", {
    obj <- compass_origin_object()
    result <- generate_dna_variant_heatmap(obj, obj$variants.filtered, use_imputed = TRUE)
    labels <- right_labels(result$heatmap)
    by_clone <- summarise_genotype_origin(obj, by = "clone", clones = result$clones)
    expect_identical(as.character(result$heatmap@row_title), by_clone$Clone)
    expect_identical(labels, sprintf("%.0f%% native", round(by_clone$Pct_Native)))
    # The variants: the share computed from the origin of the displayed cells
    by_variant <- summarise_genotype_origin(obj, by = "variant")
    expect_identical(
        as.character(result$heatmap@column_title),
        sprintf("%.0f%% native", round(by_variant$Pct_Native[match(colnames(result$heatmap@matrix), by_variant$Variant_ID)]))
    )
})

test_that("the share of native calls of the clones can be left out, the one of the variants stays", {
    obj <- compass_origin_object()
    ht <- generate_dna_variant_heatmap(obj, obj$variants.filtered, use_imputed = TRUE, show_clone_native = FALSE)$heatmap
    expect_null(ht@right_annotation)
    expect_null(ht@top_annotation)
    expect_identical(as.character(ht@column_title), c("50% native", "62% native", "75% native", "75% native"))
    expect_identical(as.character(ht@row_title), c("clone_01", "clone_02", "clone_03"))
    expect_no_error(draw_to_null(ht))

    # It does not change what is drawn
    with <- generate_dna_variant_heatmap(obj, obj$variants.filtered, use_imputed = TRUE)$heatmap
    expect_identical(ht@matrix, with@matrix)
})

test_that("the bar of the clones at the left has the colours of the other figures of the clones", {
    obj <- compass_origin_object()
    clones <- c("clone_01", "clone_02", "clone_03")
    # Without palette in the object: the default palette, as the application generates it
    default <- generate_dna_variant_heatmap(obj, obj$variants.filtered, use_imputed = TRUE)$heatmap
    expect_identical(
        unname(cluster_bar_colours(default)[clones]),
        unname(toupper(substr(clone_colors_of(obj, clones), 1, 7)))
    )
    expect_false(any(cluster_bar_colours(default) %in% toupper(colorBlindness::paletteMartin[-1][1:3])))

    # With the palette of the object (chosen, or kept when a clone is renamed)
    obj$dna_clone_colors <- c(clone_01 = "#112233", clone_02 = "#445566", clone_03 = "#778899")
    ht <- generate_dna_variant_heatmap(obj, obj$variants.filtered, use_imputed = TRUE)$heatmap
    expect_identical(cluster_bar_colours(ht)[clones], c(clone_01 = "#112233", clone_02 = "#445566", clone_03 = "#778899"))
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
    expect_setequal(as.character(result$heatmap@row_title), c("tumour", "subclone", "rare"))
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
    expect_length(ht@column_title, 0L) # no share of native calls without the origin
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
