# The share of native genotypes behind each clone, in labels and captions.

test_that("a clone is labelled with its size and its share of native calls", {
    obj <- compass_origin_object()
    expect_identical(
        clone_support_labels(obj),
        c(
            clone_01 = "clone_01 (n = 3; 75% native)",
            clone_02 = "clone_02 (n = 3; 67% native)", # 8 of 12 calls
            clone_03 = "clone_03 (n = 2; 50% native)"
        )
    )
    # Clones given by the caller, here without the cell c8 and with a clone that has no call
    partial <- stats::setNames(
        factor(c("clone_01", "clone_01", "clone_03", "Missing"), levels = c("clone_01", "clone_03", "Missing")),
        c("c1", "c2", "c7", "nobody")
    )
    labels <- clone_support_labels(obj, partial)
    expect_identical(names(labels), c("clone_01", "clone_03", "Missing"))
    expect_identical(labels[["clone_01"]], "clone_01 (n = 2; 75% native)") # c1 four native, c2 two of four
    expect_identical(labels[["clone_03"]], "clone_03 (n = 1; 100% native)") # c7 only
    expect_identical(labels[["Missing"]], "Missing") # no call to count

    # Clones renamed by the user: the labels follow the names that are there now
    renamed <- origin_clones()
    levels(renamed) <- c("tumour", "subclone", "rare")
    expect_identical(unname(clone_support_labels(obj, renamed))[1], "tumour (n = 3; 75% native)")
})

test_that("the labels are the names of the clones when there is nothing to say", {
    obj <- compass_origin_object()
    plain <- c(clone_01 = "clone_01", clone_02 = "clone_02", clone_03 = "clone_03")
    expect_identical(clone_support_labels(obj, show_origin = FALSE), plain)
    expect_identical(clone_support_labels(obj, use_compass = FALSE), plain)
    expect_identical(clone_support_labels(obj, use_compass = NULL), plain)
    # No COMPASS results
    S4Vectors::metadata(obj$mae)$compass <- NULL
    expect_identical(clone_support_labels(obj), plain)
    # Character clones
    expect_identical(clone_support_labels(obj, c(a = "x", b = "y")), c(x = "x", y = "y"))
})

test_that("the caption says where the clones come from", {
    obj <- compass_origin_object()
    expect_identical(
        clone_source_caption(obj),
        "Clones: COMPASS, from genotypes that are native 66%, imputed 34% (32 calls)"
    )
    # For some cells only: c1 and c8, four calls each, native 4 and imputed 4
    expect_identical(
        clone_source_caption(obj, cells = c("c1", "c8")),
        "Clones: COMPASS, from genotypes that are native 50%, imputed 50% (8 calls)"
    )
    expect_match(clone_source_caption(obj, use_compass = FALSE), "native calls of the cells whose genotypes are all there", fixed = TRUE)
    expect_match(clone_source_caption(ScIGMA_object$new()), "native calls", fixed = TRUE)
    expect_identical(clone_source_caption(obj, cells = "nobody"), "Clones: COMPASS (no inferred call)")
})

test_that("the shares of the origins are percentages of the inferred calls", {
    shares <- origin_shares(expected_origin())
    expect_identical(shares$calls, 32L)
    expect_equal(c(shares$native, shares$imputed), 100 * c(21, 11) / 32)
    expect_null(shares$contradicted)
    expect_identical(shares$variants, 4L)
    none <- origin_shares(matrix(0L, nrow = 2, ncol = 3))
    expect_identical(none$calls, 0L)
    expect_true(is.na(none$native))
    expect_identical(none$variants, 0L)

    # A variant that COMPASS was not given (row of 0) is not a call: 4 calls in 6 cells
    mixed <- matrix(c(1L, 2L, 0L, 0L, 1L, 2L), nrow = 2, byrow = TRUE)
    partial <- origin_shares(mixed)
    expect_identical(partial$calls, 4L)
    expect_equal(c(partial$native, partial$imputed), c(50, 50))
    expect_identical(partial$variants, 2L)
})

test_that("the clones and their colours can be renamed by their labels", {
    clones <- stats::setNames(factor(c("clone_02", "clone_01", "clone_02")), c("a", "b", "c"))
    labels <- c(clone_01 = "clone_01 (n = 1)", clone_02 = "clone_02 (n = 2)")
    renamed <- relabel_clones(clones, labels)
    expect_identical(levels(renamed), c("clone_01 (n = 1)", "clone_02 (n = 2)"))
    expect_identical(as.character(renamed), c("clone_02 (n = 2)", "clone_01 (n = 1)", "clone_02 (n = 2)"))
    expect_identical(names(renamed), c("a", "b", "c"))

    colors <- c(clone_01 = "#111111", clone_02 = "#222222", Missing = "#e0e0e0")
    expect_identical(
        relabel_clone_colors(colors, labels),
        c("clone_01 (n = 1)" = "#111111", "clone_02 (n = 2)" = "#222222", Missing = "#e0e0e0")
    )
    expect_null(relabel_clone_colors(NULL, labels))
})

test_that("the values typed in the controls are read as a threshold and a mode", {
    expect_identical(native_pct_value(50), 50)
    expect_identical(native_pct_value("35"), 35)
    expect_identical(native_pct_value(250), 100)
    for (bad in list(NULL, NA, -1, "abc", c(1, 2), numeric(0))) {
        expect_identical(native_pct_value(bad), 0)
    }
    expect_identical(native_mode_value("remove"), "remove")
    expect_identical(native_mode_value("grey"), "grey")
    expect_identical(native_mode_value(NULL), "grey")
    expect_identical(native_mode_value("anything"), "grey")
})

test_that("the colours of the clones follow their labels, with a grey for the cells below the threshold", {
    colors <- c(clone_01 = "#111111", clone_02 = "#222222")
    labels <- c(clone_01 = "clone_01 (n = 1)", clone_02 = "clone_02 (n = 2)")
    expect_null(clone_colour_values(NULL, labels, c("a", "Missing")))
    expect_identical(
        clone_colour_values(colors, labels, names(labels)),
        c("clone_01 (n = 1)" = "#111111", "clone_02 (n = 2)" = "#222222", Missing = "#e0e0e0")
    )
    # A "Missing" colour of the object is kept, not doubled
    with_missing <- clone_colour_values(c(colors, Missing = "#fafafa"), labels, names(labels))
    expect_identical(names(with_missing), c("clone_01 (n = 1)", "clone_02 (n = 2)", "Missing"))
    expect_identical(with_missing[["Missing"]], "#fafafa")
    greyed <- clone_colour_values(colors, labels, names(labels), "Below 50% native (n = 3)")
    expect_identical(greyed[["Below 50% native (n = 3)"]], "#b0b0b0")
    # Without colours for the clones: default hues for them, the grey for the cells below
    default <- clone_colour_values(NULL, labels, c(unname(labels), "Missing", "Below 50% native (n = 3)"), "Below 50% native (n = 3)")
    expect_identical(names(default), c("clone_01 (n = 1)", "clone_02 (n = 2)", "Missing", "Below 50% native (n = 3)"))
    expect_identical(unname(default[c("Missing", "Below 50% native (n = 3)")]), c("#e0e0e0", "#b0b0b0"))
    expect_length(unique(default[1:2]), 2L)
})

test_that("the clones of the CNV analysis keep how many cells were left out", {
    obj <- compass_origin_object()
    none <- cnv_active_clones(obj, origin_clones(), 0)
    expect_identical(none, origin_clones())
    expect_null(attr(none, "native_filter"))
    obj$cnv.active.clones <- none
    expect_null(cnv_native_note(obj))

    kept <- cnv_active_clones(obj, origin_clones(), 50)
    expect_identical(names(kept), paste0("c", c(1:5, 7)))
    expect_identical(attr(kept, "native_filter"), list(min_native_pct = 50, n_below = 2L))
    obj$cnv.active.clones <- kept
    expect_identical(cnv_native_note(obj), "Cells below 50% native genotype calls: left out (n = 2)")
    expect_identical(cnv_native_note(ScIGMA_object$new()), NULL)
    expect_error(cnv_active_clones(obj, origin_clones(), 100.5), "No cell has at least 100.5%")
})

test_that("the native clones of the fixture are those of the DNA heatmap", {
    obj <- precompass_origin_object()
    clones <- generate_dna_variant_heatmap(obj, obj$variants.filtered)$clones
    expect_identical(clones[names(origin_native_clones())], origin_native_clones())
    expect_setequal(names(clones), names(origin_native_clones()))
})

test_that("the native clones of the CNV analysis are not restricted and carry no native share", {
    obj <- compass_origin_object(with_origin = TRUE)
    # The COMPASS clones: restricted by the threshold, labelled with their native share
    compass_kept <- cnv_active_clones(obj, origin_clones(), 50)
    expect_identical(attr(compass_kept, "native_filter")$n_below, 2L)
    obj$cnv.active.clones <- compass_kept
    expect_match(cnv_clone_labels(obj)[["clone_01"]], "% native)", fixed = TRUE)

    # The native clones: the threshold leaves nothing out, the labels are the names
    native <- origin_native_clones()
    kept <- cnv_active_clones(obj, native, 50, use_compass = FALSE)
    expect_identical(names(kept), names(native))
    expect_identical(as.character(kept), as.character(native))
    expect_null(attr(kept, "native_filter"))
    expect_false(attr(kept, "compass_clones"))
    obj$cnv.active.clones <- kept
    expect_identical(cnv_clone_labels(obj), stats::setNames(levels(native), levels(native)))
    expect_null(cnv_native_note(obj))
})

test_that("the caption says what the threshold left out, whether or not the origin is shown", {
    obj <- compass_origin_object()
    restriction <- restrict_clones_by_native_support(obj, origin_clones(), TRUE, 50)
    # The calls of the six cells that stay: 20 native and 4 imputed of 24
    both <- clone_figure_caption(obj, TRUE, NULL, TRUE, restriction)
    expect_identical(
        both,
        paste0(
            "Clones: COMPASS, from genotypes that are native 83%, imputed 17% (24 calls)\n",
            "Cells below 50% native genotype calls: left out (n = 2)"
        )
    )
    expect_identical(
        clone_figure_caption(obj, TRUE, NULL, FALSE, restriction),
        "Cells below 50% native genotype calls: left out (n = 2)"
    )
    # Cells given: those of the figure, without the cells left out (c6 is out): c3 has 3 native and 1
    # imputed call (the tree changes a native call), c5 has 3 native and 1 imputed call, so 6 native calls of 8
    shown <- clone_figure_caption(obj, TRUE, c("c3", "c5", "c6"), TRUE, restriction)
    expect_match(shown, "native 75%", fixed = TRUE)
    expect_match(shown, "(8 calls)", fixed = TRUE)
    none <- restrict_clones_by_native_support(obj, origin_clones(), TRUE, 0)
    expect_identical(clone_figure_caption(obj, TRUE, NULL, TRUE, none), clone_source_caption(obj, TRUE, NULL))
    expect_null(clone_figure_caption(obj, TRUE, NULL, FALSE, none))
})
