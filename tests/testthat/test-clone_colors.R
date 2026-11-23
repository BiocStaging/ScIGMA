# A clone has the same colour in every figure of the DNA clones: the one of the
# palette of the object (obj$dna_clone_colors).

# The colours as #RRGGBB: ComplexHeatmap adds an opaque alpha to the ones it draws
rgb_only <- function(colors) toupper(substr(colors, 1, 7))

# The colour of each clone in the bar at the left of the CNV heatmap
cnv_bar_colors <- function(obj) {
    heatmap <- plot_cnv_heatmap(obj, obj$ploidy.mtx)
    mapping <- heatmap@left_annotation@anno_list[["Group"]]@color_mapping
    rgb_only(mapping@colors)
}

test_that("the clone colours come from the palette of the object, with a default for the others", {
    obj <- origin_module_object(with_cnv = TRUE)
    obj$dna_clone_colors <- c(clone_01 = "#112233", clone_02 = "#445566", Missing = "#e0e0e0")
    colors <- clone_colors_of(obj, c("clone_02", "clone_01", "unassigned", "clone_09"))
    expect_identical(names(colors), c("clone_02", "clone_01", "unassigned", "clone_09"))
    expect_identical(colors[c("clone_02", "clone_01")], c(clone_02 = "#445566", clone_01 = "#112233"))
    expect_identical(colors[["unassigned"]], "#bdbdbd")
    # A clone that the palette does not cover gets its colour in the default palette of the clones shown
    shown <- c("clone_02", "clone_01", "unassigned", "clone_09")
    expect_identical(colors[["clone_09"]], unname(generate_clone_palette(shown)[["clone_09"]]))
    # A factor of clones is read as its names
    expect_identical(names(clone_colors_of(obj, factor(c("clone_02", "clone_01")))), c("clone_02", "clone_01"))
})

test_that("the clone bar of the CNV heatmap has the colours of the other figures of the clones", {
    withr::local_pdf(tempfile(fileext = ".pdf"))
    obj <- origin_module_object(with_cnv = TRUE)
    clones <- levels(obj$dna.clones)

    # The palette that the application generates: the clone bar is not viridis any more
    obj$dna_clone_colors <- generate_clone_palette(obj$dna.clones)
    bar <- cnv_bar_colors(obj)
    expect_identical(bar[clones], rgb_only(obj$dna_clone_colors[clones]))
    expect_false(any(bar[clones] %in% rgb_only(viridis::viridis(length(clones)))))

    # The same colours as the UMAP of the clones and as the heatmap of the proteins
    p <- generate_multi_umap_dna_clones(obj, show_origin = FALSE)
    layer <- ggplot2::ggplot_build(p)$data[[1]]
    umap_colour <- vapply(
        clones,
        function(clone) unique(layer$colour[as.character(p$data$dna_clones) == clone]),
        character(1)
    )
    expect_identical(rgb_only(unname(umap_colour)), unname(bar[clones]))
    expect_identical(rgb_only(unname(clone_colors_of(obj, clones))), unname(bar[clones]))

    # A palette chosen by the user, or one that was renamed with the clones
    obj$dna_clone_colors <- c(clone_01 = "#112233", clone_02 = "#445566", clone_03 = "#778899")
    expect_identical(cnv_bar_colors(obj)[clones], rgb_only(obj$dna_clone_colors[clones]))
})

test_that("an object without a palette still gives its clones the colours of the default palette", {
    withr::local_pdf(tempfile(fileext = ".pdf"))
    obj <- origin_module_object(with_cnv = TRUE)
    obj$dna_clone_colors <- NULL
    clones <- levels(obj$dna.clones)
    bar <- cnv_bar_colors(obj)
    expect_identical(unname(bar[clones]), unname(rgb_only(generate_clone_palette(clones)[clones])))
    expect_no_error(ComplexHeatmap::draw(plot_cnv_heatmap(obj, obj$ploidy.mtx)))
})
