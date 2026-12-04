# The multi-omics figures of genotypes show where each genotype comes from.
# Known answers: see the table in helper-origin-figures.R.

v1 <- origin_variant_ids()[1]
v2 <- origin_variant_ids()[2]

test_that("a variant's genotypes come with their origin, and the native ones without", {
    obj <- compass_origin_object()
    with_origin <- extract_variant_genotypes(obj$mae, v1, use_compass = TRUE, with_origin = TRUE)
    expect_identical(colnames(with_origin), c("Barcode", "Variant_Genotype", "Origin"))
    expect_identical(with_origin$Barcode, paste0("c", 1:8))
    expect_identical(with_origin$Variant_Genotype, c("WT", "WT", "WT", "HET", "HET", "HET", "HET", "HET"))
    expect_identical(
        with_origin$Origin,
        c("native", "imputed", "native", "native", "imputed", "imputed", "native", "imputed")
    )

    # Without the origin the table is the one of before; the native genotypes have none
    expect_identical(
        colnames(extract_variant_genotypes(obj$mae, v1, use_compass = TRUE)),
        c("Barcode", "Variant_Genotype")
    )
    native <- extract_variant_genotypes(obj$mae, v1, use_compass = FALSE, with_origin = TRUE)
    expect_identical(native$Variant_Genotype, c("WT", "Missing/ADO", "WT", "HET", "HET", "WT", "HET", "Missing/ADO"))
    expect_true(all(is.na(native$Origin)))
})

test_that("asking for COMPASS genotypes without COMPASS results gives the native ones, with a warning", {
    obj <- compass_origin_object()
    S4Vectors::metadata(obj$mae)$compass <- NULL # the assay outlives the metadata
    expect_warning(
        shown <- extract_variant_genotypes(obj$mae, v1, use_compass = TRUE, with_origin = TRUE),
        "native genotypes are shown"
    )
    expect_identical(shown$Variant_Genotype, c("WT", "Missing/ADO", "WT", "HET", "HET", "WT", "HET", "Missing/ADO"))
    expect_true(all(is.na(shown$Origin)))
    # `use_compass` that is not TRUE (NULL while the interface is rebuilt) asks for the native calls
    expect_no_warning(extract_variant_genotypes(obj$mae, v1, use_compass = NULL))
})

test_that("the distribution of genotypes is split by origin, and the pieces add up to the old percentage", {
    obj <- compass_origin_object()
    clusters <- stats::setNames(rep(c("0", "1"), each = 4), paste0("c", 1:8))
    plain <- compute_population_genotype_distribution(
        obj$mae, c(v1, v2), names(clusters), TRUE, seurat_cluster = clusters
    )
    split <- compute_population_genotype_distribution(
        obj$mae, c(v1, v2), names(clusters), TRUE, seurat_cluster = clusters, with_origin = TRUE
    )
    expect_false("Origin" %in% colnames(plain))
    expect_identical(levels(split$Origin), c("native", "imputed", "not inferred"))

    piece <- function(variant, cluster, genotype, origin) {
        split$Count[split$Variant_ID == variant & split$Cluster == cluster &
            split$Variant_Genotype == genotype & split$Origin == origin]
    }
    # v1, cluster 0 (c1-c4): WT native c1 and c3, WT imputed c2, HET native c4
    expect_identical(piece(v1, "0", "WT", "native"), 2L)
    expect_identical(piece(v1, "0", "WT", "imputed"), 1L)
    expect_identical(piece(v1, "0", "HET", "native"), 1L)
    # v1, cluster 1 (c5-c8): HET imputed c5, c6 (a native call that the tree changes) and c8, native c7
    expect_identical(piece(v1, "1", "HET", "imputed"), 3L)
    expect_identical(piece(v1, "1", "HET", "native"), 1L)
    # v2, cluster 0: WT native c1 and c4, imputed c2 and c3 (a native call that the tree changes)
    expect_identical(piece(v2, "0", "WT", "native"), 2L)
    expect_identical(piece(v2, "0", "WT", "imputed"), 2L)

    # The percentage is still the one of the variant and cluster: 100 over the pieces,
    # and each genotype keeps the percentage that it had without the split
    expect_equal(tapply(split$Percentage, list(split$Variant_ID, split$Cluster), sum), tapply(plain$Percentage, list(plain$Variant_ID, plain$Cluster), sum))
    by_genotype <- stats::aggregate(Percentage ~ Variant_ID + Cluster + Variant_Genotype, split, sum)
    merged <- merge(by_genotype, plain, by = c("Variant_ID", "Cluster", "Variant_Genotype"))
    expect_equal(merged$Percentage.x, merged$Percentage.y)
    expect_equal(sum(split$Percentage[split$Variant_ID == v1 & split$Cluster == "0"]), 100)

    # Native genotypes have no origin to split by; without cells, nothing
    native <- compute_population_genotype_distribution(
        obj$mae, v1, names(clusters), FALSE, seurat_cluster = clusters, with_origin = TRUE
    )
    expect_false("Origin" %in% colnames(native))
    expect_identical(nrow(compute_population_genotype_distribution(obj$mae, v1, "nobody", TRUE)), 0L)
})

test_that("the variants are named by gene and cDNA change, with the id when two would be the same", {
    stats <- data.frame(Variant_ID = origin_variant_ids()[1:4], Count = 1)
    selected <- origin_variants_filtered()
    expect_identical(
        label_variants(stats, selected)$Variant,
        c("KIT - c.1A>G", "NRAS - c.2C>T", "TP53 - c.3G>A", "WT1 - c.4T>C")
    )
    selected$gene[2] <- "KIT"
    selected$cdna[2] <- "c.1A>G"
    twins <- label_variants(stats, selected)$Variant
    expect_identical(twins[1:2], paste0("KIT - c.1A>G [", origin_variant_ids()[1:2], "]"))
    expect_identical(twins[3], "TP53 - c.3G>A")
    # A variant without a cDNA change is "Unknown"
    selected$cdna[3] <- ""
    expect_identical(label_variants(stats, selected)$Variant[3], "TP53 - Unknown")
})

test_that("the key of a bar is read back as genotype and origin", {
    bars <- data.frame(Key = genotype_origin_key(c("HET", "WT", "Missing/ADO"), c("imputed", "native", "native")))
    read <- genotype_from_key(bars)
    expect_identical(as.character(read$Variant_Genotype), c("HET", "WT", "Missing/ADO"))
    expect_identical(read$Origin, c("imputed", "native", NA))
    plain <- genotype_from_key(data.frame(Key = genotype_origin_key(c("HOM", "WT"))))
    expect_identical(as.character(plain$Variant_Genotype), c("HOM", "WT"))
    expect_true(all(is.na(plain$Origin)))
})

test_that("the UMAP data has the genotype and the origin of each cell", {
    obj <- origin_figure_object()
    data <- genotype_umap_data(obj, v1, use_compass = TRUE, show_origin = TRUE)
    expect_identical(data$Barcode, paste0("c", 1:8))
    expect_identical(levels(data$Variant_Genotype), c("WT", "HET", "HOM", "Missing/ADO"))
    expect_identical(as.character(data$Variant_Genotype), c("WT", "WT", "WT", "HET", "HET", "HET", "HET", "HET"))
    expect_identical(levels(data$Origin), c("native", "imputed", "not inferred"))
    expect_identical(
        as.character(data$Origin),
        c("native", "imputed", "native", "native", "imputed", "imputed", "native", "imputed")
    )
    expect_equal(data$umap_1, 1:8)

    expect_false("Origin" %in% colnames(genotype_umap_data(obj, v1, TRUE, show_origin = FALSE)))
    expect_false("Origin" %in% colnames(genotype_umap_data(obj, v1, FALSE, show_origin = TRUE)))
    # A cell that is not in the genotype data is missing, without an origin
    seurat <- obj$seurat_object
    expect_error(genotype_umap_data(compass_origin_object(), v1), "UMAP not computed")
})

test_that("the UMAP of a genotype draws the origin as the shape and says where the genotypes come from", {
    withr::local_pdf(tempfile(fileext = ".pdf")) # drawing a ggplot must not leave an Rplots.pdf behind
    obj <- origin_figure_object()
    p <- generate_multi_umap_dna_genotype(obj, v1)
    expect_s3_class(p, "ggplot")
    built <- ggplot2::ggplot_build(p)
    layer <- built$data[[1]]
    # filled circle (native), open circle (imputed)
    expect_identical(layer$shape, c(16, 1, 16, 16, 1, 1, 16, 1))
    expect_identical(p$labels$caption, genotype_source_caption(obj, TRUE, paste0("c", 1:8), v1))
    expect_match(p$labels$caption, "native 50%, imputed 50% of 8 calls; 1 variant)", fixed = TRUE)
    # The colour is the genotype, from the shared palette
    expect_identical(unique(layer$colour[layer$shape == 16 & layer$x %in% 1]), unname(genotype_base_palette()["WT"]))
    expect_no_error(suppressWarnings(ggplot2::ggplotGrob(p)))

    # Without the origin: the genotypes alone, no caption, a single shape
    plain <- generate_multi_umap_dna_genotype(obj, v1, show_origin = FALSE)
    expect_null(plain$labels$caption)
    expect_identical(unique(ggplot2::ggplot_build(plain)$data[[1]]$shape), 19)
    # Native calls: the caption says so, there is no origin to show
    native <- generate_multi_umap_dna_genotype(obj, v1, use_compass = FALSE)
    expect_identical(native$labels$caption, "Genotypes: native calls (no imputation)")
    expect_identical(unique(ggplot2::ggplot_build(native)$data[[1]]$shape), 19)
})

# The barplot by cluster has one panel per cluster: the traces of a panel use its x axis ("x" for the first
# cluster, "x2" for the second, ...) and are named by their key; one legend entry per key.
panel_of <- function(trace) if (is.null(trace$xaxis)) "x" else trace$xaxis
bar_value <- function(traces, name, axis, variant) {
    hit <- Filter(function(trace) identical(trace$name, name) && identical(panel_of(trace), axis), traces)
    if (length(hit) == 0L) return(0)
    stats::setNames(hit[[1]]$y, as.character(hit[[1]]$x))[[variant]]
}
legend_entries <- function(traces) {
    shown <- vapply(traces, function(trace) isTRUE(trace$showlegend), logical(1))
    vapply(traces[shown], function(trace) trace$name, character(1))
}
panel_titles <- function(built) vapply(built$x$layout$annotations, function(a) a$text, character(1))

test_that("the barplot by cluster stacks the origins of each genotype and keeps the percentages", {
    obj <- origin_figure_object()
    p <- generate_multi_barplot_variant_genotype(obj, c(v1, v2))
    built <- plotly::plotly_build(p)
    traces <- built$x$data
    # One legend entry per key that occurs, genotype by genotype, native then imputed; each key toggles every panel
    expect_identical(legend_entries(traces), c("WT | native", "WT | imputed", "HET | native", "HET | imputed"))
    expect_true(all(vapply(traces, function(trace) identical(trace$legendgroup, trace$name), logical(1))))
    expect_identical(built$x$layout$barmode, "stack")
    # One panel per cluster, in their order, the cluster as the title; the variants in the same order in each
    expect_identical(panel_titles(built), c("<b>Cluster 0</b>", "<b>Cluster 1</b>"))
    expect_setequal(unique(vapply(traces, panel_of, character(1))), c("x", "x2"))
    kit <- "KIT - c.1A>G"
    nras <- "NRAS - c.2C>T"
    for (axis in c("xaxis", "xaxis2")) {
        expect_identical(built$x$layout[[axis]]$categoryarray, c(kit, nras))
        expect_identical(built$x$layout[[axis]]$categoryorder, "array")
    }
    expect_match(built$x$layout$title$text, "Genotypes: COMPASS (native 56%, imputed 44% of 16 calls; 2 variants)", fixed = TRUE)
    expect_match(built$x$layout$legend$title$text, "Genotype | origin", fixed = TRUE)

    # Fills: the palette of the keys
    palette <- genotype_origin_palette()
    names_drawn <- vapply(traces, function(trace) trace$name, character(1))
    colours <- vapply(traces, function(trace) trace$marker$color, character(1))
    expect_identical(unname(colours), unname(palette[names_drawn]))

    # Values: v1 in cluster 0 is WT 50 % native and 25 % imputed, HET 25 % native
    expect_equal(bar_value(traces, "WT | native", "x", kit), 50)
    expect_equal(bar_value(traces, "WT | imputed", "x", kit), 25)
    expect_equal(bar_value(traces, "HET | native", "x", kit), 25)
    expect_equal(bar_value(traces, "HET | imputed", "x2", kit), 75) # c5, c6 and c8
    expect_equal(bar_value(traces, "HET | native", "x2", kit), 25) # c7
    # Every bar adds up to 100 %
    totals <- tapply(
        unlist(lapply(traces, function(trace) trace$y)),
        unlist(lapply(traces, function(trace) paste(panel_of(trace), as.character(trace$x)))),
        sum
    )
    expect_length(totals, 4L)
    expect_equal(as.numeric(totals), rep(100, length(totals)))
})

test_that("the barplot by cluster without the origin is the plot of the genotypes alone", {
    obj <- origin_figure_object()
    plain <- plotly::plotly_build(generate_multi_barplot_variant_genotype(obj, c(v1, v2), show_origin = FALSE))
    traces <- plain$x$data
    expect_identical(legend_entries(traces), c("WT", "HET"))
    expect_null(plain$x$layout$title$text)
    expect_match(plain$x$layout$legend$title$text, "Genotype", fixed = TRUE)
    expect_false(grepl("origin", plain$x$layout$legend$title$text))
    # The same percentages as the pieces added up: v1 cluster 0 is 75 % WT and 25 % HET
    kit <- "KIT - c.1A>G"
    expect_equal(bar_value(traces, "WT", "x", kit), 75)
    expect_equal(bar_value(traces, "HET", "x", kit), 25)

    # Native calls: genotypes alone, the missing ones are shown
    native <- plotly::plotly_build(generate_multi_barplot_variant_genotype(obj, v1, use_compass = FALSE))
    expect_setequal(legend_entries(native$x$data), c("WT", "HET", "Missing/ADO"))
    expect_match(native$x$layout$title$text, "native calls (no imputation)", fixed = TRUE)
})

test_that("the barplot can be restricted to some clusters or cells", {
    obj <- origin_figure_object()
    one <- plotly::plotly_build(generate_multi_barplot_variant_genotype(obj, v1, cluster_subset = "1"))
    x <- unique(unlist(lapply(one$x$data, function(trace) as.character(trace$x))))
    expect_identical(x, "KIT - c.1A>G")
    expect_identical(panel_titles(one), "<b>Cluster 1</b>")
    cells <- plotly::plotly_build(generate_multi_barplot_variant_genotype(obj, v1, cells = c("c1", "c2")))
    expect_match(cells$x$layout$title$text, "of 2 calls", fixed = TRUE)
    expect_error(generate_multi_barplot_variant_genotype(obj, v1, cells = "nobody"), "None of the cells")
    expect_error(generate_multi_barplot_variant_genotype(compass_origin_object(), v1), "Clusters not computed")
})

test_that("the barplot by gate has one column per genotype, stacked by origin", {
    withr::local_pdf(tempfile(fileext = ".pdf"))
    obj <- origin_figure_object()
    p <- generate_multi_barplot_gating_genotype(obj, v1, target_gate = "G2")
    expect_s3_class(p, "ggplot")
    layer <- ggplot2::ggplot_build(p)$data[[1]]
    # G2 = c5-c8 on v1: HET imputed c5, c6 and c8 (75 %), native c7 (25 %)
    heights <- stats::setNames(layer$ymax - layer$ymin, layer$fill)
    palette <- genotype_origin_palette()
    expect_equal(heights[[palette[["HET | imputed"]]]], 75)
    expect_equal(heights[[palette[["HET | native"]]]], 25)
    # Only the pieces that exist are drawn (no zero-height bar carries an outline); the pieces
    # of the HET column share one position and are stacked: 100 % in all
    expect_true(all(layer$ymax - layer$ymin > 0))
    expect_length(unique(layer$x), 1L)
    expect_equal(max(layer$ymax), 100)
    # No outline: the pieces differ by their fill only
    expect_true(all(is.na(layer$colour)))
    expect_match(p$labels$caption, "Genotypes: COMPASS", fixed = TRUE)
    expect_no_error(suppressWarnings(ggplot2::ggplotGrob(p)))

    # Without the origin: one bar per genotype, as before the origin was shown
    plain <- generate_multi_barplot_gating_genotype(obj, c(v1, v2), target_gate = "All", show_origin = FALSE)
    plain_layer <- ggplot2::ggplot_build(plain)$data[[1]]
    expect_null(plain$labels$caption)
    # v1, all eight cells: WT 3 of 8 (c1, c2, c3), HET 5 of 8
    kit <- plain_layer[plain_layer$x < 1.5 & plain_layer$ymax > 0, ]
    expect_equal(sort(kit$ymax - kit$ymin), c(37.5, 62.5))
    expect_length(unique(kit$x), 2L) # one position per genotype: the columns are side by side
    expect_true(all(abs(kit$x - 1) < 0.5))
    expect_error(generate_multi_barplot_gating_genotype(obj, v1, target_gate = "G9"), "not found")
})
