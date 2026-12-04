#' Extract variant genotypes from MultiAssayExperiment or SummarizedExperiment
#' @param mae_data MultiAssayExperiment or SummarizedExperiment object
#' @param variant_id Character string of the targeted variant
#' @param use_compass Logical to select imputed vs raw assay. Without COMPASS
#'   results the native genotypes are given, with a warning.
#' @param with_origin Logical. Add the column `Origin` ("native" or "imputed";
#'   see `summarise_genotype_origin()`) for the COMPASS genotypes; `NA` for the
#'   native ones.
#' @return data.frame with Barcode and Variant_Genotype columns (and Origin)
extract_variant_genotypes <- function(
    mae_data,
    variant_id,
    use_compass,
    with_origin = FALSE
) {
    use_compass <- isTRUE(use_compass)
    if (use_compass && !has_compass(mae_data)) {
        warning(
            "COMPASS has not been run (or its results were removed): the native genotypes are shown.",
            call. = FALSE
        )
        use_compass <- FALSE
    }
    if (use_compass) {
        imputed_mtx <- SummarizedExperiment::assay(
            mae_data[["dna_variants"]],
            "compass_imputed"
        )

        if (
            !is.null(imputed_mtx) && all(variant_id %in% rownames(imputed_mtx))
        ) {
            variant_vector <- imputed_mtx[variant_id, ]
        } else {
            variant_vector <- SummarizedExperiment::assay(
                mae_data[["dna_variants"]],
                "gt"
            )[variant_id, ]
        }
    } else {
        # Standard extraction (Raw) from the DNA SummarizedExperiment
        variant_vector <- SummarizedExperiment::assay(
            mae_data[["dna_variants"]],
            "gt"
        )[variant_id, ]
    }

    extracted_df <- variant_vector |>
        as.data.frame() |>
        rownames_to_column("cell_barcode")
    colnames(extracted_df) <- c("cell_barcode", "variant_vector")

    extracted_df <- extracted_df %>%
        dplyr::mutate(
            variant_vector = dplyr::recode(
                variant_vector,
                "0" = "WT",
                "1" = "HET",
                "2" = "HOM",
                "3" = "Missing/ADO"
            )
        )
    colnames(extracted_df)[
        colnames(extracted_df) == "variant_vector"
    ] <- "Variant_Genotype"
    colnames(extracted_df)[
        colnames(extracted_df) == "cell_barcode"
    ] <- "Barcode"

    if (isTRUE(with_origin)) {
        extracted_df$Origin <- NA_character_
        if (use_compass) {
            origin <- get_genotype_origin(
                mae_data,
                variants = variant_id[[1L]],
                cells = extracted_df$Barcode
            )
            codes <- origin[1L, extracted_df$Barcode]
            extracted_df$Origin <- names(genotype_origin_levels)[
                match(codes, genotype_origin_levels)
            ]
        }
    }

    return(extracted_df)
}

#' Compute genotype distribution for a specific cell population
#' @param mae_data MultiAssayExperiment object
#' @param variant_ids Character vector of targeted variants
#' @param cell_barcodes Character vector of barcodes in the population
#' @param use_compass Logical to use imputed data (the native calls when COMPASS
#'   has not been run)
#' @param seurat_cluster Named vector of the cluster (or gate) of each cell, or `NULL`
#' @param with_origin Logical. Split each genotype by its origin ("native",
#'   "imputed"; COMPASS genotypes only). The percentages stay
#'   relative to the total of the variant (and cluster): the origins of a genotype
#'   add up to its percentage without the split.
#' @return A table of counts and percentages per variant, genotype, cluster
#'   (if given) and origin (if asked and available)
#' @noRd
compute_population_genotype_distribution <- function(
    mae_data,
    variant_ids,
    cell_barcodes,
    use_compass,
    seurat_cluster = NULL,
    with_origin = FALSE
) {
    use_compass <- isTRUE(use_compass) && has_compass(mae_data)
    with_origin <- isTRUE(with_origin) && use_compass
    if (use_compass) {
        mtx_source <- SummarizedExperiment::assay(
            mae_data[["dna_variants"]],
            "compass_imputed"
        )
    } else {
        mtx_source <- SummarizedExperiment::assay(
            mae_data[["dna_variants"]],
            "gt"
        )
    }

    # 2. Filtering and Extraction (Keep only gate cells)
    common_cells <- intersect(cell_barcodes, colnames(mtx_source))
    if (length(common_cells) == 0) {
        return(data.frame())
    }

    sub_mtx <- mtx_source[variant_ids, common_cells, drop = FALSE]

    dist_df <- as.data.frame(as.matrix(sub_mtx)) |>
        tibble::rownames_to_column("Variant_ID") |>
        tidyr::pivot_longer(
            -Variant_ID,
            names_to = "Barcode",
            values_to = "Code"
        ) |>
        dplyr::mutate(
            Variant_Genotype = dplyr::recode(
                as.character(Code),
                "0" = "WT",
                "1" = "HET",
                "2" = "HOM",
                "3" = "Missing/ADO"
            )
        )

    group_columns <- "Variant_ID"
    if (!is.null(seurat_cluster)) {
        dist_df <- dist_df |>
            dplyr::mutate(
                Cluster = seurat_cluster[Barcode]
            )
        group_columns <- c(group_columns, "Cluster")
    }
    if (with_origin) {
        origin_long <- as.data.frame(
            get_genotype_origin(mae_data, variants = variant_ids, cells = common_cells)
        ) |>
            tibble::rownames_to_column("Variant_ID") |>
            tidyr::pivot_longer(
                -Variant_ID,
                names_to = "Barcode",
                values_to = "Origin_Code"
            )
        dist_df <- dplyr::left_join(dist_df, origin_long, by = c("Variant_ID", "Barcode"))
        dist_df$Origin <- names(genotype_origin_levels)[
            match(dist_df$Origin_Code, genotype_origin_levels)
        ]
    }

    final_stats <- dist_df |>
        dplyr::group_by(dplyr::across(dplyr::all_of(c(
            group_columns,
            "Variant_Genotype",
            if (with_origin) "Origin"
        )))) |>
        dplyr::summarise(Count = dplyr::n(), .groups = "drop") |>
        dplyr::group_by(dplyr::across(dplyr::all_of(group_columns)))

    final_stats <- final_stats |>
        dplyr::mutate(
            Total_In_Variant = sum(Count),
            Percentage = (Count / Total_In_Variant) * 100
        ) |>
        dplyr::ungroup()

    final_stats$Variant_Genotype <- factor(
        final_stats$Variant_Genotype,
        levels = genotype_levels
    )
    if (with_origin) {
        final_stats$Origin <- factor(
            final_stats$Origin,
            levels = c(genotype_origin_labels, "not inferred")
        )
    }

    return(final_stats)
}

#' Generate Multiomics UMAP with DNA Clones
#'
#' After COMPASS the clones come from the genotypes that it inferred. With
#' `show_origin` each clone is labelled with its size and the share of the
#' genotype calls of its cells that are native, and the caption says where the
#' clones come from.
#'
#' @param obj A `ScIGMA_object` with a UMAP and DNA clones.
#' @param use_compass Logical. Show the COMPASS clones (the clones built from the
#'   native calls when COMPASS has not been run).
#' @param show_origin Logical. Give the native share of each clone and the source
#'   of the clones. `FALSE` draws the clones alone.
#' @param min_native_pct Numeric, 0 to 100. Smallest share of native genotype
#'   calls (boundary included) that a cell needs to keep its COMPASS clone; 0
#'   keeps every cell. It does not apply to the clones built from the native
#'   calls (`use_compass = FALSE`), which are native by construction.
#' @param below_threshold `"grey"` draws the cells below `min_native_pct` in
#'   grey, with their number in the legend; `"remove"` leaves them out. The sizes
#'   and the native shares of the clones are those of the cells that stay.
#' @return A ggplot.
#' @examples
#' obj <- example_scigma_object()
#' generate_multi_umap_dna_clones(obj)
#' generate_multi_umap_dna_clones(obj, min_native_pct = 50, below_threshold = "remove")
#' @export
generate_multi_umap_dna_clones <- function(
    obj,
    use_compass = TRUE,
    show_origin = TRUE,
    min_native_pct = 0,
    below_threshold = c("grey", "remove")
) {
    below_threshold <- match.arg(below_threshold)
    if (
        is.null(obj$seurat_object) || is.null(obj$seurat_object@reductions$umap)
    ) {
        stop("UMAP not computed.")
    }
    clones <- select_dna_clones(obj, use_compass)
    if (is.null(clones)) {
        stop("DNA clones not assigned.")
    }
    restriction <- restrict_clones_by_native_support(
        obj, clones, use_compass, min_native_pct, below_threshold
    )
    if (!is.null(native_support_message(restriction))) {
        stop(native_support_message(restriction))
    }
    labels <- clone_support_labels(obj, restriction$kept, use_compass, show_origin)

    umap_df <- as.data.frame(obj$seurat_object@reductions$umap@cell.embeddings)
    umap_df$barcode <- rownames(umap_df)
    if (restriction$active && identical(below_threshold, "remove")) {
        umap_df <- umap_df[!umap_df$barcode %in% restriction$below, , drop = FALSE]
    }

    umap_df$dna_clones <- as.character(restriction$clones[umap_df$barcode])
    umap_df$dna_clones[is.na(umap_df$dna_clones)] <- "Missing"
    greyed <- umap_df$dna_clones == below_native_level
    umap_df$dna_clones <- ifelse(
        umap_df$dna_clones %in% names(labels),
        labels[umap_df$dna_clones],
        umap_df$dna_clones
    )
    grey_label <- if (restriction$active) native_threshold_label(restriction) else below_native_level
    umap_df$dna_clones[greyed] <- grey_label

    p <- ggplot2::ggplot(
        umap_df,
        ggplot2::aes(x = umap_1, y = umap_2, color = dna_clones)
    ) +
        ggplot2::geom_point(size = umap_point_size(1.5), alpha = 0.8) +
        ggplot2::xlab("UMAP 1") +
        ggplot2::ylab("UMAP 2") +
        ggprism::theme_prism(base_size = 14, base_fontface = "bold")

    values <- clone_colour_values(
        obj$dna_clone_colors,
        labels,
        unique(umap_df$dna_clones),
        if (any(greyed)) grey_label
    )
    if (!is.null(values)) {
        p <- p + ggplot2::scale_color_manual(values = values)
    }
    caption <- clone_figure_caption(obj, use_compass, NULL, show_origin, restriction)
    if (!is.null(caption)) {
        p <- p +
            ggplot2::labs(caption = caption) +
            figure_caption_theme()
    }
    return(p)
}

#' Data of the UMAP of the genotypes of a variant
#'
#' @param obj A `ScIGMA_object` (R6) with a UMAP.
#' @param variant_id The targeted variant (the row name of the DNA assays).
#' @param use_compass Show the COMPASS genotypes (the native calls without COMPASS).
#' @param show_origin Add the `Origin` of each COMPASS genotype.
#' @return A data frame with the UMAP coordinates, `Barcode`, `Variant_Genotype`
#'   (a factor) and, with the origin, `Origin` (a factor).
#' @noRd
genotype_umap_data <- function(obj, variant_id, use_compass = TRUE, show_origin = TRUE) {
    if (
        is.null(obj$seurat_object) || is.null(obj$seurat_object@reductions$umap)
    ) {
        stop("UMAP not computed.")
    }

    umap_df <- as.data.frame(obj$seurat_object@reductions$umap@cell.embeddings)
    umap_df$Barcode <- rownames(umap_df)

    with_origin <- isTRUE(show_origin) && isTRUE(use_compass) && has_compass(obj)
    geno_df <- extract_variant_genotypes(
        obj$mae,
        variant_id,
        use_compass,
        with_origin = with_origin
    )
    plot_df <- merge(umap_df, geno_df, by = "Barcode", all.x = TRUE)
    plot_df$Variant_Genotype[is.na(plot_df$Variant_Genotype)] <- "Missing/ADO"
    plot_df$Variant_Genotype <- factor(
        plot_df$Variant_Genotype,
        levels = genotype_levels
    )
    if (with_origin) {
        plot_df$Origin <- factor(
            plot_df$Origin,
            levels = c(genotype_origin_labels, "not inferred")
        )
    }
    plot_df
}

#' Generate Multiomics UMAP with DNA Genotype
#'
#' The colour is the genotype. With `show_origin`, the shape says where it comes
#' from (a filled circle for a native call, an open circle for a genotype that
#' COMPASS imputed), and the caption gives the share of each origin.
#'
#' @param obj A `ScIGMA_object` with a UMAP.
#' @param variant_id The targeted variant (row name of the DNA assays).
#' @param use_compass Logical. Show the genotypes that COMPASS inferred (the
#'   native calls when COMPASS has not been run, with a warning).
#' @param show_origin Logical. Show the origin of the genotypes (native, imputed)
#'   and the source of the genotypes in the caption. `FALSE` draws
#'   the genotypes alone, as figures did before the origin was shown.
#' @return A ggplot.
#' @examples
#' obj <- example_scigma_object()
#' generate_multi_umap_dna_genotype(obj, rownames(obj$variants.filtered)[1])
#' generate_multi_umap_dna_genotype(obj, "chr17:7577581:A/G", show_origin = FALSE)
#' @export
generate_multi_umap_dna_genotype <- function(
    obj,
    variant_id,
    use_compass = TRUE,
    show_origin = TRUE
) {
    plot_df <- genotype_umap_data(obj, variant_id, use_compass, show_origin)
    with_origin <- "Origin" %in% colnames(plot_df)

    p <- ggplot2::ggplot(
        plot_df,
        ggplot2::aes(x = umap_1, y = umap_2, color = Variant_Genotype)
    ) +
        ggplot2::xlab("UMAP 1") +
        ggplot2::ylab("UMAP 2") +
        ggprism::theme_prism(base_size = 14, base_fontface = "bold") +
        ggplot2::scale_color_manual(values = genotype_base_palette())
    if (with_origin) {
        p <- p +
            ggplot2::geom_point(ggplot2::aes(shape = Origin), size = umap_point_size(1.5), alpha = 0.8) +
            ggplot2::scale_shape_manual(
                values = c(native = 16, imputed = 1, "not inferred" = 4),
                breaks = genotype_origin_labels
            )
    } else {
        p <- p + ggplot2::geom_point(size = umap_point_size(1.5), alpha = 0.8)
    }
    if (isTRUE(show_origin)) {
        p <- p +
            ggplot2::labs(
                caption = genotype_source_caption(
                    obj,
                    use_compass = use_compass,
                    cells = plot_df$Barcode,
                    variants = variant_id
                )
            ) +
            figure_caption_theme()
    }
    return(p)
}

#' Clone of each cell, with "Missing" for the cells that have none
#'
#' Assigning "Missing" into a factor does not work (R generates `NA` and a
#' warning when "Missing" is not a level, even when there is no `NA` to
#' replace), so the labels are built as characters and turned back into a
#' factor that keeps the order of the clones and puts "Missing" last.
#'
#' @param clones Named factor (or character vector) of clones, by barcode.
#' @param cells Character vector of barcodes.
#' @return A factor with one value per cell. "Missing" is the last level.
#' @noRd
clone_labels_with_missing <- function(clones, cells) {
    labels <- as.character(clones[cells])
    labels[is.na(labels)] <- "Missing"
    clone_levels <- if (is.factor(clones)) {
        levels(clones)
    } else {
        sort(unique(as.character(clones)))
    }
    factor(labels, levels = c(setdiff(clone_levels, "Missing"), "Missing"))
}

#' Generate Multiomics Barplot of DNA Clones vs Unsupervised Clusters
#'
#' @param obj A `ScIGMA_object` with protein clusters and DNA clones.
#' @param use_compass Logical. Show the COMPASS clones (the clones built from the
#'   native calls when COMPASS has not been run).
#' @param show_origin Logical. Give the native share of each clone and the source
#'   of the clones in the caption. `FALSE` draws the clones alone.
#' @param min_native_pct Numeric, 0 to 100. Cells whose share of native genotype
#'   calls is below it are left out of the bars (and said in the caption); 0
#'   keeps every cell. It does not apply to the native clones
#'   (`use_compass = FALSE`).
#' @return A ggplot.
#' @examples
#' obj <- example_scigma_object()
#' generate_multi_barplot_clones_per_cluster(obj)
#' # Leave out the cells whose genotypes are mostly imputed by COMPASS
#' generate_multi_barplot_clones_per_cluster(obj, min_native_pct = 50)
#' @export
generate_multi_barplot_clones_per_cluster <- function(
    obj,
    use_compass = TRUE,
    show_origin = TRUE,
    min_native_pct = 0
) {
    if (
        is.null(obj$seurat_object) ||
            !"seurat_clusters" %in% colnames(obj$seurat_object@meta.data)
    ) {
        stop("Clusters not computed.")
    }
    dna_clones <- select_dna_clones(obj, use_compass)
    if (is.null(dna_clones)) {
        stop("DNA clones not assigned.")
    }
    restriction <- restrict_clones_by_native_support(
        obj, dna_clones, use_compass, min_native_pct, "remove"
    )
    if (!is.null(native_support_message(restriction))) {
        stop(native_support_message(restriction))
    }
    labels <- c(
        clone_support_labels(obj, restriction$kept, use_compass, show_origin),
        Missing = "Missing"
    )

    clusters <- obj$seurat_object@meta.data$seurat_clusters
    names(clusters) <- rownames(obj$seurat_object@meta.data)
    clusters <- clusters[!names(clusters) %in% restriction$below]
    clones <- relabel_clones(
        clone_labels_with_missing(restriction$kept, names(clusters)),
        labels
    )

    plot_df <- data.frame(Cluster = clusters, Clone = clones) |>
        dplyr::group_by(Cluster, Clone) |>
        dplyr::summarise(Count = dplyr::n(), .groups = "drop") |>
        dplyr::group_by(Cluster) |>
        dplyr::mutate(Percentage = Count / sum(Count) * 100) |>
        dplyr::ungroup()

    p <- ggplot2::ggplot(
        plot_df,
        ggplot2::aes(x = Cluster, y = Percentage, fill = Clone)
    ) +
        # ggplot2::geom_bar(position = "fill") +
        ggplot2::geom_bar(stat = "identity", position = "dodge") +
        ggplot2::ylab("Percentage (%)") +
        ggprism::theme_prism(base_size = 14, base_fontface = "bold")

    if (!is.null(obj$dna_clone_colors)) {
        p <- p +
            ggplot2::scale_fill_manual(
                values = c(relabel_clone_colors(obj$dna_clone_colors, labels), "Missing" = "#e0e0e0")
            )
    }
    caption <- clone_figure_caption(obj, use_compass, names(clusters), show_origin, restriction)
    if (!is.null(caption)) {
        p <- p +
            ggplot2::labs(caption = caption) +
            figure_caption_theme()
    }
    return(p)
}

#' Names of the variants for the axes of the barplots
#'
#' The gene and the cDNA change; the id is added in brackets when two variants
#' would get the same name.
#'
#' @param stats_df A table with a `Variant_ID` column.
#' @param selected The selected variants (`variants.filtered`: row names are the
#'   variant ids, columns `gene` and `cdna`).
#' @return `stats_df` with the columns of `selected` and `Variant`.
#' @noRd
label_variants <- function(stats_df, selected) {
    selected_tmp <- selected |>
        dplyr::select(-dplyr::any_of("variant_id")) |>
        tibble::rownames_to_column("Variant_ID")

    joined <- dplyr::left_join(stats_df, selected_tmp, by = "Variant_ID")

    id_mapping <- joined |>
        dplyr::select(Variant_ID, gene, cdna) |>
        dplyr::distinct() |>
        dplyr::mutate(
            cdna_clean = ifelse(is.na(cdna) | cdna == "", "Unknown", cdna),
            Variant_Base = paste(gene, cdna_clean, sep = " - ")
        ) |>
        dplyr::group_by(Variant_Base) |>
        dplyr::mutate(n_variants = dplyr::n()) |>
        dplyr::ungroup() |>
        dplyr::mutate(
            Variant = ifelse(
                n_variants > 1,
                paste0(Variant_Base, " [", Variant_ID, "]"),
                Variant_Base
            )
        )

    dplyr::left_join(
        joined,
        id_mapping |> dplyr::select(Variant_ID, Variant),
        by = "Variant_ID"
    )
}

#' Data of the barplots of the genotypes of the variants
#'
#' @param obj A `ScIGMA_object` (R6).
#' @param variant_ids Ids of the variants (row names of the DNA assays).
#' @param cells Barcodes of the cells that are counted.
#' @param cluster Named vector of the cluster (or gate) of each cell, or `NULL`.
#' @param use_compass Count the COMPASS genotypes (the native calls without COMPASS).
#' @param show_origin Split each genotype by its origin.
#' @return A data frame (the columns of `compute_population_genotype_distribution()`,
#'   the label `Variant` of each variant and the legend key `Key`), empty when
#'   none of the cells is in the data.
#' @noRd
genotype_bar_data <- function(
    obj,
    variant_ids,
    cells,
    cluster = NULL,
    use_compass = TRUE,
    show_origin = TRUE
) {
    with_origin <- isTRUE(show_origin) && isTRUE(use_compass) && has_compass(obj)
    stats_df <- compute_population_genotype_distribution(
        mae_data = obj$mae,
        variant_ids = variant_ids,
        cell_barcodes = cells,
        use_compass = use_compass,
        seurat_cluster = cluster,
        with_origin = with_origin
    ) |>
        as.data.frame()
    if (nrow(stats_df) == 0L) {
        return(stats_df)
    }
    bars <- label_variants(stats_df, obj$variants.filtered)
    bars$Key <- genotype_origin_key(
        bars$Variant_Genotype,
        if (with_origin) as.character(bars$Origin)
    )
    bars
}

#' Genotype and origin of the legend keys of a table of bars
#'
#' @param bars A table with a `Key` column (see `genotype_bar_data()`).
#' @return The table with `Variant_Genotype` and `Origin` (`NA` without origin)
#'   read from `Key`; a key that is missing has the origin `NA`.
#' @noRd
genotype_from_key <- function(bars) {
    key <- as.character(bars$Key)
    with_origin <- grepl(" | ", key, fixed = TRUE)
    bars$Variant_Genotype <- factor(sub(" | .*$", "", key), levels = genotype_levels)
    bars$Origin <- ifelse(with_origin, sub("^.* [|] ", "", key), NA_character_)
    bars
}

#' Generate Multiomics Barplot of DNA Variants vs Protein Clusters
#'
#' Stacked bars of the genotypes of the variants in each cluster, one panel per
#' cluster on a shared y axis. With `show_origin` each genotype is split by where
#' it comes from (a lighter colour for a genotype that COMPASS imputed); the sum
#' of the pieces of a genotype is its percentage without the split. The title
#' gives the share of each origin.
#'
#' @param obj A `ScIGMA_object` with protein clusters (`seurat_clusters`).
#' @param variant_ids Ids of the variants (row names of the DNA assays).
#' @param use_compass Logical. Count the genotypes that COMPASS inferred (the
#'   native calls when COMPASS has not been run, with a warning).
#' @param show_origin Logical. Split the genotypes by origin and give their source
#'   in the title. `FALSE` draws one bar per cluster and variant with the
#'   genotypes alone.
#' @param cluster_subset Clusters to show, or `NULL` for all.
#' @param cells Barcodes to count, or `NULL` for all the cells of the clusters.
#' @return A plotly figure.
#' @examples
#' obj <- example_scigma_object()
#' generate_multi_barplot_variant_genotype(obj, rownames(obj$variants.filtered))
#' @export
generate_multi_barplot_variant_genotype <- function(
    obj,
    variant_ids,
    use_compass = TRUE,
    show_origin = TRUE,
    cluster_subset = NULL,
    cells = NULL
) {
    if (
        is.null(obj$seurat_object) ||
            !"seurat_clusters" %in% colnames(obj$seurat_object@meta.data)
    ) {
        stop("Clusters not computed.")
    }

    clusters <- obj$seurat_object@meta.data$seurat_clusters
    names(clusters) <- rownames(obj$seurat_object@meta.data)
    if (!is.null(cluster_subset)) {
        clusters <- clusters[as.character(clusters) %in% as.character(cluster_subset)]
    }
    if (!is.null(cells)) {
        clusters <- clusters[names(clusters) %in% cells]
    }

    bars <- genotype_bar_data(
        obj,
        variant_ids = variant_ids,
        cells = names(clusters),
        cluster = clusters,
        use_compass = use_compass,
        show_origin = show_origin
    )
    if (nrow(bars) == 0L) {
        stop("None of the cells has a genotype in the data.")
    }

    plot_df_joined <- bars |>
        dplyr::arrange(as.numeric(Cluster), Variant) |>
        tidyr::complete(
            tidyr::nesting(Cluster, Variant),
            Key,
            fill = list(Percentage = 0, Count = 0)
        ) |>
        dplyr::arrange(as.numeric(Cluster), Variant, Key) |>
        genotype_from_key()
    cluster_order <- unique(as.character(plot_df_joined$Cluster))
    variant_order <- unique(as.character(plot_df_joined$Variant))

    hover <- function(piece) {
        paste0(
            "<b>Cluster:</b> ",
            piece$Cluster,
            "<br><b>Variant:</b> ",
            piece$Variant,
            "<br><b>Genotype:</b> ",
            piece$Variant_Genotype,
            ifelse(is.na(piece$Origin), "", paste0(" (", piece$Origin, ")")),
            "<br><b>Frequency:</b> ",
            round(piece$Percentage, 1),
            "% (n=",
            piece$Count,
            ")"
        )
    }
    # One panel per cluster, side by side on a shared y axis, the cluster as the title of its panel; in
    # each panel one trace per key, in the order of the legend, so that the pieces of a genotype are
    # stacked together
    panels <- lapply(cluster_order, function(cluster) {
        piece <- plot_df_joined[as.character(plot_df_joined$Cluster) == cluster, , drop = FALSE]
        piece$Variant <- factor(as.character(piece$Variant), levels = variant_order)
        panel <- add_genotype_bar_traces(plotly::plot_ly(height = 700), piece, x = "Variant", hover = hover)
        plotly::layout(
            panel,
            annotations = list(list(
                x = 0.5, y = 1.02, xref = "paper", yref = "paper", xanchor = "center", yanchor = "bottom",
                text = paste0("<b>Cluster ", cluster, "</b>"), showarrow = FALSE,
                font = list(size = 13, color = "black", family = "Arial")
            ))
        )
    })
    p <- plotly::subplot(panels, nrows = 1, shareY = TRUE, margin = 0.012)
    p <- plotly::layout(
        p,
        barmode = "stack",
        yaxis = c(
            list(title = "<b>Frequency (%)</b>", range = c(0, 105)),
            genotype_prism_axis_style()
        ),
        legend = list(
            title = list(
                text = if (any(!is.na(plot_df_joined$Origin))) {
                    "<b>Genotype | origin</b>"
                } else {
                    "<b>Genotype</b>"
                }
            )
        ),
        margin = list(b = 140, t = if (isTRUE(show_origin)) 100 else 60)
    )
    p <- plotly::plotly_build(p)
    # The x axis of every panel: the variants in their order, the style of the other figures
    for (k in seq_along(cluster_order)) {
        axis <- if (k == 1L) "xaxis" else paste0("xaxis", k)
        p$x$layout[[axis]] <- utils::modifyList(
            p$x$layout[[axis]],
            c(
                list(
                    title = "",
                    tickangle = -45,
                    automargin = TRUE,
                    categoryorder = "array",
                    categoryarray = variant_order
                ),
                genotype_prism_axis_style()
            )
        )
    }
    # One legend entry per key, which toggles that key in every panel
    keys <- vapply(p$x$data, function(trace) trace$name, character(1))
    for (i in seq_along(p$x$data)) {
        p$x$data[[i]]$legendgroup <- keys[i]
        p$x$data[[i]]$showlegend <- !duplicated(keys)[i]
    }
    if (isTRUE(show_origin)) {
        # The figure is built: the title goes into its layout directly
        p$x$layout$title <- genotype_figure_title(genotype_source_caption(
            obj,
            use_compass = use_compass,
            cells = names(clusters),
            variants = variant_ids
        ))
    }
    p <- plotly::config(p, displaylogo = FALSE)

    return(p)
}

#' Generate Multiomics Barplot of Gating Subpopulation Genotype vs Variants
#'
#' For each variant, one column per genotype (WT, HET, HOM, missing). With
#' `show_origin` each column is stacked by where the genotypes come from (lighter
#' for imputed by COMPASS); the pieces of a column add up to the percentage
#' without the split.
#'
#' @param obj A `ScIGMA_object` with protein gates.
#' @param variant_ids Ids of the variants (row names of the DNA assays).
#' @param use_compass Logical. Count the genotypes that COMPASS inferred (the
#'   native calls when COMPASS has not been run, with a warning).
#' @param target_gate Name of the gate, or `"All"`.
#' @param show_origin Logical. Split the genotypes by origin and give their source
#'   in the caption. `FALSE` draws one column per genotype, as before.
#' @return A ggplot.
#' @examples
#' obj <- example_scigma_object()
#' generate_multi_barplot_gating_genotype(obj, rownames(obj$variants.filtered))
#' @export
generate_multi_barplot_gating_genotype <- function(
    obj,
    variant_ids,
    use_compass = TRUE,
    target_gate = "All",
    show_origin = TRUE
) {
    if (is.null(obj$protein_gates)) {
        stop("No protein gates defined.")
    }
    if (!target_gate == "All" & !target_gate %in% names(obj$protein_gates)) {
        stop(sprintf("Gate %s not found in protein gates.", target_gate))
    }

    if (target_gate == "All") {
        gate_cells <- unique(unlist(obj$protein_gates))
    } else {
        gate_cells <- obj$protein_gates[[target_gate]]
    }
    gate_assignment <- rep(target_gate, length(gate_cells))
    names(gate_assignment) <- gate_cells

    bars <- genotype_bar_data(
        obj,
        variant_ids = variant_ids,
        cells = names(gate_assignment),
        cluster = gate_assignment,
        use_compass = use_compass,
        show_origin = show_origin
    )
    if (nrow(bars) == 0L) {
        stop("None of the cells has a genotype in the data.")
    }

    # One column per genotype, side by side; the origins of a genotype are stacked in it
    plot_df <- bars[bars$Count > 0, , drop = FALSE]
    offsets <- c("WT" = -0.3, "HET" = -0.1, "HOM" = 0.1, "Missing/ADO" = 0.3)
    variant_levels <- unique(bars$Variant)
    plot_df$x_position <- match(plot_df$Variant, variant_levels) +
        offsets[as.character(plot_df$Variant_Genotype)]
    has_origin <- "Origin" %in% colnames(plot_df)

    p <- ggplot2::ggplot(
        plot_df,
        ggplot2::aes(
            x = x_position,
            y = Percentage,
            fill = Key,
            group = interaction(Variant, Variant_Genotype)
        )
    ) +
        ggplot2::geom_col(width = 0.18, position = "stack") +
        ggplot2::scale_x_continuous(
            breaks = seq_along(variant_levels),
            labels = variant_levels
        ) +
        ggplot2::ylab("Percentage (%)") +
        ggplot2::xlab(NULL) +
        ggprism::theme_prism(base_size = 14, base_fontface = "bold") +
        ggplot2::scale_fill_manual(
            values = genotype_origin_palette(),
            drop = TRUE,
            name = if (has_origin) "Genotype | origin" else "Genotype"
        ) +
        ggplot2::theme(
            axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, vjust = 1)
        )
    if (isTRUE(show_origin)) {
        p <- p +
            ggplot2::labs(
                caption = genotype_source_caption(
                    obj,
                    use_compass = use_compass,
                    cells = names(gate_assignment),
                    variants = variant_ids
                )
            ) +
            figure_caption_theme()
    }

    return(p)
}

#' Generate Multiomics Barplot of DNA Clones vs Gating Subpopulations
#'
#' @param obj A `ScIGMA_object` with protein gates and DNA clones.
#' @param use_compass Logical. Show the COMPASS clones (the clones built from the
#'   native calls when COMPASS has not been run).
#' @param show_origin Logical. Give the native share of each clone and the source
#'   of the clones in the caption. `FALSE` draws the clones alone.
#' @param min_native_pct Numeric, 0 to 100. Cells whose share of native genotype
#'   calls is below it are left out of the bars (and said in the caption); 0
#'   keeps every cell. It does not apply to the native clones
#'   (`use_compass = FALSE`).
#' @return A ggplot.
#' @examples
#' obj <- example_scigma_object()
#' generate_multi_barplot_clones_per_gate(obj)
#' generate_multi_barplot_clones_per_gate(obj, min_native_pct = 50)
#' @export
generate_multi_barplot_clones_per_gate <- function(
    obj,
    use_compass = TRUE,
    show_origin = TRUE,
    min_native_pct = 0
) {
    if (is.null(obj$protein_gates)) {
        stop("No protein gates defined.")
    }
    dna_clones <- select_dna_clones(obj, use_compass)
    if (is.null(dna_clones)) {
        stop("DNA clones not assigned.")
    }
    restriction <- restrict_clones_by_native_support(
        obj, dna_clones, use_compass, min_native_pct, "remove"
    )
    if (!is.null(native_support_message(restriction))) {
        stop(native_support_message(restriction))
    }
    labels <- c(
        clone_support_labels(obj, restriction$kept, use_compass, show_origin),
        Missing = "Missing"
    )

    all_cells <- setdiff(unique(unlist(obj$protein_gates)), restriction$below)
    # We assign cells to their last defined gate if overlapping
    gate_assignment <- character(length(all_cells))
    names(gate_assignment) <- all_cells

    for (gate_name in names(obj$protein_gates)) {
        gate_cells <- intersect(obj$protein_gates[[gate_name]], all_cells) # not the cells left out
        gate_assignment[gate_cells] <- gate_name
    }

    clones <- relabel_clones(
        clone_labels_with_missing(restriction$kept, names(gate_assignment)),
        labels
    )

    plot_df <- data.frame(Gate = gate_assignment, Clone = clones) |>
        dplyr::group_by(Gate, Clone) |>
        dplyr::summarise(Count = dplyr::n(), .groups = "drop") |>
        dplyr::group_by(Gate) |>
        dplyr::mutate(Percentage = Count / sum(Count) * 100) |>
        dplyr::ungroup()

    p <- ggplot2::ggplot(
        plot_df,
        ggplot2::aes(x = Gate, y = Percentage, fill = Clone)
    ) +
        # ggplot2::geom_bar(position = "fill") +
        ggplot2::geom_bar(stat = "identity", position = "dodge") +
        ggplot2::ylab("Percentage (%)") +
        ggprism::theme_prism(base_size = 14, base_fontface = "bold")

    if (!is.null(obj$dna_clone_colors)) {
        p <- p +
            ggplot2::scale_fill_manual(
                values = c(relabel_clone_colors(obj$dna_clone_colors, labels), "Missing" = "#e0e0e0")
            )
    }
    caption <- clone_figure_caption(obj, use_compass, names(gate_assignment), show_origin, restriction)
    if (!is.null(caption)) {
        p <- p +
            ggplot2::labs(caption = caption) +
            figure_caption_theme()
    }
    return(p)
}
