# The plotly figures of genotypes that the multi-omics tab shares with the API.

#' Style of the axes of the plotly figures
#'
#' @noRd
genotype_prism_axis_style <- function() {
    list(
        showline = TRUE,
        linewidth = 2,
        linecolor = "black",
        ticks = "outside",
        tickwidth = 2,
        tickcolor = "black",
        ticklen = 5,
        mirror = FALSE,
        titlefont = list(size = 14, color = "black", family = "Arial"),
        tickfont = list(size = 12, color = "black", family = "Arial")
    )
}

#' Add one bar trace per genotype (x origin) key
#'
#' The traces follow the order of the legend, so the pieces of a genotype are
#' stacked together. The pieces that do not exist are left out (an outline on a bar
#' of height 0 would draw a line), the contradicted ones are outlined, and the
#' labels are white on a dark fill.
#'
#' @param p A plotly figure.
#' @param bars A table with `Key` (factor), `Count`, `Percentage`, `Variant_Genotype`,
#'   `Origin` (`NA` without origin) and the column of `x`.
#' @param x Name of the column that gives the position of the bars on the x axis.
#' @param hover Function that builds the hover text of a table of bars.
#' @param width Width of the bars (in units of the x axis), or `NULL`.
#' @return The figure with its traces.
#' @noRd
add_genotype_bar_traces <- function(p, bars, x, hover, width = NULL) {
    palette <- genotype_origin_palette()
    for (key in levels(bars$Key)) {
        piece <- bars[bars$Key == key & bars$Count > 0, , drop = FALSE]
        if (nrow(piece) == 0L) {
            next
        }
        p <- plotly::add_trace(
            p,
            x = piece[[x]],
            y = piece$Percentage,
            type = "bar",
            name = key,
            width = width,
            marker = list(
                color = palette[[key]],
                line = list(
                    color = "black",
                    width = if (endsWith(key, "| contradicted")) 1.5 else 0
                )
            ),
            text = ifelse(
                piece$Percentage >= 5,
                paste0(round(piece$Percentage, 1), "%"),
                ""
            ),
            textposition = "inside",
            insidetextanchor = "middle",
            textfont = list(
                size = 11,
                color = text_colour_for(palette[[key]]),
                family = "Arial"
            ),
            constraintext = "none",
            hovertext = hover(piece),
            hoverinfo = "text"
        )
    }
    p
}

#' Title of a figure that gives the source of its genotypes
#'
#' @param caption Text, or `NULL` for none.
#' @return A plotly title, left-aligned.
#' @noRd
genotype_figure_title <- function(caption) {
    if (is.null(caption)) {
        return(NULL)
    }
    list(
        text = caption,
        x = 0,
        xanchor = "left",
        font = list(size = 12, family = "Arial")
    )
}

#' Plotly UMAP of the genotypes of a variant
#'
#' The colour is the genotype; with the origin, the symbol says where it comes from
#' (a filled circle for a native call, an open circle for an imputed genotype, a
#' triangle for a native call that COMPASS contradicted).
#'
#' @param plot_df Output of `genotype_umap_data()`.
#' @param caption Source of the genotypes, or `NULL`.
#' @return A plotly figure.
#' @noRd
genotype_umap_plotly <- function(plot_df, caption = NULL) {
    with_origin <- "Origin" %in% colnames(plot_df)
    plot_df$Hover <- paste0(
        "<b>Genotype</b>: ",
        plot_df$Variant_Genotype,
        if (with_origin) {
            ifelse(is.na(plot_df$Origin), "", paste0(" (", plot_df$Origin, ")"))
        } else {
            ""
        }
    )
    p <- plotly::plot_ly(
        data = plot_df,
        x = ~umap_1,
        y = ~umap_2,
        type = "scattergl", # Single-cell performance
        mode = "markers",
        color = ~Variant_Genotype,
        colors = genotype_base_palette(),
        symbol = if (with_origin) ~Origin,
        symbols = if (with_origin) {
            c(
                native = "circle",
                imputed = "circle-open",
                contradicted = "triangle-up",
                "not inferred" = "x"
            )
        },
        marker = list(size = 5, opacity = 0.8),
        text = ~Hover,
        hoverinfo = "text"
    )
    plotly::layout(
        p,
        plot_bgcolor = "white",
        paper_bgcolor = "white",
        xaxis = list(visible = FALSE),
        yaxis = list(visible = FALSE),
        title = genotype_figure_title(caption),
        legend = list(
            title = list(
                text = if (with_origin) "<b>Genotype, origin</b>" else "<b>Genotype</b>",
                font = list(family = "Arial", color = "black")
            ),
            font = list(family = "Arial", size = 12, color = "black")
        ),
        margin = list(l = 60, r = 30, b = 10, t = if (is.null(caption)) 30 else 50)
    ) |>
        plotly::config(displaylogo = FALSE)
}

#' Plotly bars of the genotypes of each variant in a population
#'
#' For each variant one column per genotype side by side, each column stacked by
#' origin.
#'
#' @param bars Output of `genotype_bar_data()` for one population.
#' @param caption Source of the genotypes, or `NULL`.
#' @return A plotly figure.
#' @noRd
genotype_gate_bars_plotly <- function(bars, caption = NULL) {
    offsets <- c("WT" = -0.3, "HET" = -0.1, "HOM" = 0.1, "Missing/ADO" = 0.3)
    variant_levels <- unique(bars$Variant)
    bars$x_position <- match(bars$Variant, variant_levels) +
        offsets[as.character(bars$Variant_Genotype)]
    if (!"Origin" %in% colnames(bars)) {
        bars$Origin <- NA_character_
    }
    hover <- function(piece) {
        paste0(
            "<b>Variant:</b> ",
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
    p <- add_genotype_bar_traces(
        plotly::plot_ly(),
        bars,
        x = "x_position",
        hover = hover,
        width = 0.18
    )
    plotly::layout(
        p,
        barmode = "stack",
        xaxis = c(
            list(
                title = "",
                tickangle = 45,
                tickmode = "array",
                tickvals = seq_along(variant_levels),
                ticktext = variant_levels
            ),
            genotype_prism_axis_style()
        ),
        yaxis = c(
            list(title = "<b>Frequency (%)</b>", range = c(0, 105)),
            genotype_prism_axis_style()
        ),
        title = genotype_figure_title(caption),
        legend = list(
            title = list(
                text = if (any(!is.na(bars$Origin))) "<b>Genotype | origin</b>" else "<b>Genotype</b>"
            )
        ),
        margin = list(b = 100, t = 50)
    ) |>
        plotly::config(displaylogo = FALSE)
}
