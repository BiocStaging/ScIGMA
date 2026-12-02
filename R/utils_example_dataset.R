#' The example dataset offered in the Download tab
#'
#' The file (57.7 MB) is not shipped with the package: the browser of the user fetches it
#' from Zenodo, so that the R process serves nothing and the server needs no outbound
#' access. Its description is in the `example_dataset` block of `inst/golem-config.yml`.
#'
#' @return A named list: `title`, `provider`, `data_type`, `file_name`, `url`, `record_url`,
#'   `doi`, `size_bytes`, `n_cells`, `n_variants`, `md5`, `license` and `license_url`.
#' @noRd
example_dataset_info <- function() {
    info <- get_golem_config("example_dataset")
    required <- c(
        "title", "provider", "data_type", "file_name", "url", "record_url", "doi",
        "size_bytes", "n_cells", "n_variants", "md5", "license", "license_url"
    )
    absent <- setdiff(required, names(info))
    if (length(absent) > 0L) {
        stop(
            "The `example_dataset` block of golem-config.yml lacks: ",
            paste(absent, collapse = ", "),
            call. = FALSE
        )
    }
    info
}

#' A size in bytes as text, in SI units (57694524 gives "57.7 MB")
#'
#' @param size_bytes Number of bytes.
#' @noRd
format_file_size <- function(size_bytes) {
    format(structure(size_bytes, class = "object_size"), units = "auto", standard = "SI", digits = 1L)
}

#' The card of the example dataset
#'
#' A link, not a download handler: the browser downloads the file from the URL of the
#' configuration (Zenodo answers with `Content-Disposition: attachment`).
#'
#' @param info Description of the dataset, as given by [example_dataset_info()].
#' @return A `bslib::card`.
#' @noRd
example_dataset_card <- function(info = example_dataset_info()) {
    external_link <- function(href, label) {
        shiny::tags$a(href = href, target = "_blank", rel = "noopener noreferrer", label)
    }

    bslib::card(
        class = "scigma-example-dataset",
        shiny::fluidRow(
            shiny::column(
                8,
                shiny::h4(shiny::icon("flask"), " Example dataset (.h5)"),
                shiny::p(
                    paste0(
                        "A public run to try ScIGMA without your own data: ", info$title,
                        " (", info$provider, ", Tapestri). Load it in the 'Analysis' tab and choose ",
                        "'DNA & protein' as the data type."
                    ),
                    class = "text-muted"
                ),
                shiny::p(
                    paste0(
                        format_file_size(info$size_bytes), " | ",
                        format(info$n_cells, big.mark = ","), " cells | ",
                        format(info$n_variants, big.mark = ","), " variants | MD5 "
                    ),
                    shiny::tags$code(info$md5),
                    " | ",
                    external_link(info$license_url, info$license),
                    " | DOI ",
                    external_link(info$record_url, info$doi),
                    class = "text-muted small"
                )
            ),
            shiny::column(
                4,
                shiny::div(
                    shiny::tags$a(
                        class = "btn btn-primary w-100 scigma-example-dataset-link",
                        href = info$url,
                        target = "_blank",
                        rel = "noopener noreferrer",
                        shiny::icon("download"),
                        " Download example (.h5)"
                    ),
                    align = "right"
                )
            )
        )
    )
}
