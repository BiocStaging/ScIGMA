# The Download tab offers the example dataset (4 cell lines, DNA + protein, on Zenodo), before
# and after a file is loaded. Nothing here uses the network: the link is read from the
# configuration and checked against the facts verified on the Zenodo record (HTTP 200,
# 57,694,524 bytes, MD5 d6bd55f5e4daea847f7787d9c56189b3). The consistency with the pipeline configuration
# and with the local copy of the file is checked on the `reproducibility` branch.

# The opening tag of the download link in a piece of HTML
example_link_tag <- function(html) {
    hit <- regmatches(html, regexpr("<a [^>]*scigma-example-dataset-link[^>]*>", html))
    expect_length(hit, 1L)
    hit
}
tag_attribute <- function(tag, name) {
    sub(sprintf('.*[ ]%s="([^"]*)".*', name), "\\1", tag)
}
# The words of some HTML, whatever the tags and the entities around them
html_words <- function(html) {
    text <- gsub("<[^>]+>", "", html)
    text <- gsub("&#39;|&quot;|`", "", text)
    gsub("\\s+", " ", gsub("&amp;", "&", text, fixed = TRUE))
}

test_that("the configuration describes the Zenodo record of the example dataset", {
    info <- example_dataset_info()

    expect_match(info$url, "^https://zenodo\\.org/records/[0-9]+/files/.+\\?download=1$")
    expect_match(info$record_url, "^https://zenodo\\.org/records/[0-9]+$")
    expect_true(grepl(info$record_url, info$url, fixed = TRUE)) # the file belongs to the record
    expect_true(grepl(info$file_name, info$url, fixed = TRUE))
    expect_identical(sub("^10\\.5281/zenodo\\.", "", info$doi), basename(info$record_url))
    expect_match(info$md5, "^[0-9a-f]{32}$")
    expect_equal(info$size_bytes, 57694524)
    expect_equal(info$n_cells, 1313)
    expect_equal(info$n_variants, 27719)
    expect_identical(info$license, "CC BY-SA 4.0")
    expect_identical(info$provider, "Mission Bio")
    expect_identical(info$data_type, "DNA+protein")
})

test_that("a configuration without a field of the dataset is refused, naming the field", {
    testthat::local_mocked_bindings(
        get_golem_config = function(...) list(title = "a", url = "https://example.org/a.h5")
    )
    expect_error(example_dataset_info(), "lacks:.*md5")
})

test_that("sizes are written in SI units", {
    expect_identical(format_file_size(57694524), "57.7 MB")
    expect_identical(format_file_size(1500000), "1.5 MB")
})

test_that("the card links to the configured file and gives what the user needs to check it", {
    info <- example_dataset_info()
    html <- as.character(example_dataset_card(info))

    tag <- example_link_tag(html)
    expect_identical(tag_attribute(tag, "href"), info$url)
    expect_identical(tag_attribute(tag, "target"), "_blank")
    expect_match(tag_attribute(tag, "rel"), "noopener")
    # A link, not a download handler: Shiny serves nothing
    expect_false(grepl("shiny-download-link", html, fixed = TRUE))

    words <- html_words(html)
    for (phrase in c(
        "Example dataset (.h5)", "57.7 MB", "1,313 cells", "27,719 variants", info$md5,
        "CC BY-SA 4.0", info$doi, "Mission Bio", "'DNA & protein'", "Download example (.h5)"
    )) {
        expect_true(grepl(phrase, words, fixed = TRUE), info = phrase)
    }
    # The license and the record open in a new tab as well
    expect_true(grepl(info$license_url, html, fixed = TRUE))
    expect_true(grepl(info$record_url, html, fixed = TRUE))
})

test_that("the link follows the configuration", {
    info <- example_dataset_info()
    info$url <- "https://mirror.example.org/example.h5"
    tag <- example_link_tag(as.character(example_dataset_card(info)))
    expect_identical(tag_attribute(tag, "href"), "https://mirror.example.org/example.h5")
})

test_that("the card is in the Download tab before a file is loaded and after", {
    ui <- as.character(mod_download_panel_ui("download_panel_1"))
    link <- example_link_tag(ui)
    expect_identical(tag_attribute(link, "href"), example_dataset_info()$url)
    # Under the export area, which is rendered by the server
    expect_lt(regexpr("download_main_ui", ui, fixed = TRUE), regexpr("scigma-example-dataset", ui, fixed = TRUE))

    # What the server renders, taken out of the module (the helpers of this file are not visible
    # inside testServer)
    rendered <- list()
    # (`output` and `session` are found through the parents of the environment of the module)
    run_download(list(), function(env) {
        rendered$empty <<- as.character(get("output", envir = env)$download_main_ui$html)
    })
    run_download(origin_module_object(), function(env) {
        rendered$loaded <<- as.character(get("output", envir = env)$download_main_ui$html)
        rendered$ns <<- get("session", envir = env)$ns
    })

    # Empty state: the message points to the example
    empty <- html_words(rendered$empty)
    expect_true(grepl("No data available for export", empty, fixed = TRUE))
    expect_true(grepl("An example dataset is offered below", empty, fixed = TRUE))
    expect_false(grepl("Export ScIGMA Project", empty, fixed = TRUE))

    # Loaded state: the exports are there, the buttons keep their ids, the card is not repeated
    expect_true(grepl("Export ScIGMA Project", rendered$loaded, fixed = TRUE))
    for (id in c("btn_download_mae", "btn_download_csv", "btn_download_reproducibility")) {
        expect_true(grepl(rendered$ns(id), rendered$loaded, fixed = TRUE), info = id)
    }
    expect_false(grepl("scigma-example-dataset", rendered$loaded, fixed = TRUE))
})

test_that("the Help names the example dataset", {
    words <- html_words(as.character(mod_help_panel_ui("help")))
    for (phrase in c(
        "Example dataset:", "1,313 cells, 27,719 variants, 57.7 MB, CC BY-SA 4.0",
        "10.5281/zenodo.24992360", "check it against the MD5 shown in the card"
    )) {
        expect_true(grepl(phrase, words, fixed = TRUE), info = phrase)
    }
})

# This check needs the source tree: README.md is not next to the tests of an installed or checked package

test_that("the README gives the same URL and MD5 as the application", {
    readme <- file.path(test_path("..", ".."), "README.md")
    skip_if_not(file.exists(readme), "README.md is not next to the tests")
    info <- example_dataset_info()
    text <- paste(readLines(readme, warn = FALSE), collapse = "\n")
    expect_true(grepl(info$url, text, fixed = TRUE))
    expect_true(grepl(info$md5, text, fixed = TRUE))
})
