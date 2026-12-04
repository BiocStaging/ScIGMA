# Labels and texts of the interface that the reviewers pointed out.

ui_text <- function(ui) {
    text <- gsub("<[^>]+>", " ", as.character(ui))
    gsub("\\s+", " ", text)
}

test_that("the heterozygous VAF threshold is labelled as the minimum it is", {
    # The threshold inputs are rendered by the server of the overview module
    overview <- paste(deparse(mod_analysis_overview_server), collapse = "\n")
    expect_match(overview, '"Min VAF Het (%)"', fixed = TRUE)
    expect_false(grepl("Max VAF Het", overview, fixed = TRUE))
    help <- ui_text(mod_help_panel_ui("help"))
    expect_match(help, "Min VAF Heterozygous (VAF Het)", fixed = TRUE)
    expect_false(grepl("Max VAF Het", help, fixed = TRUE))
})

test_that("a heterozygous call below the VAF threshold is masked, one at or above it is kept", {
    # Known answer: four heterozygous calls of good depth and quality, VAF 10, 29.9, 30 and 60 %
    vaf <- matrix(c(10, 29.9, 30, 60), nrow = 1)
    calls <- mask_variant_calls(
        dp = matrix(50, 1, 4), gq = matrix(99, 1, 4), vaf = vaf, gt = matrix(1L, 1, 4),
        min.dp = 10, min.gq = 30, vaf.ref = 5, vaf.hom = 95, vaf.het = 30
    )
    expect_identical(as.vector(calls$gt), c(3L, 3L, 1L, 1L))
    expect_identical(as.vector(calls$vaf), c(-1, -1, 30, 60))
})

test_that("the gating message names the scADT-seq Gating tab", {
    body <- paste(deparse(mod_analysis_Protein_server), collapse = "\n")
    expect_match(body, "Please create and save gates in the scADT-seq Gating tab.", fixed = TRUE)
    expect_false(grepl("Bi-plot tab", body, fixed = TRUE))
    # The tab, rendered by the same server, carries that title
    expect_match(body, 'title = "scADT-seq Gating"', fixed = TRUE)
})

test_that("the About tab shows the installed version, the real repository and no placeholder", {
    about <- ui_text(mod_about_panel_ui("about"))
    expect_match(about, paste("Version:", as.character(utils::packageVersion("ScIGMA"))), fixed = TRUE)
    expect_false(grepl("1.0.0", about, fixed = TRUE))
    expect_false(grepl("202X|Journal Name|10\\.xxxx", about))
    expect_match(about, "https://github.com/pawlakG/ScIGMA", fixed = TRUE)
    expect_false(grepl("geoffrey-pawlak", about, fixed = TRUE))
})

test_that("the About tab gives the e-mail of the maintainer", {
    about <- ui_text(mod_about_panel_ui("about"))
    # The maintainer of DESCRIPTION: the person with the role "cre" of Authors@R
    authors <- eval(parse(text = utils::packageDescription("ScIGMA")[["Authors@R"]]))
    creator <- authors[vapply(authors, function(person) "cre" %in% person$role, logical(1))]
    email <- creator[[1]]$email
    expect_identical(email, "pawlak.geoffrey@gmail.com")
    expect_match(about, email, fixed = TRUE)
    expect_false(grepl("geoffrey.pawlak@", about, fixed = TRUE))
})

test_that("a version meets its minimum or not, and a missing package is said so", {
    expect_identical(dependency_status("1.2.0", "1.2.0"), "OK")
    expect_identical(dependency_status("1.10.0", "1.9.5"), "OK") # versions compare as versions, not as text
    expect_identical(dependency_status("1.1.1", "1.1.2"), "Below minimum")
    expect_identical(dependency_status("4.6.0", NA), "")
    expect_identical(dependency_status(NA, "1.0"), "Not installed")
})

test_that("the dependency table of the About tab lists the imports of DESCRIPTION, installed at their minimum or above", {
    table <- scigma_dependency_table()
    description <- utils::packageDescription("ScIGMA")
    imports <- trimws(sub("\\(.*$", "", trimws(strsplit(gsub("\\s+", " ", description$Imports), ",")[[1]])))
    expect_setequal(table$Package, unique(c(imports, "Rcpp")))
    expect_false(any(c("gridlayout", "promises", "BiocParallel", "future", "httr2", "uwot") %in% table$Package))
    for (i in seq_len(nrow(table))) {
        expect_identical(table$Installed[i], as.character(utils::packageVersion(table$Package[i])), info = table$Package[i])
    }
    # The check asked for: every installed dependency meets the minimum that DESCRIPTION declares
    with_minimum <- nzchar(table$Minimum)
    expect_true(any(with_minimum))
    expect_identical(unique(table$Status[with_minimum]), "OK", info = paste(table$Package[table$Status != "OK" & with_minimum], collapse = ", "))
    expect_identical(table$Source[table$Package == "stats"], "Base R")
    expect_identical(table$Source[table$Package == "ComplexHeatmap"], "Bioconductor")

    about <- ui_text(mod_about_panel_ui("about"))
    expect_match(about, "Minimum required", fixed = TRUE)
    expect_match(about, paste0("ComplexHeatmap ", table$Installed[table$Package == "ComplexHeatmap"]), fixed = TRUE)
})

test_that("the upload label of the Load tab reads correctly", {
    load_ui <- ui_text(mod_analysis_overview_ui("overview"))
    expect_match(load_ui, "1. Upload your H5 file.", fixed = TRUE)
    expect_false(grepl("Upload you H5", load_ui, fixed = TRUE))
})
