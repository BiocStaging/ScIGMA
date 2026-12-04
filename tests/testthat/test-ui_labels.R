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
