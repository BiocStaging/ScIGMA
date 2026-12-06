# Texts of the help and About tabs that answer the reviewers' questions.

rendered_text <- function(ui) {
    text <- gsub("<[^>]+>", " ", as.character(ui))
    text <- gsub("&#39;|&quot;|`", "", text)
    gsub("\\s+", " ", text)
}

test_that("the help says that ScIGMA does not call variants", {
    help <- rendered_text(mod_help_panel_ui("help"))
    expect_match(help, "ScIGMA does not call variants: it reads the genotype calls of the Tapestri pipeline", fixed = TRUE)
})

test_that("the help explains the chains and the chain length of COMPASS and when to change them", {
    help <- rendered_text(mod_help_panel_ui("help"))
    for (phrase in c(
        "Number of chains and chain length",
        "each keeps the best tree it visited after its first half (burn-in), and ScIGMA keeps the best of these trees",
        "Default, 1 chain of 1,800 steps:",
        "run COMPASS again with another seed", "Random seed field). If the clones or the tree differ"
    )) {
        expect_true(grepl(phrase, help, fixed = TRUE), info = phrase)
    }
})

test_that("the help says where copy-neutral loss of heterozygosity can and cannot be seen", {
    help <- rendered_text(mod_help_panel_ui("help"))
    expect_match(help, "Copy-neutral loss of heterozygosity (CN-LOH): not detected by this module", fixed = TRUE)
    expect_match(help, "they are written in the nodes of the COMPASS tree (label CNLOH", fixed = TRUE)
})

test_that("the help defines the ridge plot and the Protein Percentage Distribution", {
    help <- rendered_text(mod_help_panel_ui("help"))
    expect_match(help, "the share of each antibody in all the antibody reads of the cells (raw read counts, all cells, percent)", fixed = TRUE)
    expect_match(help, "the distribution over the cells of the abundance of each marker", fixed = TRUE)
})

test_that("the help calls variants variants", {
    help <- rendered_text(mod_help_panel_ui("help"))
    for (old in c("informative mutations", "Select specific mutations", "somatic mutations", "Mutation Prevalence Threshold")) {
        expect_false(grepl(old, help, fixed = TRUE), info = old)
    }
})

test_that("the About tab credits the related tools with their references", {
    about <- rendered_text(mod_about_panel_ui("about"))
    for (phrase in c(
        "Related tools", "github.com/MissionBio/mosaic", "doi:10.1093/bioinformatics/btad611",
        "doi:10.1093/bioinformatics/btaf477", "github.com/bowmanr/scDNA", "Tapestri Insights",
        "doi:10.1038/s41467-023-40378-8", "missionbio.demultiplex"
    )) {
        expect_true(grepl(phrase, about, fixed = TRUE), info = phrase)
    }
})

test_that("the protein bar plot gives the share of each antibody in all the antibody reads", {
    obj <- example_scigma_object()
    counts <- as.matrix(SummarizedExperiment::assay(obj$mae[["proteins"]], "counts"))
    expected <- round(rowSums(counts) / sum(counts), 5) * 100
    built <- plotly::plotly_build(generate_protein_barplot(obj))
    shown <- built$x$data[[1]]$y
    expect_equal(sum(shown), 100, tolerance = 0.01)
    expect_equal(sort(shown), sort(unname(expected)))
})

test_that("the third-party code is credited in COPYRIGHTS and in the copied files", {
    copyrights <- paste(readLines(system.file("COPYRIGHTS", package = "ScIGMA", mustWork = TRUE)), collapse = "\n")
    for (phrase in c(
        "8238988a9a7bc24336f957cb9235cded96fba9e1", "doi:10.1038/s41467-023-40378-8",
        "missionbio/demultiplex/protein/nsp.py", "rachelgriffard/optima"
    )) {
        expect_true(grepl(phrase, copyrights, fixed = TRUE), info = phrase)
    }
    authors <- eval(parse(text = utils::packageDescription("ScIGMA")[["Authors@R"]]))
    is_holder <- vapply(authors, function(p) "cph" %in% p$role, logical(1))
    holders <- trimws(format(authors[is_holder], include = c("given", "family")))
    expect_true(all(c("Etienne Sollier", "Katharina Jahn", "Mission Bio, Inc.") %in% holders))
})

test_that("the help and the documentation say how to keep a rare subclone", {
    help <- rendered_text(mod_help_panel_ui("help"))
    expect_match(help, "a subclone smaller than 10% of the cells is not seen", fixed = TRUE)
    # The source Rd file when the tests run on the source tree, the installed one otherwise
    source_rd <- testthat::test_path("..", "..", "man", "filter_annotate_variants.Rd")
    rd <- if (file.exists(source_rd)) {
        tools::parse_Rd(source_rd)
    } else {
        tools::Rd_db("ScIGMA")[["filter_annotate_variants.Rd"]]
    }
    text <- paste(utils::capture.output(tools::Rd2txt(rd, options = list(underline_titles = FALSE))), collapse = " ")
    expect_match(gsub("\\s+", " ", text), "to look for rare subclones", fixed = TRUE)
})
