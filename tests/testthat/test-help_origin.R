# The help says what native and imputed genotypes are.

test_that("the help defines the origins of the genotypes and names what the exports carry", {
    html <- as.character(mod_help_panel_ui("help"))
    for (phrase in c(
        "Native versus imputed genotypes",
        "Imputed: any other genotype that COMPASS gives",
        "or a usable native call that the tree changes",
        "Not inferred:",
        "flagged by the Tapestri `FILTER_MASK`",
        "COMPASS still saw the read counts",
        "is a correction, not an independent confirmation",
        "Show genotype origin",
        "The share of native calls of each variant is written above its column",
        "Show the native share of each cluster",
        "appear once COMPASS has run",
        "Clones: native support",
        "Minimum share of native genotype calls per cell"
    )) {
        # The markdown is rendered: compare on the words, whatever the tags around them
        text <- gsub("<[^>]+>", "", html)
        text <- gsub("&#39;|&quot;|`", "", text)
        words <- gsub("`", "", phrase, fixed = TRUE)
        expect_true(grepl(words, gsub("\\s+", " ", text), fixed = TRUE), info = phrase)
    }
    # The merged state is gone from the help
    expect_false(grepl("contradicted", html, ignore.case = TRUE))
    for (name in c("DNA_Origin", "Genotypes_Native", "Pct_Native", "matrix_dna_genotypes_origin.csv", "clone_native_support.csv", "run_info.txt")) {
        expect_match(html, name, fixed = TRUE)
    }
})
