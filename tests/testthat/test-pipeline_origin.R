# The reproducibility pipeline (reproducibility/) reports where the COMPASS genotypes come from and
# carries the minimum native support to the figures of clones and to the CNV analysis. The folder is
# not part of the built package: the tests are skipped without it.

pipeline_file <- function(name) testthat::test_path("..", "..", "reproducibility", name)
source_pipeline <- function() {
    skip_if_not(file.exists(pipeline_file("R/02_analysis.R")), "the reproducibility folder is not there")
    env <- new.env(parent = globalenv())
    sys.source(pipeline_file("R/02_analysis.R"), envir = env)
    sys.source(pipeline_file("R/03_figures.R"), envir = env)
    env
}

test_that("the configuration has a minimum native support, 0 by default", {
    skip_if_not(file.exists(pipeline_file("config.yml")), "the reproducibility folder is not there")
    skip_if_not_installed("config")
    params <- config::get(file = pipeline_file("config.yml"))
    expect_identical(params$native_support$min_pct, 0L)
})

test_that("the pipeline writes the origin of the genotypes overall, per variant and per clone", {
    pipeline <- source_pipeline()
    obj <- origin_module_object()
    path <- withr::local_tempfile(fileext = ".csv")
    expect_identical(pipeline$write_genotype_origin(obj, path), path)
    table <- utils::read.csv(path)
    expect_identical(table$Table, c("overall", rep("variant", 4), rep("clone", 3)))
    expect_identical(table$N_Calls[1], 32L)
    expect_identical(table$N_Native[1:1], 21L)
    expect_identical(table$N_Imputed[1], 9L)
    expect_identical(table$N_Contradicted[1], 2L)
    # per variant: v1 4 native, 3 imputed, 1 contradicted; v2 5, 2, 1; v3 and v4 6, 2, 0
    expect_identical(table$N_Native[2:5], c(4L, 5L, 6L, 6L))
    expect_identical(table$N_Imputed[2:5], c(3L, 2L, 2L, 2L))
    expect_identical(table$N_Contradicted[2:5], c(1L, 1L, 0L, 0L))
    expect_equal(table$Pct_Native[6:8], c(75, 100 * 8 / 12, 50))
    expect_identical(table$Level[6:8], c("clone_01", "clone_02", "clone_03"))
    # No COMPASS results: nothing to write
    none <- origin_module_object()
    S4Vectors::metadata(none$mae)$compass <- NULL
    expect_error(pipeline$write_genotype_origin(none, path), "COMPASS has not been run")
})

test_that("the session information records the minimum native support", {
    pipeline <- source_pipeline()
    obj <- origin_module_object()
    obj$seed_log <- list(UMAP = 42L)
    path <- withr::local_tempfile(fileext = ".txt")
    pipeline$write_session_info(obj, list(seed = 42, native_support = list(min_pct = 50)), path)
    expect_true(any(grepl("native_support$min_pct): 50", readLines(path), fixed = TRUE)))
    # A configuration written before this option: no restriction
    pipeline$write_session_info(obj, list(seed = 42), path)
    expect_true(any(grepl("native_support$min_pct): 0", readLines(path), fixed = TRUE)))
})

test_that("the figures of clones of the pipeline take the minimum native support", {
    pipeline <- source_pipeline()
    obj <- origin_module_object()
    withr::local_dir(withr::local_tempdir())
    withr::local_pdf(tempfile(fileext = ".pdf"))
    for (min_pct in list(0, 50, NULL)) {
        params <- list(native_support = list(min_pct = min_pct), seed = 42)
        for (figure in c(
            "plot_fig_multi_umap_dna_clones",
            "plot_fig_multi_barplot_clones_per_cluster",
            "plot_fig_multi_barplot_clones_per_gate"
        )) {
            path <- pipeline[[figure]](obj, params)
            expect_true(file.exists(path), info = paste(figure, min_pct))
            expect_gt(file.size(path), 0)
        }
    }
    # The threshold reaches each figure: no cell stays above 100.5%
    params <- list(native_support = list(min_pct = 100.5))
    for (figure in c(
        "plot_fig_multi_umap_dna_clones",
        "plot_fig_multi_barplot_clones_per_cluster",
        "plot_fig_multi_barplot_clones_per_gate"
    )) {
        expect_error(pipeline[[figure]](obj, params), "No cell has at least 100.5%", info = figure)
    }
})

test_that("the CNV analysis of the pipeline leaves out the cells below the minimum", {
    obj <- compass_origin_object()
    expect_identical(ScIGMA:::cnv_active_clones(obj, origin_clones(), NULL), origin_clones())
    kept <- ScIGMA:::cnv_active_clones(obj, origin_clones(), 50)
    expect_identical(names(kept), paste0("c", c(1:5, 7)))
})

test_that("the pipeline depends on the version of ScIGMA, and has the table of the origin", {
    skip_if_not(file.exists(pipeline_file("_targets.R")), "the reproducibility folder is not there")
    skip_if_not_installed("targets")
    withr::local_dir(pipeline_file(""))
    manifest <- targets::tar_manifest(callr_function = NULL)
    expect_true(all(c("scigma_version", "ScIGMA_obj", "tbl_genotype_origin", "session_info_file") %in% manifest$name))
    # The analysis takes the version as an input, so a new build of the package rebuilds it
    expect_match(manifest$command[manifest$name == "ScIGMA_obj"], "scigma_version", fixed = TRUE)
    expect_match(manifest$command[manifest$name == "scigma_version"], "packageVersion", fixed = TRUE)
    # The figures follow from the analysis
    figures <- manifest$name[startsWith(manifest$name, "fig_")]
    expect_gt(length(figures), 15L)
    # The version is read at each run, and rebuilds what follows only when it changes
    network <- targets::tar_network(callr_function = NULL, targets_only = TRUE)
    edges <- network$edges
    expect_true(any(edges$from == "scigma_version" & edges$to == "ScIGMA_obj"))
})
