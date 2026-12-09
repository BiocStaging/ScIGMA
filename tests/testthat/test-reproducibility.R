# Reproducibility archive (R/utils_reproducibility.R, record_step() of the ScIGMA object).
# Fixture: synthetic_scigma_object() (helper-synthetic.R, 30 cells, 3 variants) with steps, clones and
# gates set by hand.

reproducibility_object <- function() {
    obj <- synthetic_scigma_object()
    cells <- colnames(obj$mae[["dna_variants"]])
    obj$record_step("load", list(file_name = "test.h5", file_md5 = "abc", sample_name = "test", omic_type = "DNA"))
    obj$record_step("variant_filtering", list(min_dp = 10, min_gq = 30, min_cell_pt = 50, min_mut_cell_pt = 1))
    obj$variants.filtered <- data.frame(variant_id = c("KIT:v1", "NRAS:v2"), gene = c("KIT", "NRAS"), protein = c("p.A", "p.B"), cdna = c("c.1A>G", "c.2C>T"))
    obj$record_step("variant_selection", list(variant_ids = list("KIT:v1", "NRAS:v2")))
    obj$record_step("compass", list(chains = 1L, chain_length = 1800L, seed = 42L, patient_sex = "female"))
    obj$dna.clones <- factor(rep(c("clone_01", "clone_02", "clone_03"), each = 10), levels = c("clone_01", "clone_02", "clone_03"))
    names(obj$dna.clones) <- cells
    obj$dna_clone_names <- data.frame(Signature_Key = c("a", "b", "c"), Clone = c("clone_01", "clone_02", "clone_03"), Source = "native")
    obj$protein_gating_tree <- list(
        gates_list = list(root = 1:30, g1 = 1:12, g2 = 3:5),
        meta_list = list(
            root = list(name = "All", parent = NA, depth = 0),
            g1 = list(name = "Gate_1", parent = "root", depth = 1, x_marker = "CD34", y_marker = "CD38", log_x = FALSE, log_y = TRUE, assay = "normalized"),
            g2 = list(name = "Blasts", parent = "g1", depth = 2, x_marker = "CD34", y_marker = "CD117", log_x = FALSE, log_y = FALSE, assay = "normalized")
        ),
        barcodes_list = list(root = cells, g1 = cells[1:12], g2 = cells[3:5])
    )
    obj$record_step("gating", list(gates = list(list(name = "Gate_1"), list(name = "Blasts"))))
    obj$seed_log <- list(COMPASS = 42L)
    obj
}

test_that("a step is recorded with its time and parameters, the last run of a step stays", {
    obj <- synthetic_scigma_object()
    obj$record_step("umap", list(n_neighbors = 15))
    obj$record_step("umap", list(n_neighbors = 30))
    expect_length(obj$analysis_log, 2L)
    expect_identical(obj$analysis_params$umap$params$n_neighbors, 30)
    expect_match(obj$analysis_params$umap$time, "^[0-9]{4}-[0-9]{2}-[0-9]{2} ")
    # An object without the method (saved by an older version) is left alone
    old <- new.env()
    expect_silent(record_analysis_step(old, "umap", list()))
    expect_false(exists("analysis_log", envir = old))
})

test_that("a reset keeps the loading step and logs the reset", {
    obj <- reproducibility_object()
    obj$reset_analysis()
    expect_identical(names(obj$analysis_params), "load")
    expect_identical(obj$analysis_log[[length(obj$analysis_log)]]$step, "reset")
})

test_that("a step run before a step it depends on was run again is stale", {
    log <- lapply(c("load", "variant_filtering", "variant_selection", "compass", "protein_normalization", "variant_filtering"),
                  function(step) list(step = step))
    params <- stats::setNames(lapply(unique(vapply(log, `[[`, "", "step")), function(step) list(step = step)),
                              unique(vapply(log, `[[`, "", "step")))
    stale <- reproducibility_stale(params, log)
    # The filter ran again last: the selection, COMPASS and the normalization were computed before it
    expect_identical(stale[["load"]], FALSE)
    expect_identical(stale[["variant_filtering"]], FALSE)
    expect_identical(stale[["variant_selection"]], TRUE)
    expect_identical(stale[["compass"]], TRUE)
    expect_identical(stale[["protein_normalization"]], TRUE)
    expect_identical(reproducibility_stale(list(), list()), logical(0))
})

test_that("the gates become a table of gates and a table of their cells", {
    obj <- reproducibility_object()
    gates <- reproducibility_gate_tables(obj)
    expect_identical(gates$gates$gate, c("All", "Gate_1", "Blasts"))
    expect_identical(gates$gates$parent, c(NA, "All", "Gate_1"))
    expect_identical(gates$gates$n_cells, c(30L, 12L, 3L))
    expect_identical(gates$gates$y_marker, c(NA, "CD38", "CD117"))
    expect_identical(gates$cells$barcode[gates$cells$gate == "Blasts"], paste0("cell", 3:5))
    obj$protein_gating_tree <- list()
    expect_null(reproducibility_gate_tables(obj))
})

test_that("the archive holds the parameters, the history, the variants, the clones, the gates and the script", {
    obj <- reproducibility_object()
    zip_file <- tempfile(fileext = ".zip")
    write_reproducibility_bundle(obj, zip_file)
    files <- zip::zip_list(zip_file)$filename
    expect_setequal(files, c("parameters.yml", "history.csv", "selected_variants.csv", "clone_names.csv", "gates.csv",
                             "gate_cells.csv", "cell_results.csv", "reproduce.R", "session_info.txt", "README.txt"))
    dir <- tempfile()
    zip::unzip(zip_file, exdir = dir)
    p <- yaml::read_yaml(file.path(dir, "parameters.yml"))
    expect_identical(p$dataset$file_md5, "abc")
    expect_identical(names(p$steps), c("variant_filtering", "variant_selection", "compass", "gating"))
    expect_identical(p$steps$compass$chain_length, 1800L)
    expect_identical(p$steps$compass$seed, 42L)
    expect_false(p$steps$compass$stale)
    expect_identical(p$seeds$COMPASS, 42L)
    history <- utils::read.csv(file.path(dir, "history.csv"))
    expect_identical(history$step, c("load", "variant_filtering", "variant_selection", "compass", "gating"))
    expect_identical(jsonlite::fromJSON(history$parameters[[4L]])$chains, 1L)
    results <- utils::read.csv(file.path(dir, "cell_results.csv"))
    expect_identical(results$dna_clone[1:2], c("clone_01", "clone_01"))
    expect_identical(nrow(results), 30L)
    expect_identical(utils::read.csv(file.path(dir, "selected_variants.csv"))$variant_id, c("KIT:v1", "NRAS:v2"))
    expect_true(any(grepl("run_step", readLines(file.path(dir, "reproduce.R")))))
    expect_true(any(grepl("Every recorded step was run after", readLines(file.path(dir, "README.txt")))))
})

test_that("the numbers of parameters.yml are written in plain notation", {
    obj <- reproducibility_object()
    obj$record_step("load", list(file_name = "test.h5", file_size_bytes = 57694524, n_cells = 1240, share = 0.25, ratio = 1 / 3,
                                 tiny = 5e-15, missing = NA_real_, impossible = NaN, values = c(1, 0.25)))
    dir <- tempfile()
    write_reproducibility_files(obj, dir)
    text <- readLines(file.path(dir, "parameters.yml"))
    expect_true("  file_size_bytes: 57694524" %in% text)
    expect_true("  n_cells: 1240" %in% text)
    expect_true("  share: 0.25" %in% text)
    # Each value of a vector on its own, not padded to a common number of decimals
    expect_true(all(c("  - 1", "  - 0.25") %in% text))
    p <- yaml::read_yaml(file.path(dir, "parameters.yml"))
    expect_equal(p$dataset$file_size_bytes, 57694524)
    expect_equal(p$dataset$ratio, 1 / 3, tolerance = 1e-14)
    expect_equal(p$dataset$tiny, 5e-15)
    expect_true("  tiny: 5.0e-15" %in% text)
    expect_equal(yaml::yaml.load(yaml::as.yaml(list(a = -2e20, b = 1.5e-7), handlers = list(numeric = yaml_plain_numbers))),
                 list(a = -2e20, b = 1.5e-7))
    expect_true(is.na(p$dataset$missing))
    expect_true(is.nan(p$dataset$impossible))
    expect_identical(yaml_plain_numbers(numeric(0)), numeric(0))
})

test_that("a renamed clone is recorded and can be renamed outside a Shiny session", {
    obj <- reproducibility_object()
    obj$update_dna_clone_names("clone_02", "Blast")
    expect_identical(levels(obj$dna.clones)[2], "Blast")
    expect_identical(obj$analysis_params$clone_rename$params, list(old_name = "clone_02", new_name = "Blast"))
    expect_identical(obj$dna_clone_names$Clone[2], "Blast")
})

test_that("the writer returns the paths of the files it wrote, in order, and nothing else", {
    obj <- reproducibility_object()
    obj$record_step("load", list(file_name = "test.h5"))
    dir <- tempfile()
    dir.create(dir)
    writeLines("not from the writer", file.path(dir, "other.txt"))
    written <- write_reproducibility_files(obj, dir)
    # Not dirname(): under Windows it rewrites the separators of dir
    expect_identical(written, file.path(dir, basename(written)))
    expect_identical(basename(written)[[1L]], "parameters.yml")
    expect_identical(utils::tail(basename(written), 1L), "README.txt")
    expect_false(anyDuplicated(written) > 0L)
    expect_true(all(file.exists(written)))
    expect_setequal(c(basename(written), "other.txt"), list.files(dir))
})
