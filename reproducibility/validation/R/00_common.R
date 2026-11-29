# Shared by the scripts of the masking experiment (README.md): the package, the
# configuration, the output folders and the grid of the tasks.

# The package: the installed one, or the sources given by SCIGMA_SOURCE (development;
# COMPASS is then compiled without optimisation and runs about 20 times slower)
load_scigma <- function() {
    source_dir <- Sys.getenv("SCIGMA_SOURCE", "")
    if (nzchar(source_dir)) {
        suppressMessages(pkgload::load_all(source_dir, quiet = TRUE))
    } else {
        suppressMessages(library(ScIGMA))
    }
    if (!"validation_masking_task" %in% ls(asNamespace("ScIGMA"), all.names = TRUE)) {
        stop(
            "This installation of ScIGMA has no masking experiment: install the package of this repository (README.md).",
            call. = FALSE
        )
    }
    invisible(TRUE)
}

# An internal function of the package
v <- function(name) get(name, envir = asNamespace("ScIGMA"))

# Folder of the experiment, wherever the script is run from
validation_dir <- function() {
    file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
    if (length(file_arg) > 0L) {
        return(normalizePath(file.path(dirname(sub("^--file=", "", file_arg[1L])), "..")))
    }
    normalizePath(Sys.getenv("VALIDATION_DIR", "validation"))
}

# The configuration file: --config=<file>, else VALIDATION_CONFIG, else validation.yml of this
# folder. A runner sets VALIDATION_CONFIG so that the scripts it starts read the same file.
config_path <- function() {
    given <- sub("^--config=", "", grep("^--config=", commandArgs(TRUE), value = TRUE))
    if (length(given) == 0L || !nzchar(given[[1L]])) {
        given <- Sys.getenv("VALIDATION_CONFIG", "")
    }
    path <- if (length(given) > 0L && nzchar(given[[1L]])) given[[1L]] else file.path(validation_dir(), "validation.yml")
    normalizePath(path, mustWork = TRUE)
}

read_validation_config <- function() {
    config::get(file = config_path())
}

# A path of the configuration: absolute, or relative to the folder of the configuration file
config_file_path <- function(path) {
    if (grepl("^(/|[A-Za-z]:)", path)) path else file.path(dirname(config_path()), path)
}

# Copy of the configuration that a run used, in its output folder
copy_config <- function(out) {
    invisible(file.copy(config_path(), file.path(out, basename(config_path())), overwrite = FALSE))
}

# New dated output folder (under results/validation/[<output_kind>/]<kind>/): an existing folder is
# never reused. `output_kind` of the configuration keeps the runs of a patient apart.
new_output_dir <- function(kind = "masking", cfg = NULL) {
    if (!is.null(cfg$output_kind)) {
        kind <- file.path(cfg$output_kind, kind)
    }
    root <- file.path(validation_dir(), "..", "results", "validation", kind)
    dir <- file.path(root, format(Sys.time(), "%Y%m%d_%H%M%S"))
    if (dir.exists(dir)) {
        stop("The output folder exists already: ", dir, call. = FALSE)
    }
    dir.create(dir, recursive = TRUE)
    normalizePath(dir)
}

# Output folder given with --out= (or VALIDATION_OUT); `NULL` when none is given
output_dir_arg <- function(args) {
    out <- sub("^--out=", "", grep("^--out=", args, value = TRUE))
    if (length(out) == 0L) {
        out <- Sys.getenv("VALIDATION_OUT", "")
    }
    if (length(out) == 0L || !nzchar(out[[1L]])) {
        return(NULL)
    }
    normalizePath(out[[1L]], mustWork = FALSE)
}

# The tasks: population x fraction x mask seed x MCMC seed. The fraction 0 (nothing
# hidden: agreement of COMPASS with its input) is run once per population and MCMC seed.
task_grid <- function(cfg) {
    populations <- unlist(cfg$populations)
    fractions <- as.numeric(unlist(cfg$masking$fractions))
    mask_seeds <- as.integer(unlist(cfg$masking$seeds))
    mcmc_seeds <- as.integer(unlist(cfg$compass$seeds))
    observed <- expand.grid(mcmc_seed = mcmc_seeds, population = populations, stringsAsFactors = FALSE)
    observed$fraction <- 0
    observed$mask_seed <- mask_seeds[[1L]]
    hidden <- expand.grid(
        mcmc_seed = mcmc_seeds,
        mask_seed = mask_seeds,
        fraction = fractions,
        population = populations,
        stringsAsFactors = FALSE
    )
    columns <- c("population", "fraction", "mask_seed", "mcmc_seed")
    grid <- rbind(observed[, columns], hidden[, columns])
    grid$task <- seq_len(nrow(grid))
    grid[, c("task", columns)]
}

task_label <- function(task) sprintf("%04d", task)

# Versions of R and of the packages, the version of ScIGMA and the commit of the repository
write_session_info <- function(out) {
    commit <- tryCatch(
        system2("git", c("-C", validation_dir(), "rev-parse", "HEAD"), stdout = TRUE, stderr = FALSE),
        error = function(e) "unknown",
        warning = function(w) "unknown"
    )
    dirty <- tryCatch(
        length(system2("git", c("-C", validation_dir(), "status", "--porcelain", "--", "../../R", "../../src"),
                       stdout = TRUE, stderr = FALSE)) > 0L,
        error = function(e) NA,
        warning = function(w) NA
    )
    writeLines(
        c(
            paste("ScIGMA", as.character(utils::packageVersion("ScIGMA"))),
            paste("Commit", commit[[1L]], if (isTRUE(dirty)) "(R/ or src/ modified)" else ""),
            paste("Run", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
            "",
            utils::capture.output(utils::sessionInfo())
        ),
        file.path(out, "session_info.txt")
    )
}

# The file of the configuration, filtered as the pipeline does. `filters.preselect: true` filters
# the selected variants only and keeps them whatever their prevalence (the pre-selection of the
# application: rare variants would fail `min_mut_cell_pt` otherwise). `annotation: vep` annotates
# with Ensembl VEP as the application does (online); otherwise the variants keep a minimal,
# offline annotation (COMPASS takes the gene of a variant as a label only).
load_filtered_object <- function(cfg) {
    f <- cfg$filters
    h5 <- normalizePath(config_file_path(cfg$dataset$file), mustWork = TRUE)
    message("Loading ", h5)
    obj <- suppressMessages(v("loadH5_HDF5_biocond")(filepath = h5, sample_name = cfg$dataset$sample_name))
    variants <- unlist(cfg$variants)
    preselect <- isTRUE(f$preselect)
    if (identical(cfg$annotation, "vep")) {
        obj <- suppressMessages(v("filter_and_annotate_variants")(
            obj,
            min_dp = f$min_dp,
            min_gq = f$min_gq,
            vaf_ref = f$vaf_ref,
            vaf_hom = f$vaf_hom,
            vaf_het = f$vaf_het,
            min_cell_pt = f$min_cell_pt,
            min_mut_cell_pt = f$min_mut_cell_pt,
            variants = if (preselect) variants else NULL,
            keep_selected = preselect
        ))
    } else {
        obj <- suppressMessages(v("filter_variant_ScIGMA_mae")(
            obj,
            min.dp = f$min_dp,
            min.gq = f$min_gq,
            vaf.ref = f$vaf_ref,
            vaf.hom = f$vaf_hom,
            vaf.het = f$vaf_het,
            min.cell.pt = f$min_cell_pt,
            min.mut.cell.pt = f$min_mut_cell_pt,
            variants = if (preselect) variants else NULL,
            keep_selected = preselect
        ))
    }
    absent <- setdiff(variants, rownames(obj$mae[["dna_variants"]]))
    if (length(absent) > 0L) {
        stop("Variants absent after the filters: ", paste(absent, collapse = ", "), call. = FALSE)
    }
    rowdata <- SummarizedExperiment::rowData(obj$mae[["dna_variants"]])
    if (!"gene" %in% colnames(rowdata)) {
        SummarizedExperiment::rowData(obj$mae[["dna_variants"]]) <- v("unannotated_variant_rowdata")(rowdata)
    }
    obj
}

# Line of each cell from the labels file of validation.yml (checked by MD5): a named character
# vector by barcode; `NULL` when the file is absent. With `drop_excluded`, the excluded labels
# (doublets, undetermined) become NA.
read_cell_labels <- function(cfg, drop_excluded = FALSE) {
    if (is.null(cfg$labels$file)) {
        return(NULL)
    }
    path <- config_file_path(cfg$labels$file)
    if (!file.exists(path)) {
        warning("The labels file is absent: ", path, call. = FALSE)
        return(NULL)
    }
    md5 <- unname(tools::md5sum(path))
    if (!is.null(cfg$labels$md5) && !identical(md5, cfg$labels$md5)) {
        stop(sprintf("MD5 of the labels file is %s, expected %s.", md5, cfg$labels$md5), call. = FALSE)
    }
    table <- utils::read.csv(path, stringsAsFactors = FALSE)
    if (!all(c("barcode", "cell_line") %in% names(table)) || anyDuplicated(table$barcode)) {
        stop("The labels file needs the columns barcode and cell_line, one row per barcode.", call. = FALSE)
    }
    labels <- stats::setNames(table$cell_line, table$barcode)
    if (drop_excluded) {
        labels[labels %in% unlist(cfg$labels$exclude)] <- NA_character_
    }
    labels
}
