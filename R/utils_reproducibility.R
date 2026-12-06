# Reproducibility archive of an analysis (Download tab): every parameter set in the application, the
# seeds, the selected variants, the clone names, the gates with their cells, the results per cell and a
# script that redoes the analysis outside the application with the functions of the package.
#
# The modules record each step with record_analysis_step() when it has run; the object keeps the last
# parameters of each step (`analysis_params`) and the history of the steps (`analysis_log`).

#' Analysis steps of the application, in the order of the analysis
#' @return Character vector of step names.
#' @noRd
reproducibility_steps <- function() {
    c(
        "load", "variant_filtering", "variant_selection", "compass", "clone_rename", "cnv", "cnv_profile",
        "protein_normalization", "umap", "clustering", "gating"
    )
}

#' Steps whose results a step depends on
#' @return Named list: for each step, the steps it reads.
#' @noRd
reproducibility_upstream <- function() {
    list(
        load = character(0),
        variant_filtering = "load",
        variant_selection = "variant_filtering",
        compass = "variant_selection",
        clone_rename = "variant_selection",
        cnv = c("variant_selection", "compass"),
        cnv_profile = "cnv",
        protein_normalization = c("variant_filtering", "compass"),
        umap = "protein_normalization",
        clustering = c("protein_normalization", "umap"),
        gating = c("protein_normalization", "compass")
    )
}

#' Records an analysis step in a ScIGMA object
#'
#' @description
#' Does nothing for an object without the `record_step()` method (objects saved by an older
#' version), so that recording never stops an analysis.
#'
#' @param obj A `ScIGMA_object`.
#' @param step Character. Name of the step (`reproducibility_steps()`).
#' @param params Named list of the parameters of the step.
#' @return `obj`, invisibly.
#' @noRd
record_analysis_step <- function(obj, step, params = list()) {
    if (is.environment(obj) && is.function(obj$record_step)) {
        obj$record_step(step, params)
    }
    invisible(obj)
}

#' Steps whose recorded parameters may not describe the current results
#'
#' @description
#' A step is stale when a step it depends on, directly or through other steps
#' (`reproducibility_upstream()`), was run again after it: its results were computed from inputs
#' that have changed since.
#'
#' @param analysis_params The `analysis_params` of a ScIGMA object (step = list(step, time, params)).
#' @param log The `analysis_log` (the order of the entries gives the order of the steps).
#' @return Named logical vector, one value per recorded step.
#' @noRd
reproducibility_stale <- function(analysis_params, log) {
    if (length(analysis_params) == 0L) {
        return(logical(0))
    }
    # Position in the log of the last run of each step
    last_run <- vapply(names(analysis_params), function(step) {
        hits <- which(vapply(log, function(entry) identical(entry$step, step), logical(1)))
        if (length(hits) == 0L) NA_integer_ else max(hits)
    }, integer(1))
    upstream <- reproducibility_upstream()
    ancestors <- function(step, seen = character(0)) {
        direct <- setdiff(upstream[[step]], seen)
        if (length(direct) == 0L) {
            return(seen)
        }
        for (parent in direct) {
            seen <- ancestors(parent, union(seen, parent))
        }
        seen
    }
    vapply(names(analysis_params), function(step) {
        before <- intersect(ancestors(step), names(last_run))
        any(!is.na(last_run[before]) & last_run[before] > last_run[[step]], na.rm = TRUE)
    }, logical(1))
}

#' Gates of the protein biplot as tables
#'
#' @param obj A `ScIGMA_object`.
#' @return A list: `gates` (one row per gate: id, name, parent, depth, axes, cell count) and
#'   `cells` (gate, barcode), or `NULL` when no gate was saved.
#' @noRd
reproducibility_gate_tables <- function(obj) {
    tree <- obj$protein_gating_tree
    if (length(tree) == 0L || length(tree$meta_list) == 0L) {
        return(NULL)
    }
    barcodes <- tree$barcodes_list
    if (is.null(barcodes)) {
        # Gates saved before the barcodes were kept: their indices are those of the current cells
        cells <- colnames(SummarizedExperiment::assay(obj$mae[["proteins"]], 1L))
        barcodes <- lapply(tree$gates_list, function(i) cells[i[i <= length(cells)]])
    }
    meta <- tree$meta_list
    value <- function(m, field, default = NA) if (is.null(m[[field]])) default else m[[field]]
    gates <- do.call(rbind, lapply(names(meta), function(id) {
        m <- meta[[id]]
        parent <- value(m, "parent")
        data.frame(
            gate_id = id,
            gate = value(m, "name"),
            parent = if (is.na(parent)) NA_character_ else value(meta[[parent]], "name"),
            depth = value(m, "depth"),
            x_marker = value(m, "x_marker", NA_character_),
            y_marker = value(m, "y_marker", NA_character_),
            log_x = value(m, "log_x"),
            log_y = value(m, "log_y"),
            assay = value(m, "assay", NA_character_),
            n_cells = length(barcodes[[id]]),
            stringsAsFactors = FALSE
        )
    }))
    cells <- do.call(rbind, lapply(names(meta), function(id) {
        if (length(barcodes[[id]]) == 0L) {
            return(NULL)
        }
        data.frame(gate = value(meta[[id]], "name"), barcode = barcodes[[id]], stringsAsFactors = FALSE)
    }))
    list(gates = gates, cells = cells)
}

#' Results of each cell, to check a reproduction against
#'
#' @param obj A `ScIGMA_object`.
#' @return A data frame (barcode, clones, protein cluster, UMAP coordinates), or `NULL`.
#' @noRd
reproducibility_cell_results <- function(obj) {
    if (is.null(obj$mae) || !"dna_variants" %in% names(obj$mae)) {
        return(NULL)
    }
    cells <- colnames(obj$mae[["dna_variants"]])
    out <- data.frame(barcode = cells, stringsAsFactors = FALSE)
    pick <- function(x) if (is.null(x)) rep(NA_character_, length(cells)) else as.character(x[cells])
    out$dna_clone <- pick(obj$dna.clones)
    out$native_clone <- pick(obj$dna.clones_pre_compass)
    if (!is.null(obj$cnv.active.clones)) {
        out$cnv_clone <- pick(obj$cnv.active.clones)
    }
    seurat <- obj$seurat_object
    if (!is.null(seurat)) {
        if ("seurat_clusters" %in% colnames(seurat@meta.data)) {
            out$protein_cluster <- as.character(seurat$seurat_clusters[match(cells, colnames(seurat))])
        }
        if (!is.null(seurat@reductions$umap)) {
            umap <- seurat@reductions$umap@cell.embeddings
            out$umap_1 <- umap[match(cells, rownames(umap)), 1L]
            out$umap_2 <- umap[match(cells, rownames(umap)), 2L]
        }
    }
    out
}

#' Numbers written as they read in the YAML file
#'
#' @description
#' Handler of `yaml::write_yaml()` for numbers (`handlers = list(numeric = ...)`): by default the
#' package keeps 7 significant digits, writes a file size 5.7694524e+07 and a cell count 1240.0.
#' Each finite value is written with up to 15 significant digits, in fixed notation unless the
#' exponent is below -4 or above 14 (C `%g`); NA, NaN and infinite values keep the default writing.
#' A vector that mixes whole and decimal numbers reads back as a list of integers and doubles.
#'
#' @param x A numeric vector.
#' @return A character vector of class `verbatim` (written unquoted), or `x`.
#' @noRd
yaml_plain_numbers <- function(x) {
    if (length(x) == 0L || !all(is.finite(x))) {
        return(x)
    }
    written <- trimws(formatC(x, digits = 15L, format = "g"))
    # YAML 1.1 reads an exponent without a decimal point (5e-15) as text: 5.0e-15
    structure(sub("^(-?[0-9]+)e", "\\1.0e", written), class = "verbatim")
}

#' Writes the files of the reproducibility archive into a folder
#'
#' @param obj A `ScIGMA_object`.
#' @param dir Folder to write into (created when missing).
#' @return The paths of the files written, invisibly.
#' @noRd
write_reproducibility_files <- function(obj, dir) {
    dir.create(dir, recursive = TRUE, showWarnings = FALSE)
    # Paths of the files written, in order, kept in an environment that put()
    # can update
    written <- new.env(parent = emptyenv())
    written$paths <- character(0)
    put <- function(name) {
        path <- file.path(dir, name)
        written$paths <- c(written$paths, path)
        path
    }
    params <- obj$analysis_params
    log <- obj$analysis_log
    stale <- reproducibility_stale(params, log)
    steps <- params[intersect(reproducibility_steps(), names(params))]
    steps <- lapply(names(steps), function(step) {
        entry <- steps[[step]]
        c(list(run_at = entry$time, stale = isTRUE(stale[[step]])), entry$params)
    })
    names(steps) <- intersect(reproducibility_steps(), names(params))
    compass_meta <- if (!is.null(obj$mae)) S4Vectors::metadata(obj$mae)$compass else NULL
    parameters <- list(
        scigma_version = as.character(utils::packageVersion("ScIGMA")),
        exported_at = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"),
        r_version = R.version.string,
        dataset = if (is.null(params$load)) NULL else params$load$params,
        steps = steps[setdiff(names(steps), "load")],
        seeds = obj$seed_log,
        compass_run = compass_meta[intersect(names(compass_meta), c("seed", "chains", "chain_length"))],
        options = list(
            ScIGMA.seed = getOption("ScIGMA.seed"),
            ScIGMA.min_affected_cells_pct = getOption("ScIGMA.min_affected_cells_pct")
        )
    )
    yaml::write_yaml(parameters, put("parameters.yml"), handlers = list(numeric = yaml_plain_numbers))

    history <- do.call(rbind, lapply(seq_along(log), function(i) {
        data.frame(
            order = i,
            time = log[[i]]$time,
            step = log[[i]]$step,
            parameters = as.character(jsonlite::toJSON(log[[i]]$params, auto_unbox = TRUE, null = "null")),
            stringsAsFactors = FALSE
        )
    }))
    if (!is.null(history)) {
        utils::write.csv(history, put("history.csv"), row.names = FALSE)
    }

    variants <- obj$variants.filtered
    if (!is.null(variants) && nrow(variants) > 0L) {
        keep <- intersect(c("variant_id", "gene", "protein", "cdna", "chrom", "pos", "variant_type", "gene_function", "clinvar", "cell_proportion"), names(variants))
        utils::write.csv(variants[, keep, drop = FALSE], put("selected_variants.csv"), row.names = FALSE)
    }
    if (!is.null(obj$dna_clone_names)) {
        utils::write.csv(obj$dna_clone_names, put("clone_names.csv"), row.names = FALSE)
    }
    gates <- reproducibility_gate_tables(obj)
    if (!is.null(gates)) {
        utils::write.csv(gates$gates, put("gates.csv"), row.names = FALSE)
        utils::write.csv(gates$cells, put("gate_cells.csv"), row.names = FALSE)
    }
    results <- reproducibility_cell_results(obj)
    if (!is.null(results)) {
        utils::write.csv(results, put("cell_results.csv"), row.names = FALSE)
    }
    file.copy(system.file("reproducibility", "reproduce.R", package = "ScIGMA"), put("reproduce.R"), overwrite = TRUE)
    writeLines(c(
        paste("ScIGMA", as.character(utils::packageVersion("ScIGMA"))),
        "",
        utils::capture.output(utils::sessionInfo())
    ), put("session_info.txt"))
    writeLines(reproducibility_readme(names(steps), stale), put("README.txt"))
    invisible(written$paths)
}

#' Text of the README of the archive
#' @noRd
reproducibility_readme <- function(steps, stale) {
    stale_steps <- names(stale)[stale]
    c(
        "ScIGMA reproducibility archive",
        "==============================",
        "",
        "Everything needed to redo this analysis outside the application, with the same version of ScIGMA.",
        "",
        "Files",
        "  parameters.yml       every parameter of the analysis: the file (name, MD5, size), the variant filters and",
        "                       annotation, the selected variants, COMPASS (chains, chain length, seed, sex), the copy",
        "                       number (filters, clones, reference clone), the protein normalization and PCA, the UMAP",
        "                       (markers, neighbours, minimum distance, seed), the clustering (resolution, seed,",
        "                       neighbour graph), the gates, and the seeds of every stochastic step",
        "  history.csv          every step run in the session, in order, with its time and parameters (JSON)",
        "  selected_variants.csv  the variants given to COMPASS",
        "  clone_names.csv      the name of each genotype signature (renamed clones included)",
        "  gates.csv            the gates: name, parent, axes (markers, log scales, assay) and cell count",
        "  gate_cells.csv       the cells (barcodes) of each gate",
        "  cell_results.csv     the results of each cell (clones, protein cluster, UMAP), to compare a reproduction with",
        "  reproduce.R          the script that redoes the analysis from the .h5 file and these files",
        "  session_info.txt     R and package versions",
        "",
        "Reproduce",
        "  Rscript reproduce.R <file.h5> [output folder]",
        "  The script checks the MD5 of the file and the version of ScIGMA, runs each recorded step with its",
        "  parameters and seeds, rebuilds the gates from gate_cells.csv (a gate is a set of cells drawn by hand)",
        "  and compares its clones and clusters with cell_results.csv.",
        "",
        paste("Steps recorded:", paste(steps, collapse = ", ")),
        if (length(stale_steps) > 0L) {
            paste0(
                "Warning: these steps were run before a step they depend on was run again, so their recorded parameters ",
                "may not describe the current results: ", paste(stale_steps, collapse = ", "), "."
            )
        } else {
            "Every recorded step was run after the steps it depends on."
        }
    )
}

#' Writes the reproducibility archive (ZIP) of an analysis
#'
#' @param obj A `ScIGMA_object`.
#' @param file Path of the ZIP file.
#' @return `file`, invisibly.
#' @noRd
write_reproducibility_bundle <- function(obj, file) {
    dir <- file.path(tempfile("scigma_reproducibility_"), "ScIGMA_reproducibility")
    on.exit(unlink(dirname(dir), recursive = TRUE), add = TRUE)
    written <- write_reproducibility_files(obj, dir)
    zip::zip(file, files = basename(written), root = dir)
    invisible(file)
}
