# ScIGMA - HDF5-backed (DelayedArray/HDF5Array)
# ----------------------------------------------------
# Dependencies:
#   - BiocManager::install(c("DelayedArray", "HDF5Array", "BiocParallel", "rhdf5"))

# ----------------------------------------------------
# HDF5 helpers
# ----------------------------------------------------
#' Safely read a 1-D character dataset from an HDF5 file
#'
#' This helper function attempts to read a one-dimensional dataset
#' (strings or integers) from an HDF5 file. The result is always
#' returned as a character vector. If the specified dataset does not
#' exist or an error occurs, a default value is returned instead.
#'
#' @param filepath Character string. Path to the HDF5 file.
#' @param path Character string. Internal path to the dataset within the HDF5 file.
#' @param default Character vector. Value to return if the dataset is missing
#'   or cannot be read. Defaults to an empty character vector.
#'
#' @return A character vector with the dataset values, or \code{default}
#'   if the dataset is not found or cannot be read.
#'
#' @examples
#' \donttest{
#' # Suppose "sample_names" is stored under /metadata in file.h5
#' .h5read_char("file.h5", "/metadata/sample_names")
#'
#' # Return a default value if the dataset does not exist
#' .h5read_char("file.h5", "/invalid/path", default = "unknown")
#' }
#'
#' @importFrom rhdf5 h5read
#' @keywords internal
.h5read_char <- function(filepath, path, default = character()) {
    out <- tryCatch(
        {
            v <- rhdf5::h5read(filepath, path)
            if (is.null(v)) default else as.character(v)
        },
        error = function(e) default
    )
    out
}


#' Check if a path exists in an HDF5 file
#'
#' This helper function tests whether a given path (dataset or group)
#' exists within an HDF5 file. It safely opens the file, checks for
#' the path, and closes the file afterwards.
#'
#' @param filepath Character string. Path to the HDF5 file.
#' @param path Character string. Path to the dataset or group inside the HDF5 file.
#'
#' @return Logical value: \code{TRUE} if the path exists, \code{FALSE} otherwise.
#'
#' @examples
#' \donttest{
#' # Check if a dataset exists inside the file
#' .h5_has_path("file.h5", "/assays/dna_variants/layers/AF")
#' }
#'
#' @importFrom rhdf5 H5Fopen H5Fclose H5Lexists
#' @keywords internal
.h5_has_path <- function(filepath, path) {
    fid <- rhdf5::H5Fopen(filepath)
    on.exit(rhdf5::H5Fclose(fid), add = TRUE)
    rhdf5::H5Lexists(fid, path)
}


#' Create a DelayedArray reference to an HDF5 dataset
#'
#' This helper function constructs an \code{HDF5Array} (a DelayedArray
#' backed by an HDF5 dataset) pointing to a specified dataset inside an HDF5 file.
#' If the dataset does not exist, an explicit error is raised.
#'
#' @param filepath Character string. Path to the HDF5 file.
#' @param path Character string. Path to the dataset within the HDF5 file.
#'
#' @return An \code{HDF5Array} object representing the dataset. This object is
#'   a DelayedArray and enables block-processed, out-of-memory operations
#'   without loading the full dataset into RAM.
#'
#' @examples
#' \dontrun{
#' # Access a dataset of variant allele frequencies
#' vaf <- .h5_delayed("file.h5", "/assays/dna_variants/layers/AF")
#' dim(vaf)
#' }
#'
#' @importFrom HDF5Array HDF5Array
#' @keywords internal
.h5_delayed <- function(filepath, path) {
    if (!.h5_has_path(filepath, path)) {
        stop(sprintf("Dataset not found: %s", path))
    }
    tryCatch(
        {
            HDF5Array::HDF5Array(filepath, path)
        },
        error = function(e) {
            message(
                "Error accessing dataset: ",
                path,
                "\n",
                conditionMessage(e),
                "\n",
                "Trying another method ,\nThis may be longer ..."
            )
            tryCatch(
                {
                    h5 <- rhdf5::h5read(filepath, path)
                    # Matrix transformed to a vector, we need to restore dimensions
                    tmp <- as.logical(h5)
                    dim(tmp) <- dim(h5)
                    DelayedArray::DelayedArray(tmp)
                },
                error = function(e) {
                    stop(
                        "Failed to read dataset: ",
                        path,
                        "\n",
                        conditionMessage(e)
                    )
                }
            )
        }
    )
}


#' Read all datasets directly under an HDF5 group
#'
#' Lists the contents of a given group in an HDF5 file and returns a
#' named list of datasets found directly under that group (no recursion).
#' Each dataset is read with `rhdf5::h5read()`. Length-1 datasets are
#' coerced to a simple vector.
#'
#' @param file Character string. Path to the HDF5 file.
#' @param group_path Character string. Absolute path to the group inside the HDF5 file.
#' @return A named list where each element corresponds to a dataset under `group_path`.
#' @keywords internal
.h5_read_metadata_group <- function(file, group_path) {
    # List all entries in the HDF5 file
    all <- rhdf5::h5ls(file, recursive = TRUE, datasetinfo = FALSE)

    # Keep only direct children of the target group
    ls <- subset(all, group == group_path)
    if (nrow(ls) == 0L) {
        stop("Group not found or empty: ", group_path)
    }

    # Keep datasets only
    ds <- subset(ls, otype == "H5I_DATASET")
    if (nrow(ds) == 0L) {
        stop("No datasets under: ", group_path)
    }

    # Read each dataset and return a named list
    out <- setNames(
        lapply(ds$name, function(nm) {
            val <- rhdf5::h5read(file, paste0(group_path, "/", nm))
            if (length(val) == 1L) {
                val <- as.vector(val)
            }
            val
        }),
        ds$name
    )
    out
}


loadH5_HDF5_biocond <- function(
    filepath,
    sample_name,
    omic_type = c("DNA+protein", "DNA"),
    block.size = 100e6
) {
    omic_type <- match.arg(omic_type)
    stopifnot(file.exists(filepath))

    options(DelayedArray.block.size = block.size)

    if (omic_type == "DNA+protein") {
        proteins <- .h5read_char(filepath, "/assays/protein_read_counts/ca/id")

        protein_mtx <- .h5_delayed(
            filepath,
            "/assays/protein_read_counts/layers/read_counts"
        )

        if (.h5_has_path(filepath, "/assays/dna_read_counts/ra/label")) {
            protein_samples <- "/assays/protein_read_counts/ra/label"
        } else {
            protein_samples <- "/assays/protein_read_counts/ra/sample_name"
        }
        protein_id_path <- "/assays/protein_read_counts/ra/barcode"
        protein_barcodes <- .h5read_char(filepath, protein_id_path)
        pr_ra_names <- .h5read_char(filepath, protein_samples)

        if (length(proteins) > 0 && length(protein_barcodes) > 0) {
            dimnames(protein_mtx) <- list(proteins, protein_barcodes)
        }

        protein.normalize.method <- "unnormalized"
        protein.cells <- setNames(pr_ra_names, nm = protein_barcodes)

        # ====== ADDED FOR DSB (Extraction of Empty Drops) ======
        empty_drops_mtx <- NULL
        raw_prot_path <- "/all_barcodes/protein_read_counts/layers/read_counts"
        raw_bc_path <- "/all_barcodes/protein_read_counts/ra/barcode"

        if (
            .h5_has_path(filepath, raw_prot_path) &&
                .h5_has_path(filepath, raw_bc_path)
        ) {
            message(
                "[ScIGMA] Extraction of the empty drops matrix for DSB..."
            )
            raw_protein_mtx <- .h5_delayed(filepath, raw_prot_path)
            raw_protein_barcodes <- .h5read_char(filepath, raw_bc_path)

            if (
                length(proteins) == dim(raw_protein_mtx)[1] &&
                    length(raw_protein_barcodes) == dim(raw_protein_mtx)[2]
            ) {
                dimnames(raw_protein_mtx) <- list(
                    proteins,
                    raw_protein_barcodes
                )
                empty_barcodes <- setdiff(
                    raw_protein_barcodes,
                    protein_barcodes
                )
                empty_drops_mtx <- raw_protein_mtx[,
                    empty_barcodes,
                    drop = FALSE
                ]
            } else if (
                length(proteins) == dim(raw_protein_mtx)[2] &&
                    length(raw_protein_barcodes) == dim(raw_protein_mtx)[1]
            ) {
                dimnames(raw_protein_mtx) <- list(
                    raw_protein_barcodes,
                    proteins
                )
                empty_barcodes <- setdiff(
                    raw_protein_barcodes,
                    protein_barcodes
                )
                empty_drops_mtx <- t(raw_protein_mtx[
                    empty_barcodes,
                    ,
                    drop = FALSE
                ])
            }

            # print removed
        }
    } else {
        message("DNA only: skip protein matrix")
        proteins <- "non-protein"
        protein.normalize.method <- "non-protein"
        protein_mtx <- NULL
        protein.cells <- character()
        empty_drops_mtx <- NULL
    }

    # ---- Check if label information exists ----
    ## dna_read_counts
    if (.h5_has_path(filepath, "/assays/dna_read_counts/ra/label")) {
        dna_read_count_samples <- "/assays/dna_read_counts/ra/label"
    } else {
        dna_read_count_samples <- "/assays/dna_read_counts/ra/sample_name"
    }

    amp_sample_ids <- .h5read_char(
        filepath,
        "/assays/dna_read_counts/ra/barcode"
    ) # Sample barcode
    amp_ca_ids <- .h5read_char(filepath, "/assays/dna_read_counts/ca/id") # Amplicon ids
    amp_sample_names <- setNames(
        amp_sample_ids,
        nm = .h5read_char(filepath, dna_read_count_samples)
    ) # Samples human readable names

    ## dna_variants
    if (.h5_has_path(filepath, "/assays/dna_variants/ra/label")) {
        dna_variants_samples <- "/assays/dna_variants/ra/label"
    } else {
        dna_variants_samples <- "/assays/dna_variants/ra/sample_name"
    }
    dna_sample_name <- .h5read_char(filepath, dna_variants_samples)
    dna_sample_ids <- .h5read_char(filepath, "/assays/dna_variants/ra/barcode")
    dna_id <- .h5read_char(filepath, "/assays/dna_variants/ca/id")

    # Tapestri often stores in Cells x Variants. t() transposes to Variants x Cells.

    vaf_mtx <- .h5_delayed(filepath, "/assays/dna_variants/layers/AF")
    if (length(dna_id) > 0 && length(dna_sample_ids) > 0) {
        dimnames(vaf_mtx) <- list(dna_id, dna_sample_ids)
    }

    gt_mtx <- .h5_delayed(filepath, "/assays/dna_variants/layers/NGT")
    if (length(dna_id) > 0 && length(dna_sample_ids) > 0) {
        dimnames(gt_mtx) <- list(dna_id, dna_sample_ids)
    }

    dp_mtx <- .h5_delayed(filepath, "/assays/dna_variants/layers/DP")
    if (length(dna_id) > 0 && length(dna_sample_ids) > 0) {
        dimnames(dp_mtx) <- list(dna_id, dna_sample_ids)
    }

    gq_mtx <- .h5_delayed(filepath, "/assays/dna_variants/layers/GQ")
    if (length(dna_id) > 0 && length(dna_sample_ids) > 0) {
        dimnames(gq_mtx) <- list(dna_id, dna_sample_ids)
    }

    variant_filter_mask <- .h5_delayed(
        filepath,
        "/assays/dna_variants/layers/FILTER_MASK"
    )
    if (length(dna_id) > 0 && length(dna_sample_ids) > 0) {
        dimnames(variant_filter_mask) <- list(dna_id, dna_sample_ids)
    }

    amp_mtx <- .h5_delayed(
        filepath,
        "/assays/dna_read_counts/layers/read_counts"
    )
    if (length(amp_ca_ids) > 0 && length(amp_sample_ids) > 0) {
        dimnames(amp_mtx) <- list(amp_ca_ids, amp_sample_ids)
    }

    expected_dim <- c(length(dna_id), length(dna_sample_ids))
    raw_assays <- list(
        vaf = vaf_mtx,
        gt = gt_mtx,
        dp = dp_mtx,
        gq = gq_mtx,
        variant_filter_mask = variant_filter_mask
    )

    assays_list <- Filter(
        function(x) {
            !is.null(x) &&
                dim(x)[1] == expected_dim[1] &&
                dim(x)[2] == expected_dim[2]
        },
        raw_assays
    )

    if (length(assays_list) == 0) {
        stop("Critical failure: DNA assays dimension mismatch.")
    }

    safe_read_col_biocond <- function(path) {
        val <- .h5read_char(filepath, path)
        if (length(val) == 0) {
            return(rep(NA, length(dna_id)))
        }
        val
    }

    dna_id_table <- data.frame(
        dna_id = dna_id,
        amplicon = safe_read_col_biocond("/assays/dna_variants/ca/amplicon"),
        chrom = safe_read_col_biocond("/assays/dna_variants/ca/CHROM"),
        pos = safe_read_col_biocond("/assays/dna_variants/ca/POS"),
        ado_gt_cells = safe_read_col_biocond(
            "/assays/dna_variants/ca/ado_gt_cells"
        ),
        ado_rate = safe_read_col_biocond("/assays/dna_variants/ca/ado_rate"),
        filtered = safe_read_col_biocond("/assays/dna_variants/ca/filtered"),
        row.names = dna_id
    )

    dna_cell_table <- S4Vectors::DataFrame(
        dna_barcode = .h5read_char(filepath, "/assays/dna_variants/ra/barcode"),
        dna_filtered = .h5read_char(
            filepath,
            "/assays/dna_variants/ra/filtered"
        ),
        dna_sample_name = dna_sample_name, # FIX : Uses the variable extracted from H5, not the global argument
        row.names = dna_sample_ids
    )

    cnv_id_table <- S4Vectors::DataFrame(
        dna_id = amp_ca_ids,
        chrom = .h5read_char(filepath, "/assays/dna_read_counts/ca/CHROM"),
        start_pos = as.numeric(.h5read_char(
            filepath,
            "/assays/dna_read_counts/ca/start_pos"
        )),
        end_pos = as.numeric(.h5read_char(
            filepath,
            "/assays/dna_read_counts/ca/end_pos"
        )),
        row.names = amp_ca_ids
    )

    genome_v <- .h5read_char(
        filepath,
        "/assays/dna_read_counts/metadata/genome_version"
    )
    if (length(genome_v) == 0) {
        genome_v <- "hg19"
    }

    # One gene per amplicon, resolved once here and read by every consumer
    gene_annotation <- resolve_amplicon_genes(
        as.data.frame(cnv_id_table),
        build = genome_v
    )
    for (col in c("symbol", "gene_source", "n_genes_overlapping", "genes_all")) {
        cnv_id_table[[col]] <- gene_annotation[[col]]
    }

    dna_variant_metadata <- .h5_read_metadata_group(
        filepath,
        "/assays/dna_variants/metadata"
    )
    dna_read_counts_metadata <- .h5_read_metadata_group(
        filepath,
        "/assays/dna_read_counts/metadata"
    )

    if (
        omic_type == "DNA+protein" &&
            .h5_has_path(filepath, "/assays/protein_read_counts/metadata")
    ) {
        protein_read_counts_metadata <- .h5_read_metadata_group(
            filepath,
            "/assays/protein_read_counts/metadata"
        )
    } else {
        protein_read_counts_metadata <- list()
    }

    # ---- 4. Assemblage BioConductor ----
    sce_variants <- SingleCellExperiment::SingleCellExperiment(
        assays = assays_list,
        rowData = dna_id_table
    )

    experiment_list <- list(dna_variants = sce_variants)

    if (!is.null(amp_mtx)) {
        experiment_list$amplicons <- SummarizedExperiment::SummarizedExperiment(
            assays = list(counts = amp_mtx),
            rowData = cnv_id_table
        )
    }

    if (
        omic_type == "DNA+protein" &&
            exists("protein_mtx") &&
            !is.null(protein_mtx)
    ) {
        experiment_list$proteins <- SummarizedExperiment::SummarizedExperiment(
            assays = list(counts = protein_mtx)
        )
    }

    mae_main <- MultiAssayExperiment::MultiAssayExperiment(
        experiments = experiment_list,
        colData = dna_cell_table,
        metadata = list(
            name = sample_name,
            variant_filter = "unfiltered",
            genome_version = genome_v,
            dna_variant_meta = dna_variant_metadata, # RE-ADDED
            dna_read_counts_meta = dna_read_counts_metadata, # RE-ADDED
            protein_meta = protein_read_counts_metadata, # RE-ADDED
            empty_drops_mtx = empty_drops_mtx
        )
    )
    # ---- 6. R6 Instantiation ----
    ScIGMA_object$new(
        mae = mae_main,
        backing_files = list(original = filepath),
        filetype = omic_type
    )
}

#' Sanitize MAE string metadata to remove Windows carriage returns and whitespaces
#'
#' @param mae MultiAssayExperiment object
#' @return Sanitized MultiAssayExperiment
#' @noRd
sanitize_mae_strings <- function(mae) {
    clean_char_vector <- function(x) {
        if (is.character(x)) {
            return(trimws(gsub("\r", "", x), whitespace = "[\\h\\v]"))
        }
        return(x)
    }

    clean_df <- function(df) {
        if (is.null(df) || nrow(df) == 0) {
            return(df)
        }

        # Cleaning column contents
        df[] <- lapply(df, clean_char_vector)

        # Cleaning indices
        if (!is.null(rownames(df))) {
            rownames(df) <- clean_char_vector(rownames(df))
        }
        if (!is.null(colnames(df))) {
            colnames(df) <- clean_char_vector(colnames(df))
        }

        return(df)
    }

    message("Sanitizing MAE object (Removing \\r and phantom whitespaces)...")

    SummarizedExperiment::colData(
        mae
    ) <- clean_df(as.data.frame(SummarizedExperiment::colData(mae)))

    for (exp_name in names(mae)) {
        se <- mae[[exp_name]]

        SummarizedExperiment::rowData(
            se
        ) <- clean_df(as.data.frame(SummarizedExperiment::rowData(se)))

        rownames(se) <- clean_char_vector(rownames(se))
        colnames(se) <- clean_char_vector(colnames(se))

        mae[[exp_name]] <- se
    }

    return(mae)
}

#' Sanitize protein marker names for Seurat compatibility
#'
#' @description Normalizes raw protein names by converting Greek characters
#'   and HTML entities into their Latin equivalents via C-level vectorization.
#'
#' @param marker_names Character vector. Raw protein marker names.
#'
#' @return Character vector of sanitized alphanumeric names.
#'
#' @importFrom stringr str_replace_all
#' @noRd
sanitize_protein_markers <- function(marker_names) {
    greek_map <- c(
        "\u03B1" = "alpha",
        "\u0391" = "Alpha",
        "&#945;" = "alpha",
        "&#913;" = "Alpha",
        "&alpha;" = "alpha",
        "\u03B2" = "beta",
        "\u0392" = "Beta",
        "&#946;" = "beta",
        "&#914;" = "Beta",
        "&beta;" = "beta",
        "\u03B3" = "gamma",
        "\u0393" = "Gamma",
        "&#947;" = "gamma",
        "&#915;" = "Gamma",
        "&gamma;" = "gamma",
        "\u03B4" = "delta",
        "\u0394" = "Delta",
        "&#948;" = "delta",
        "&#916;" = "Delta",
        "&delta;" = "delta",
        "\u03B5" = "epsilon",
        "\u0395" = "Epsilon",
        "&#949;" = "epsilon",
        "&#917;" = "Epsilon",
        "&epsilon;" = "epsilon",
        "\u03BA" = "kappa",
        "\u039A" = "Kappa",
        "&#954;" = "kappa",
        "&#922;" = "Kappa",
        "&kappa;" = "kappa",
        "\u03BC" = "mu",
        "\u039C" = "Mu",
        "&#956;" = "mu",
        "&#924;" = "Mu",
        "&mu;" = "mu"
    )

    # Pipeline: Tidyverse standard, strictly avoiding for loops
    clean_names <- marker_names |>
        stringr::str_replace_all(greek_map) |>
        stringr::str_replace_all("[ /\\-]", "_") |>
        stringr::str_replace_all("[^a-zA-Z0-9_]", "") |>
        stringr::str_replace_all("_", "-")

    return(clean_names)
}
