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
#' @importFrom rhdf5 h5read
#' @noRd
.h5read_char <- function(filepath, path, default = character()) {
    out <- tryCatch(
        {
            # 64-bit integers are read as doubles (exact up to 2^53): rhdf5
            # converts them to 32-bit integers by default, which turns every
            # value >= 2^31 into NA with a warning.
            v <- rhdf5::h5read(filepath, path, bit64conversion = "double")
            if (is.null(v)) default else .as_character_exact(v)
        },
        error = function(e) default
    )
    out
}


#' Convert to character without scientific notation for whole numbers
#'
#' `as.character(100000)` is `"1e+05"`: identifiers and positions stored as
#' 64-bit integers, which are now read as doubles, must keep their digits.
#' Integers, strings and factors are converted as before.
#'
#' @param v Atomic vector or factor.
#' @return A character vector.
#' @noRd
.as_character_exact <- function(v) {
    out <- as.character(v)
    if (is.double(v)) {
        whole <- !is.na(v) & is.finite(v) & v == trunc(v)
        if (any(whole)) {
            out[whole] <- format(v[whole], scientific = FALSE, trim = TRUE)
        }
    }
    out
}


#' Check if a path exists in an HDF5 file
#'
#' This helper function tests whether a given path (dataset or group)
#' exists within an HDF5 file. It safely opens the file, checks for
#' the path, and closes the file afterwards. The file is opened read-only:
#' the default mode of `rhdf5::H5Fopen()` is read-write, which fails on a file
#' that the user may not write (read-only permissions, shared storage).
#'
#' @param filepath Character string. Path to the HDF5 file.
#' @param path Character string. Path to the dataset or group inside the HDF5 file.
#'
#' @return Logical value: \code{TRUE} if the path exists, \code{FALSE} otherwise.
#'
#' @importFrom rhdf5 H5Fopen H5Fclose H5Lexists
#' @noRd
.h5_has_path <- function(filepath, path) {
    fid <- rhdf5::H5Fopen(filepath, flags = "H5F_ACC_RDONLY")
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
#' @importFrom HDF5Array HDF5Array
#' @noRd
.h5_delayed <- function(filepath, path) {
    if (!.h5_has_path(filepath, path)) {
        stop(sprintf("Dataset not found: %s", path))
    }
    tryCatch(
        {
            HDF5Array::HDF5Array(filepath, path)
        },
        error = function(e) {
            .h5_read_in_memory(filepath, path, reason = conditionMessage(e))
        }
    )
}


#' Read a matrix that HDF5Array cannot read lazily
#'
#' @description
#' Used when `HDF5Array::HDF5Array()` rejects the HDF5 type of a dataset, which
#' happens for booleans written by h5py (HDF5 enumerations, FALSE/TRUE): the
#' dataset is read into memory with rhdf5. Booleans become a logical matrix;
#' other types keep the type given by rhdf5 (64-bit integers as doubles).
#'
#' @param filepath Path to the HDF5 file.
#' @param path Path of the dataset inside the file.
#' @param reason Message of the error of `HDF5Array::HDF5Array()`.
#' @return A `DelayedArray` wrapping the in-memory matrix.
#' @noRd
.h5_read_in_memory <- function(filepath, path, reason) {
    size_label <- tryCatch(
        {
            listing <- rhdf5::h5ls(filepath, datasetinfo = TRUE)
            full_path <- gsub("//", "/", paste0(listing$group, "/", listing$name))
            dims <- as.numeric(strsplit(listing$dim[full_path == path], " x ")[[1]])
            sprintf("about %.0f MB", prod(dims) * 4 / 1024^2)
        },
        error = function(e) "size unknown"
    )
    message(
        "[ScIGMA] ",
        path,
        " is stored in an HDF5 type that HDF5Array cannot read lazily (",
        sub("\\. .*$", "", gsub("\\s+", " ", reason)), # first sentence only
        "): reading it into memory with rhdf5 (",
        size_label,
        ")."
    )
    tryCatch(
        {
            h5 <- rhdf5::h5read(filepath, path, bit64conversion = "double")
            dims <- dim(h5)
            if (is.null(dims) || length(dims) != 2L) {
                stop("expected a matrix, got ", length(dims), " dimension(s)")
            }
            if (is.factor(h5)) {
                # HDF5 boolean (enumeration): rhdf5 returns a factor
                labels <- tolower(levels(h5))
                true_labels <- c("true", "t", "1", "yes")
                false_labels <- c("false", "f", "0", "no")
                unknown <- setdiff(labels, c(true_labels, false_labels))
                if (length(unknown) > 0L) {
                    stop(
                        "unrecognised enumeration labels: ",
                        paste(unknown, collapse = ", ")
                    )
                }
                h5 <- (labels %in% true_labels)[as.integer(h5)]
                dim(h5) <- dims
            }
            if (anyNA(h5)) {
                warning(
                    path,
                    ": ",
                    sum(is.na(h5)),
                    " missing value(s) after reading with rhdf5.",
                    call. = FALSE
                )
            }
            DelayedArray::DelayedArray(h5)
        },
        error = function(e) {
            stop(
                "Failed to read dataset: ",
                path,
                "\n",
                conditionMessage(e),
                call. = FALSE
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
            # 64-bit integers as doubles: n_bases_* counters exceed 2^31
            val <- rhdf5::h5read(
                file,
                paste0(group_path, "/", nm),
                bit64conversion = "double"
            )
            if (length(val) == 1L) {
                val <- as.vector(val)
            }
            val
        }),
        ds$name
    )
    out
}


#' Read a Tapestri HDF5 file
#'
#' @description
#' Reads the single-cell DNA and protein data of a Mission Bio Tapestri `.h5`
#' file into a `ScIGMA_object`: the genotypes of the variants and their read
#' depth, quality and allele frequency, the read counts of the amplicons, the
#' protein read counts and, when the file has them, the empty droplets that DSB
#' uses as background. The matrices are read lazily from the file (HDF5-backed).
#' The strings are cleaned when the variants are filtered, see
#' [filter_annotate_variants()].
#'
#' @details
#' The experiments of `obj$mae` are `dna_variants` (variants x cells, the assays
#' `gt`, `dp`, `gq`, `vaf` and the Tapestri filter mask), `amplicons` (amplicons x
#' cells, `counts`) and, with `omic_type = "DNA+protein"`, `proteins` (antibodies
#' x cells, `counts`). The empty droplets and the genome build are kept in
#' `S4Vectors::metadata(obj$mae)`.
#'
#' The reading of the file (the HDF5 paths of the assays, the two omic types and
#' the labels of the protein normalization) is adapted from `readHdf5()` of the
#' optima package (Pei, Griffard et al., Bioinformatics 2023,
#' doi:10.1093/bioinformatics/btad611; MIT licence, see the file COPYRIGHTS).
#' ScIGMA reads the matrices lazily into a `MultiAssayExperiment` and adds the
#' empty droplets.
#'
#' @param filepath Path of the `.h5` file.
#' @param sample_name Name of the sample, kept in the object.
#' @param omic_type `"DNA+protein"` (default) or `"DNA"` to skip the proteins.
#' @param block.size Size in bytes of the blocks in which the lazy matrices are
#'   processed (`DelayedArray.block.size`).
#' @return A `ScIGMA_object`, see [ScIGMA_object].
#' @examples
#' example_file <- system.file("extdata", "ScIGMA_example.h5", package = "ScIGMA")
#' obj <- read_tapestri_h5(example_file, sample_name = "example")
#' obj$mae
#' @export
read_tapestri_h5 <- function(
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
