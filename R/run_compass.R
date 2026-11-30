# File: R/run_compass.R

#' @useDynLib ScIGMA, .registration = TRUE
#' @importFrom Rcpp sourceCpp
NULL

#' Execute COMPASS MCMC Phylogeny (In-Memory)
#'
#' @description
#' Direct interface to the ETHZ C++ COMPASS backend. Runs natively in R memory.
#' This function strictly requires Copy Number Alteration (CNA) data.
#'
#' @param locus_regions Integer vector. Maps each locus to a region index (0-based).
#' @param region_matrix Integer matrix. Region counts (regions x cells). Required.
#' @param output_prefix Character. Prefix for output tree and data.
#' @param chains Integer. Number of MCMC chains. The default, 1 chain of 1,800 steps, is
#'   the choice of the tuning of the validation (`reproducibility/validation/genotypes`).
#' @param chain_length Integer. Iterations per chain.
#' @param patient_sex Character. "female" or "male".
#' @param seed Integer or `NULL`. Seed of the MCMC chains: chain `i` uses its own
#'   generator seeded with `(seed, i)`, independent of R's RNG and of thread
#'   scheduling, so a run is reproducible for a given seed. `NULL` selects the
#'   default seed (see `scigma_seed()`).
#' @param progress_prefix Character or `NULL`. When given, each chain writes its
#'   progress in `<progress_prefix>_progress_<chain>.txt` (see
#'   `compass_job_progress()`); the report does not change the results.
#'
#' @return Named list of the output file paths, with the seed used in the
#'   attribute `seed`.
#' @noRd
run_compass_mcmc <- function(variant_matrices,
                            locus_regions,
                            region_matrix,
                            output_prefix = NULL,
                            locus_names,
                            locus_chromosomes,
                            region_names,
                            region_chromosomes,
                            cell_names = NULL,
                            chains = 1L,
                            chain_length = 1800L,
                            patient_sex = "female",
                            use_cna = TRUE,
                            seed = NULL,
                            progress_prefix = NULL) {
    # Automatic barcode extraction if not provided
    if (is.null(cell_names)) {
        cell_names <- colnames(variant_matrices$REF)
        if (is.null(cell_names)) stop("Matrices do not contain any column names (cells).")
    }

    seed <- scigma_seed(seed)
    scigma_log_seed("COMPASS", seed)

    if (is.null(output_prefix)) {
        output_prefix <- file.path(tempdir(), paste0("compass_", as.integer(Sys.time())))
        message("No output_prefix provided. Writing to temp directory: ", output_prefix)
    } else {
        dir.create(dirname(output_prefix), showWarnings = FALSE, recursive = TRUE)
    }

    if (length(region_matrix) == 0 || nrow(region_matrix) == 0) {
        stop("ScIGMA requires a valid CNA region matrix to run COMPASS.")
    }

    # Neutralize NAs
    variant_matrices$REF[is.na(variant_matrices$REF)] <- 0L
    variant_matrices$ALT[is.na(variant_matrices$ALT)] <- 0L
    variant_matrices$GT[is.na(variant_matrices$GT)] <- 0L

    message("Initializing COMPASS C++ backend (In-Memory)...")

    execution_status <- tryCatch(
        {
            run_compass_inference_cpp(
                ref_counts = variant_matrices$REF,
                alt_counts = variant_matrices$ALT,
                genotypes = variant_matrices$GT,
                locus_region_mapping = as.integer(locus_regions),
                region_counts = region_matrix,
                locus_names = as.character(locus_names),
                locus_chromosomes = as.character(locus_chromosomes),
                region_names = as.character(region_names),
                region_chromosomes = as.character(region_chromosomes),
                cell_names = as.character(cell_names),
                output_prefix = output_prefix,
                n_chains = as.integer(chains),
                chain_length = as.integer(chain_length),
                use_cna = use_cna,
                sex = patient_sex,
                seed = seed,
                progress_prefix = if (is.null(progress_prefix)) "" else progress_prefix
            )
        },
        error = function(e) {
            stop(sprintf("Fatal C++ execution: %s", e$message))
        }
    )

    output_files <- list(
        tree_dot           = paste0(output_prefix, "_tree.gv"),
        tree_json          = paste0(output_prefix, "_tree.json"),
        cell_assignments   = paste0(output_prefix, "_cellAssignments.tsv"),
        cell_probabilities = paste0(output_prefix, "_cellAssignmentProbs.tsv"),
        nodes_genotypes    = paste0(output_prefix, "_nodes_genotypes.tsv"),
        chain_scores       = paste0(output_prefix, "_chain_scores.tsv")
    )

    if (use_cna) {
        cna_file <- paste0(output_prefix, "_nodes_copynumbers.tsv")
        if (file.exists(cna_file)) {
            output_files$nodes_copynumbers <- cna_file
        } else {
            message(" COMPASS ignored CNA inference (unable to estimate region weights, potentially due to lack of cells at the 'wild-type' root). Final tree relies solely on SNVs.")
        }
    }

    missing_files <- !file.exists(unlist(output_files))
    if (any(missing_files)) {
        warning("Execution finished, but some expected files are missing from disk.")
    }

    attr(output_files, "seed") <- seed
    return(output_files)
}
