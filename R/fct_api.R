#' Error signalled when the Ensembl VEP service cannot be used
#'
#' Network failure, timeout, or HTTP error after the retries. Classed so that
#' callers can tell it from an error of their own code.
#'
#' @param message Character. What happened.
#' @noRd
scigma_vep_error <- function(message) {
    condition <- errorCondition(
        sprintf("Ensembl VEP request failed: %s", message),
        class = "scigma_vep_unavailable",
        call = NULL
    )
    stop(condition)
}

#' POST one batch of HGVS notations to the Ensembl VEP REST service
#'
#' The request has a timeout (a server that accepts the connection and never
#' answers used to block the session indefinitely) and is retried on network
#' errors, HTTP 429 and 5xx; 400 and 404 mean a problem with the request itself
#' and are not retried.
#'
#' @param url Character. Full URL of the endpoint.
#' @param hgvs_notations Character vector. HGVS notations of this batch.
#' @param timeout Numeric. Seconds before the request is given up.
#' @return The parsed JSON (a data frame with list columns).
#' @noRd
vep_post_batch <- function(url, hgvs_notations, timeout = 60) {
    body_json <- jsonlite::toJSON(
        list(hgvs_notations = hgvs_notations),
        auto_unbox = TRUE
    )
    response <- tryCatch(
        httr::RETRY(
            "POST",
            url = url,
            httr::content_type("application/json"),
            httr::accept("application/json"),
            httr::timeout(timeout),
            body = body_json,
            times = 3,
            pause_base = 2,
            pause_cap = 30,
            terminate_on = c(400, 404),
            quiet = TRUE
        ),
        error = function(e) scigma_vep_error(conditionMessage(e))
    )
    if (httr::status_code(response) != 200) {
        scigma_vep_error(sprintf(
            "HTTP %s: %s",
            httr::status_code(response),
            httr::content(response, "text")
        ))
    }
    httr::content(response, "parsed", simplifyVector = TRUE)
}

#' Fetch Clinical VEP Annotations
#'
#' @param custom_variant_vector Character vector of variants (e.g. "chr1-115256669-G-A")
#' @param genome_build Genome build, default "grch37"
#' @param batch_size Integer. Variants per request. The Ensembl REST wiki
#'   recommends batches of up to 1000 for VEP; 200 is a conservative default.
#' @param timeout Numeric. Seconds before one request is given up.
#' @return A tibble with annotations
#' @noRd
fetch_clinical_vep_annotations <- function(
    custom_variant_vector,
    genome_build = "grch37",
    batch_size = 200L,
    timeout = 60
) {
    # Dictionary translation (3-letter -> 1-letter clinical)
    aa_map <- c(
        "Ala" = "A",
        "Arg" = "R",
        "Asn" = "N",
        "Asp" = "D",
        "Cys" = "C",
        "Gln" = "Q",
        "Glu" = "E",
        "Gly" = "G",
        "His" = "H",
        "Ile" = "I",
        "Leu" = "L",
        "Lys" = "K",
        "Met" = "M",
        "Phe" = "F",
        "Pro" = "P",
        "Ser" = "S",
        "Thr" = "T",
        "Trp" = "W",
        "Tyr" = "Y",
        "Val" = "V",
        "Ter" = "*"
    )

    # 1. Parsing HGVS Input (Robust parsing for MAE native ids like 'chr1:115256669:G/A')
    hgvs_queries <- custom_variant_vector %>%
        as.character() %>%
        chartr(":/", "--", .) %>%
        stringr::str_remove("^chr") %>%
        stringr::str_split("-") %>%
        purrr::map_chr(~ paste0(.x[1], ":g.", .x[2], .x[3], ">", .x[4]))

    # 2. Configuration Endpoint
    server <- if (genome_build == "grch37") {
        "https://grch37.rest.ensembl.org"
    } else {
        "https://rest.ensembl.org"
    }
    endpoint <- "/vep/human/hgvs?refseq=1&hgvs=1&variant_class=1&canonical=1&phenotypes=1"

    # 3. Batch requests
    batch_id <- ceiling(seq_along(hgvs_queries) / batch_size)
    raw_batches <- lapply(
        split(hgvs_queries, batch_id),
        function(batch) {
            vep_post_batch(paste0(server, endpoint), batch, timeout = timeout)
        }
    )

    # 4. Flattening and initial filtering
    raw_data <- dplyr::bind_rows(raw_batches)

    annotation_table <- raw_data %>%
        tibble::as_tibble() %>%
        tidyr::unnest(
            transcript_consequences,
            keep_empty = TRUE,
            names_repair = "unique"
        ) %>%
        dplyr::filter(canonical == 1)

    expected_cols <- c("hgvsc", "hgvsp")
    for (col in expected_cols) {
        if (!col %in% names(annotation_table)) {
            annotation_table[[col]] <- NA_character_
        }
    }

    if (!"colocated_variants" %in% names(annotation_table)) {
        annotation_table$colocated_variants <- list(NULL)
    }

    # 5. Data engineering and 1-letter mapping
    annotation_table <- annotation_table %>%
        dplyr::mutate(
            consequence_terms = purrr::map_chr(
                consequence_terms,
                ~ if (length(.x) > 0) .x[1] else NA_character_
            ),
            cDNA = dplyr::if_else(
                !is.na(hgvsc),
                stringr::str_extract(hgvsc, "c\\..+"),
                NA_character_
            ),
            extracted_p = stringr::str_extract(hgvsp, "p\\..+"),
            extracted_p = stringr::str_replace_all(extracted_p, "%3D", "="),
            extracted_p = stringr::str_replace_all(extracted_p, aa_map),
            PROTEIN = dplyr::case_when(
                is.na(extracted_p) ~ NA_character_,
                is.na(gene_symbol) ~ extracted_p,
                TRUE ~ paste0(gene_symbol, ":", extracted_p)
            ),
            original_variant = custom_variant_vector[match(
                input,
                hgvs_queries
            )],
            CLINVAR = purrr::map2_chr(
                colocated_variants,
                original_variant,
                ~ {
                    if (is.null(.x) || !is.data.frame(.x)) {
                        return(NA_character_)
                    }

                    alt_allele <- stringr::str_extract(.y, "[^/]+$")

                    if ("clin_sig_allele" %in% names(.x)) {
                        pattern <- paste0("\\b", alt_allele, ":([^;]+)")
                        extracted <- stringr::str_match(
                            unlist(.x$clin_sig_allele),
                            pattern
                        )[, 2]
                        extracted <- extracted[!is.na(extracted)]
                        if (length(extracted) > 0) {
                            return(paste(unique(extracted), collapse = ","))
                        }
                    }

                    if (
                        "allele_string" %in%
                            names(.x) &&
                            "clin_sig" %in% names(.x)
                    ) {
                        valid_rows <- stringr::str_detect(
                            .x$allele_string,
                            paste0("\\b", alt_allele, "\\b")
                        )
                        if (any(valid_rows, na.rm = TRUE)) {
                            sigs <- unlist(.x$clin_sig[valid_rows])
                            if (length(sigs) > 0) {
                                return(paste(
                                    unique(sigs[!is.na(sigs)]),
                                    collapse = ","
                                ))
                            }
                        }
                    }
                    return(NA_character_)
                }
            )
        ) %>%
        dplyr::filter(!is.na(cDNA)) %>%
        dplyr::mutate(
            consequence_terms = stringr::str_replace_all(
                consequence_terms,
                "_",
                " "
            ),
            CLINVAR = stringr::str_replace_all(CLINVAR, "_", " ")
        ) %>%
        dplyr::select(
            original_variant,
            gene = gene_symbol,
            transcript_id = transcript_id,
            protein = PROTEIN,
            cdna = cDNA,
            variant_type = dplyr::any_of("variant_class"),
            gene_function = consequence_terms,
            clinvar = CLINVAR
        )

    return(annotation_table)
}

#' Annotation columns of variants that have no annotation
#'
#' The variant tables of the DNA and multi-omics tabs read these columns
#' (`gene`, `protein`, `cdna`, `clinvar`, `variant_id`...): when the annotation
#' service gave nothing they exist, filled with `NA`, and `variant_id` is
#' "Unmapped:<variant>", as for a variant the service did not know.
#'
#' @param rowdata `DataFrame` of the variants, with the variant ids as row names.
#' @return The `DataFrame` with the annotation columns added.
#' @noRd
unannotated_variant_rowdata <- function(rowdata) {
    rowdata <- as.data.frame(rowdata)
    for (column in c(
        "gene",
        "transcript_id",
        "protein",
        "cdna",
        "variant_type",
        "gene_function",
        "clinvar"
    )) {
        rowdata[[column]] <- rep(NA_character_, nrow(rowdata))
    }
    rowdata$variant_id <- paste0("Unmapped:", rownames(rowdata))
    S4Vectors::DataFrame(rowdata, check.names = FALSE)
}

#' Filter the variants and annotate them
#'
#' @description
#' Keeps the genotype calls of good quality, the variants that are covered and
#' mutated in enough cells, and annotates the variants that stay (gene, protein
#' and coding change, effect, ClinVar significance) with the Ensembl Variant
#' Effect Predictor (VEP) REST service. The annotation is auxiliary: when the
#' service cannot be reached the analysis goes on with the variants unannotated
#' (named `"Unmapped:<variant>"`). The strings of the result are cleaned of the
#' carriage returns and the blanks that the files may carry.
#'
#' @details
#' The thresholds are applied in two steps. First each genotype call is set to
#' missing (3) when its read depth is below `min_dp`, its genotype quality below
#' `min_gq`, or its allele frequency contradicts its genotype: above `vaf_ref`
#' for a reference call, below `vaf_het` for a heterozygous call, below
#' `vaf_hom` for a homozygous alternate call. Then, on the calls that remain, a
#' variant is kept when it has a call in more than `min_cell_pt` percent of the
#' cells of the file and is mutated (heterozygous or homozygous) in more than
#' `min_mut_cell_pt` percent of them, and a cell is kept when it has a call at
#' more than `min_cell_pt` percent of the variants (all the variants of the file,
#' or those of `variants`). The defaults are those of the filter panel of the
#' application and of the reproducibility pipeline of the manuscript.
#'
#' @param obj A `ScIGMA_object`, see [read_tapestri_h5()]. It is modified in
#'   place (R6 reference semantics) and returned invisibly.
#' @param min_dp Integer. A call whose read depth is below this value is set to
#'   missing.
#' @param min_gq Integer. A call whose genotype quality is below this value is
#'   set to missing.
#' @param vaf_ref Numeric. A reference call whose allele frequency (percent) is
#'   above this value is set to missing.
#' @param vaf_hom Numeric. A homozygous alternate call whose allele frequency
#'   (percent) is below this value is set to missing.
#' @param vaf_het Numeric. A heterozygous call whose allele frequency (percent)
#'   is below this value is set to missing: it is a minimum, not a maximum.
#' @param min_cell_pt Numeric. Percentage of the cells in which a variant must
#'   have a call, and percentage of the variants at which a cell must have a
#'   call, to be kept (see Details).
#' @param min_mut_cell_pt Numeric. Percentage of the cells in which a variant
#'   must be mutated to be kept. With the default (10), a variant mutated in 10
#'   percent of the cells or fewer is removed, so a subclone smaller than that
#'   is not seen: lower it (for example to 1) to look for rare subclones;
#'   `min_cell_pt` still requires that the variant is covered.
#' @param variants Character vector of variant identifiers (row names of the
#'   `dna_variants` experiment, such as `"chr17:7577581:A/G"`) or `NULL` (all
#'   variants). Only these variants are read, filtered and annotated; the coverage
#'   of each cell is measured on them.
#' @param keep_selected Logical. With `variants`, keep them whatever their
#'   prevalence (`min_cell_pt`, `min_mut_cell_pt`); the quality filters of the
#'   genotypes still apply.
#' @param annotation `NULL` (default) to query the VEP service, or a data frame
#'   with the annotation of the variants in the format that the query returns, one
#'   row per variant with its identifier in the column `original_variant`. The
#'   service is then not contacted: this is how the example of the package works
#'   offline.
#' @return The `ScIGMA_object`, invisibly.
#' @examples
#' example_file <- system.file("extdata", "ScIGMA_example.h5", package = "ScIGMA")
#' vep_file <- system.file("extdata", "ScIGMA_example_vep.rds", package = "ScIGMA")
#' obj <- read_tapestri_h5(example_file, sample_name = "example")
#' # The annotation of the variants of the example is given, no network is used
#' obj <- filter_annotate_variants(
#'     obj,
#'     min_cell_pt = 50, min_mut_cell_pt = 1,
#'     annotation = readRDS(vep_file)
#' )
#' dim(obj$mae[["dna_variants"]])
#' @export
filter_annotate_variants <- function(
    obj,
    min_dp = 10,
    min_gq = 30,
    vaf_ref = 5,
    vaf_hom = 95,
    vaf_het = 30,
    min_cell_pt = 10,
    min_mut_cell_pt = 10,
    variants = NULL,
    keep_selected = FALSE,
    annotation = NULL
) {
    # 1. Pipeline execution: Filtering
    obj <- filter_variant_ScIGMA_mae(
        obj = obj,
        min.dp = min_dp,
        min.gq = min_gq,
        vaf.ref = vaf_ref,
        vaf.hom = vaf_hom,
        vaf.het = vaf_het,
        min.cell.pt = min_cell_pt,
        min.mut.cell.pt = min_mut_cell_pt,
        variants = variants,
        keep_selected = keep_selected
    )

    message("Fetching and injecting annotations...")

    # 2. Strict ID extraction
    variant_ids <- rownames(obj$mae[["dna_variants"]])

    # Gatekeeper: Do not call API if filtering removed everything
    if (length(variant_ids) == 0) {
        warning("No variants left after filtering. Skipping annotation.")
        return(obj)
    }

    # 3. API call. The annotation is auxiliary: with no internet access (compute
    # node, proxy), a timeout or an HTTP error the analysis goes on without it
    # instead of failing.
    vep_failure <- NULL
    if (!is.null(annotation)) {
        if (!is.data.frame(annotation) || !"original_variant" %in% names(annotation)) {
            stop(
                "`annotation` must be a data frame with a column `original_variant`, ",
                "as the Ensembl VEP query returns.",
                call. = FALSE
            )
        }
        annot_df <- annotation[annotation$original_variant %in% variant_ids, , drop = FALSE]
    } else {
        annot_df <- tryCatch(
            fetch_clinical_vep_annotations(variant_ids),
            error = function(e) e
        )
        if (inherits(annot_df, "error")) {
            vep_failure <- conditionMessage(annot_df)
            annot_df <- NULL
        }
    }

    if (!is.null(annot_df) && nrow(annot_df) > 0) {
        # Format variant_id like GENE:chrX:POS:REF/ALT for legacy compatibility downstream
        annot_df$variant_id <- ifelse(
            !is.na(annot_df$gene),
            paste0(
                annot_df$gene,
                ":",
                sub(
                    "^([^-]+)-([^-]+)-([^-]+)-([^-]+)$",
                    "\\1:\\2:\\3/\\4",
                    chartr(":/", "--", annot_df$original_variant)
                )
            ),
            paste0("Unmapped:", annot_df$original_variant)
        )

        # 4. Dimensional synchronization
        current_rowdata <- as.data.frame(
            SummarizedExperiment::rowData(obj$mae[["dna_variants"]])
        )
        current_rowdata$query_id <- rownames(current_rowdata)

        merged_rowdata <- merge(
            x = current_rowdata,
            y = annot_df,
            by.x = "query_id",
            by.y = "original_variant",
            all.x = TRUE,
            sort = FALSE
        )

        # 5. MAE Topology Guardrail (CRITICAL)
        # Prevents 1-to-many API mappings from expanding the rowData and crashing the MAE
        if (nrow(merged_rowdata) > nrow(current_rowdata)) {
            warning(
                "API returned multiple annotations per variant. Deduplicating to preserve MAE strict dimensions."
            )
            merged_rowdata <- merged_rowdata[
                !duplicated(merged_rowdata$query_id),
            ]
        }

        # 6. Canonical order restoration
        rownames(merged_rowdata) <- merged_rowdata$query_id
        merged_rowdata <- merged_rowdata[variant_ids, ]
        merged_rowdata$query_id <- NULL

        merged_rowdata$variant_id[is.na(merged_rowdata$variant_id)] <- paste0(
            "Unmapped:",
            rownames(merged_rowdata)
        )[is.na(merged_rowdata$variant_id)]

        SummarizedExperiment::rowData(obj$mae[[
            "dna_variants"
        ]]) <- S4Vectors::DataFrame(merged_rowdata)
        message("Annotation matrix successfully integrated into MAE rowData.")
    } else {
        reason <- if (is.null(vep_failure)) {
            "the service returned no annotation"
        } else {
            vep_failure
        }
        warning(
            "Variant annotation is unavailable (",
            reason,
            "): the variants are left unannotated.",
            call. = FALSE
        )
        SummarizedExperiment::rowData(obj$mae[[
            "dna_variants"
        ]]) <- unannotated_variant_rowdata(
            SummarizedExperiment::rowData(obj$mae[["dna_variants"]])
        )
        S4Vectors::metadata(obj$mae)$vep_status <- "unavailable"
        S4Vectors::metadata(obj$mae)$vep_message <- reason
    }

    message("Calculating variant cell proportions...")

    vaf_mtx <- SummarizedExperiment::assay(obj$mae[["dna_variants"]], "vaf")

    mutated_cells_count <- DelayedMatrixStats::rowSums2(vaf_mtx > 0)

    total_cells <- ncol(vaf_mtx)

    SummarizedExperiment::rowData(obj$mae[[
        "dna_variants"
    ]])$cell_proportion <- round(mutated_cells_count / total_cells, 2)

    message("Cell proportions successfully added to rowData.")
    S4Vectors::metadata(obj$mae)$variant_filter <- "filtered"
    obj$mae <- sanitize_mae_strings(obj$mae)

    invisible(obj)
}

#' Run COMPASS MCMC Inference on a ScIGMA Object
#' @description This headless wrapper allows running the COMPASS phylogeny algorithm outside the Shiny UI.
#' @param obj A ScIGMA_object (R6) containing the filtered MAE.
#' @param chains Integer. Number of Markov Chains to run. The default, 1 chain of 1,800
#'   steps, is the choice of the tuning of the validation
#'   (`reproducibility/validation/genotypes`).
#' @param chain_length Integer. Iterations per chain.
#' @param patient_sex Character. Patient biological sex ("male" or "female").
#' @param seed Integer or `NULL`. Seed of the MCMC chains. A run is reproducible
#'   for a given seed (chain `i` uses its own generator seeded with `(seed, i)`).
#'   `NULL` uses `getOption("ScIGMA.seed")` and otherwise the default seed, 42.
#'   The seed is recorded in `metadata(obj$mae)$compass$seed`.
#' @return The mutated ScIGMA_object with inferred phylogeny and clonal assignments.
#' @examples
#' example_file <- system.file("extdata", "ScIGMA_example.h5", package = "ScIGMA")
#' vep_file <- system.file("extdata", "ScIGMA_example_vep.rds", package = "ScIGMA")
#' obj <- read_tapestri_h5(example_file, sample_name = "example")
#' obj <- filter_annotate_variants(
#'     obj,
#'     min_cell_pt = 50, min_mut_cell_pt = 1,
#'     annotation = readRDS(vep_file)
#' )
#' obj <- select_variants(obj, c(
#'     "TP53:chr17:7577581:A/G", "TP53:chr17:7578176:C/T",
#'     "TP53:chr17:7578211:C/T", "TP53:chr17:7578523:T/TG"
#' ))
#' # One short chain for the example; use 1,800 steps or more for an analysis
#' obj <- run_compass_inference(obj, chains = 1L, chain_length = 300L, seed = 42L)
#' table(obj$dna.clones)
#' @export
run_compass_inference <- function(
    obj,
    chains = 1L,
    chain_length = 1800L,
    patient_sex = "female",
    seed = NULL
) {
    seed <- scigma_seed(seed)

    message("1/3 - Extracting HDF5 arrays and preparing matrix bindings...")
    inputs <- prepare_compass_inputs(obj)

    prefix_out <- file.path(
        tempdir(),
        paste0("compass_headless_", as.integer(Sys.time()))
    )

    message("2/3 - Executing MCMC Inference (C++ Engine)...")
    res <- run_compass_mcmc(
        variant_matrices = inputs$variant_matrices,
        locus_regions = inputs$locus_regions,
        region_matrix = inputs$region_matrix,
        output_prefix = prefix_out,
        locus_names = inputs$locus_names,
        locus_chromosomes = inputs$locus_chromosomes,
        region_names = inputs$region_names,
        region_chromosomes = inputs$region_chromosomes,
        chains = as.integer(chains),
        chain_length = as.integer(chain_length),
        patient_sex = patient_sex,
        use_cna = inputs$use_cna,
        seed = seed
    )

    message("3/3 - Updating object with imputed genotypes and clonal labels...")
    apply_compass_results(
        obj,
        prefix = prefix_out,
        target_vars = inputs$target_vars,
        tree_dot_path = res$tree_dot,
        seed = seed,
        chains = as.integer(chains),
        chain_length = as.integer(chain_length)
    )

    return(obj)
}
