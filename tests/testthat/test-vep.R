# Regressions: the Ensembl VEP call was a single httr::POST without timeout or
# retry, so a server that accepts the connection and never answers blocked the
# session indefinitely, and any failure (no internet access on a compute node,
# proxy, HTTP error) stopped the whole "Filter" step.

fake_response <- function(body, status = 200L) {
    structure(
        list(
            url = "https://example.org/vep",
            status_code = status,
            headers = list("Content-Type" = "application/json"),
            content = charToRaw(body)
        ),
        class = "response"
    )
}

# One canonical transcript per input, as the service returns for an SNV
vep_json <- function(hgvs_notations) {
    items <- vapply(
        seq_along(hgvs_notations),
        function(i) {
            sprintf(
                paste0(
                    '{"input":"%s","variant_class":"SNV","transcript_consequences":[',
                    '{"canonical":1,"consequence_terms":["missense_variant"],',
                    '"gene_symbol":"GENE%d","transcript_id":"NM_%d",',
                    '"hgvsc":"NM_%d:c.%dA>G","hgvsp":"NP_%d:p.Gln%dArg"}]}'
                ),
                hgvs_notations[i], i, i, i, i, i, i
            )
        },
        character(1)
    )
    paste0("[", paste(items, collapse = ","), "]")
}

variant_ids <- function(n) sprintf("chr1:%d:A/G", 1000L + seq_len(n))

test_that("variants are sent in batches and every batch has a timeout and retries", {
    sizes <- integer()
    captured <- list()
    local_mocked_bindings(
        RETRY = function(verb, ...) {
            dots <- list(...)
            captured[[length(captured) + 1L]] <<- dots
            notations <- jsonlite::fromJSON(as.character(dots$body))$hgvs_notations
            sizes <<- c(sizes, length(notations))
            fake_response(vep_json(notations))
        },
        .package = "httr"
    )

    result <- fetch_clinical_vep_annotations(variant_ids(450))

    expect_identical(sizes, c(200L, 200L, 50L))
    expect_equal(nrow(result), 450L)
    expect_setequal(result$original_variant, variant_ids(450))
    expect_identical(result$gene[1:2], c("GENE1", "GENE2"))

    first <- captured[[1L]]
    requests <- Filter(function(x) inherits(x, "request"), first)
    timeouts <- unname(unlist(lapply(requests, function(x) x$options$timeout_ms)))
    expect_identical(timeouts, 60000)
    expect_identical(first$times, 3)
    expect_true(all(c(400, 404) %in% first$terminate_on))
})

test_that("the batch size is a parameter", {
    sizes <- integer()
    local_mocked_bindings(
        RETRY = function(verb, ...) {
            notations <- jsonlite::fromJSON(as.character(list(...)$body))$hgvs_notations
            sizes <<- c(sizes, length(notations))
            fake_response(vep_json(notations))
        },
        .package = "httr"
    )
    fetch_clinical_vep_annotations(variant_ids(7), batch_size = 3L)
    expect_identical(sizes, c(3L, 3L, 1L))
})

test_that("network failures and HTTP errors give a classed condition with the cause", {
    local_mocked_bindings(
        RETRY = function(...) stop("Could not resolve host: grch37.rest.ensembl.org"),
        .package = "httr"
    )
    expect_error(
        fetch_clinical_vep_annotations(variant_ids(2)),
        "Could not resolve host",
        class = "scigma_vep_unavailable"
    )

    local_mocked_bindings(
        RETRY = function(...) fake_response('{"error":"overloaded"}', status = 503L),
        .package = "httr"
    )
    expect_error(
        fetch_clinical_vep_annotations(variant_ids(2)),
        "HTTP 503",
        class = "scigma_vep_unavailable"
    )
})

# A filtered object with three variants; the filtering itself is not under test
vep_test_object <- function() {
    ids <- c("chr1:115256529:T/C", "chr17:7578406:C/T", "chr2:25457242:C/T")
    cells <- paste0("cell", 1:6)
    vaf <- matrix(c(0, 50, 100, 0, 0, 30, 0, 0, 0, 40, 0, 0, 100, 50, 0, 0, 0, 20), nrow = 3, dimnames = list(ids, cells))
    experiment <- SingleCellExperiment::SingleCellExperiment(
        assays = list(vaf = vaf),
        rowData = S4Vectors::DataFrame(chrom = c("1", "17", "2"), row.names = ids)
    )
    mae <- MultiAssayExperiment::MultiAssayExperiment(
        experiments = list(dna_variants = experiment),
        colData = S4Vectors::DataFrame(row.names = cells)
    )
    ScIGMA_object$new(mae = mae)
}
annotation_columns <- c(
    "gene", "transcript_id", "protein", "cdna", "variant_type",
    "gene_function", "clinvar", "variant_id"
)

test_that("without the annotation service the step completes with unannotated variants", {
    local_mocked_bindings(
        filter_variant_ScIGMA_mae = function(obj, ...) obj,
        fetch_clinical_vep_annotations = function(...) scigma_vep_error("boom")
    )
    obj <- vep_test_object()
    expect_warning(
        result <- filter_annotate_variants(obj),
        "Variant annotation is unavailable \\(Ensembl VEP request failed: boom\\)"
    ) |> suppressMessages()

    row_data <- as.data.frame(SummarizedExperiment::rowData(result$mae[["dna_variants"]]))
    expect_true(all(annotation_columns %in% names(row_data)))
    expect_true(all(is.na(row_data$gene)))
    expect_true(all(is.na(row_data$clinvar)))
    expect_identical(row_data$variant_id, paste0("Unmapped:", rownames(row_data)))
    # Cells with a VAF > 0 in the matrix above: 2 (chr1), 2 (chr17) and 3 (chr2) of 6
    expect_identical(row_data$cell_proportion, round(c(2, 2, 3) / 6, 2))
    meta <- S4Vectors::metadata(result$mae)
    expect_identical(meta$variant_filter, "filtered")
    expect_identical(meta$vep_status, "unavailable")
    expect_match(meta$vep_message, "boom")
})

test_that("an empty answer is treated like an unavailable service", {
    local_mocked_bindings(
        filter_variant_ScIGMA_mae = function(obj, ...) obj,
        fetch_clinical_vep_annotations = function(...) tibble::tibble()
    )
    expect_warning(
        result <- filter_annotate_variants(vep_test_object()),
        "the service returned no annotation"
    ) |> suppressMessages()
    row_data <- as.data.frame(SummarizedExperiment::rowData(result$mae[["dna_variants"]]))
    expect_true(all(annotation_columns %in% names(row_data)))
    expect_identical(S4Vectors::metadata(result$mae)$vep_status, "unavailable")
})

test_that("with the service, annotated variants keep their annotation and others are unmapped", {
    local_mocked_bindings(
        filter_variant_ScIGMA_mae = function(obj, ...) obj,
        fetch_clinical_vep_annotations = function(ids, ...) {
            tibble::tibble(
                original_variant = c("chr1:115256529:T/C", "chr17:7578406:C/T"),
                gene = c("NRAS", "TP53"),
                transcript_id = c("NM_002524.5", "NM_000546.6"),
                protein = c("NRAS:p.Q61R", "TP53:p.R248Q"),
                cdna = c("c.182A>G", "c.743G>A"),
                variant_type = "SNV",
                gene_function = "missense variant",
                clinvar = c("pathogenic", NA)
            )
        }
    )
    expect_no_warning(
        result <- suppressMessages(filter_annotate_variants(vep_test_object()))
    )
    row_data <- as.data.frame(SummarizedExperiment::rowData(result$mae[["dna_variants"]]))
    expect_identical(
        row_data$variant_id,
        c("NRAS:chr1:115256529:T/C", "TP53:chr17:7578406:C/T", "Unmapped:chr2:25457242:C/T")
    )
    expect_identical(row_data$gene, c("NRAS", "TP53", NA))
    expect_null(S4Vectors::metadata(result$mae)$vep_status)
})

test_that("the VEP error keeps its classes, its message and no call", {
    e <- tryCatch(scigma_vep_error("timeout"), error = identity)
    expect_identical(class(e), c("scigma_vep_unavailable", "error", "condition"))
    expect_identical(conditionMessage(e), "Ensembl VEP request failed: timeout")
    expect_null(conditionCall(e))
})
