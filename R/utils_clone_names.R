# One name per genotype signature, shared by the native and the COMPASS clones.
#
# A clone is a genotype signature over the selected variants. The clones built
# from the native calls (at the selection of the variants) and those that
# COMPASS infers used to be numbered each by its own sizes, so that one name
# could designate two genotypes. The names are now given once: the native
# clones are numbered by size, a COMPASS clone takes the name of the native
# clone with the same signature, and a signature that only COMPASS sees takes
# the next free number. The table of the names (`obj$dna_clone_names`) also
# keeps the names given by the user, so that both views show them.

#' Key of a genotype signature, whatever the order of the variants
#'
#' @param signature Character vector of signatures as `generate_clonal_labels()`
#'   builds them (`"<variant>:<state> & <variant>:<state> ..."`).
#' @return Character vector of keys: the terms of each signature sorted in the
#'   C locale.
#' @noRd
clone_signature_key <- function(signature) {
    vapply(
        strsplit(as.character(signature), " & ", fixed = TRUE),
        function(terms) paste(sort(terms, method = "radix"), collapse = " & "),
        character(1),
        USE.NAMES = FALSE
    )
}

#' Names of genotype signatures, given the names already known
#'
#' @param keys Signature keys (see `clone_signature_key()`), largest clone
#'   first: the order of the numbering.
#' @param known Named character vector of clone names by signature key, or
#'   `NULL`.
#' @return Character vector of names, one per key: the known name, or else
#'   `clone_NN`, numbered from the largest number in use, skipping the names
#'   already taken. Without known names: `clone_01`, `clone_02`, ... in the
#'   order of `keys`.
#' @noRd
name_clone_signatures <- function(keys, known = NULL) {
    keys <- as.character(keys)
    if (is.null(known)) {
        known <- character(0)
    }
    known <- known[!is.na(known)]
    assigned <- unname(known[keys])
    taken <- unique(c(unname(known), assigned[!is.na(assigned)]))
    numbered <- taken[grepl("^clone_[0-9]+$", taken)]
    next_number <- max(c(0L, as.integer(sub("^clone_", "", numbered)))) + 1L
    for (i in which(is.na(assigned))) {
        candidate <- sprintf("clone_%02d", next_number)
        while (candidate %in% taken) {
            next_number <- next_number + 1L
            candidate <- sprintf("clone_%02d", next_number)
        }
        assigned[i] <- candidate
        taken <- c(taken, candidate)
        next_number <- next_number + 1L
    }
    assigned
}

#' The names of the clones by signature key
#'
#' @param obj A `ScIGMA_object` (R6).
#' @param source `"all"` (the native and the COMPASS signatures) or `"native"`.
#' @return Named character vector of clone names by signature key, or `NULL`
#'   without table.
#' @noRd
clone_name_lookup <- function(obj, source = c("all", "native")) {
    source <- match.arg(source)
    table <- obj$dna_clone_names
    if (is.null(table) || nrow(table) == 0L) {
        return(NULL)
    }
    if (identical(source, "native")) {
        table <- table[table$Source == "native", , drop = FALSE]
        if (nrow(table) == 0L) {
            return(NULL)
        }
    }
    stats::setNames(table$Clone, table$Signature_Key)
}

#' Record the names of clones in the table of the names
#'
#' @param obj A `ScIGMA_object` (R6).
#' @param definitions The `cluster_definitions` of `generate_clonal_labels()`
#'   (`clonal_cluster_id`, `genotype_signature`).
#' @param source `"native"` replaces the table; `"compass"` replaces the rows of
#'   a previous COMPASS run and adds the signatures that the native clones do
#'   not have.
#' @return The object, invisibly.
#' @noRd
record_clone_names <- function(obj, definitions, source = c("native", "compass")) {
    source <- match.arg(source)
    rows <- data.frame(
        Signature_Key = clone_signature_key(definitions$genotype_signature),
        Clone = as.character(definitions$clonal_cluster_id),
        Source = rep(source, nrow(definitions)),
        stringsAsFactors = FALSE
    )
    if (identical(source, "native")) {
        obj$dna_clone_names <- rows
        return(invisible(obj))
    }
    native <- obj$dna_clone_names
    if (!is.null(native)) {
        native <- native[native$Source == "native", , drop = FALSE]
        rows <- rows[!rows$Signature_Key %in% native$Signature_Key, , drop = FALSE]
    }
    table <- rbind(native, rows)
    rownames(table) <- NULL
    obj$dna_clone_names <- table
    invisible(obj)
}

#' Clones of the native calls, which name the clones once
#'
#' The clones built at the selection of the variants, from the cells whose
#' selected calls are all native and usable (a call masked by the quality
#' filters counts as missing). They are stored as `dna.clones` and
#' `dna.clones_pre_compass`, with their colours, and their names start the
#' table of the names (`dna_clone_names`), which COMPASS reuses.
#'
#' @param obj A `ScIGMA_object` (R6).
#' @param selected_variants_df Data frame of the selected variants with
#'   `variant_id`; its row names are the row names of the `dna_variants`
#'   experiment.
#' @return The clones (named factor by barcode), invisibly; `NULL` when no cell
#'   has all its selected calls, in which case only the table of the names is
#'   emptied.
#' @noRd
build_native_clones <- function(obj, selected_variants_df) {
    short_vars <- rownames(selected_variants_df)
    experiment <- obj$mae[["dna_variants"]]
    gt <- t(as.matrix(SummarizedExperiment::assay(experiment, "gt")[short_vars, , drop = FALSE]))
    masked <- t(as.matrix(
        SummarizedExperiment::assay(experiment, "variant_filter_mask")[short_vars, , drop = FALSE]
    )) != 0
    # 3 = missing (dropout or masked call)
    gt[masked] <- 3L
    complete <- gt[rowSums(gt == 3L) == 0, , drop = FALSE]

    obj$dna_clone_names <- NULL
    if (nrow(complete) == 0L) {
        return(invisible(NULL))
    }
    res <- generate_clonal_labels(complete, selected_variants_df, ignore_missing = TRUE)
    clones <- stats::setNames(
        as.factor(res$cell_metadata$clonal_cluster_id),
        res$cell_metadata$cell_barcode
    )
    obj$dna.clones <- clones
    obj$dna.clones_pre_compass <- clones
    obj$dna_clone_colors <- generate_clone_palette(clones)
    record_clone_names(obj, res$cluster_definitions, "native")
    invisible(clones)
}


#' Clone names that take a colour of their own
#'
#' The COMPASS clones and the native clones large enough to be drawn as clones (the DNA
#' heatmap groups the clones of fewer than `min_share` of the cells as "small"). Without
#' that limit, a patient with many tiny native clones (one per rare signature) gives a
#' palette of hundreds of colours, and the COMPASS clones, the first names in it, get
#' nearly the same colour.
#'
#' @param compass_clones Factor of the COMPASS clones.
#' @param native_clones Factor of the native clones, or `NULL`.
#' @param n_cells Number of cells the shares are counted on (the cells of the analysis).
#' @param min_share Smallest share of the cells of a native clone with its own colour.
#' @return A character vector of clone names.
#' @noRd
clone_palette_names <- function(compass_clones, native_clones, n_cells, min_share = 0.01) {
    names_out <- levels(compass_clones)
    if (!is.null(native_clones) && length(native_clones) > 0L) {
        sizes <- table(as.character(native_clones))
        large <- names(sizes)[sizes / max(n_cells, 1) >= min_share]
        names_out <- union(names_out, setdiff(large, "small"))
    }
    names_out
}
