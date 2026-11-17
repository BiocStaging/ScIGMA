#' Resolve the random seed used by the stochastic steps
#'
#' @description
#' Every stochastic step of ScIGMA (COMPASS MCMC, NSP normalization, PCA, UMAP,
#' clustering, UMAP quality metrics) receives its seed through this function.
#' The seed is resolved in this order: the `seed` argument, the
#' `ScIGMA.seed` option, the `random_seed` entry of `inst/golem-config.yml`
#' and finally 42.
#'
#' @param seed Integer or `NULL`. A single non-negative integer
#'   (at most 2147483647); `NULL` selects the default described above.
#'
#' @return An integer scalar.
#' @noRd
scigma_seed <- function(seed = NULL) {
    if (is.null(seed)) {
        seed <- getOption("ScIGMA.seed")
    }
    if (is.null(seed)) {
        seed <- tryCatch(
            get_golem_config("random_seed"),
            error = function(e) NULL
        )
    }
    if (is.null(seed)) {
        seed <- 42L
    }
    if (
        !is.numeric(seed) ||
            length(seed) != 1L ||
            !is.finite(seed) ||
            seed < 0 ||
            seed > .Machine$integer.max ||
            seed != round(seed)
    ) {
        stop(
            "`seed` must be a single non-negative integer (at most 2147483647).",
            call. = FALSE
        )
    }
    as.integer(seed)
}

#' Seed the RNG of R for the duration of the calling function
#'
#' @description
#' Sets the seed with explicit RNG kinds (so that the draws do not depend on the
#' user's `RNGkind()`) and restores the previous RNG state when the calling
#' function exits, so that the session RNG is left untouched.
#'
#' @param seed Passed to [scigma_seed()].
#' @param .local_envir Frame whose exit restores the RNG state.
#'
#' @return The resolved seed, invisibly.
#' @noRd
scigma_local_seed <- function(seed = NULL, .local_envir = parent.frame()) {
    seed <- scigma_seed(seed)
    withr::local_seed(
        seed,
        .local_envir = .local_envir,
        .rng_kind = "Mersenne-Twister",
        .rng_normal_kind = "Inversion",
        .rng_sample_kind = "Rejection"
    )
    invisible(seed)
}

#' Log the seed used by a stochastic step
#'
#' @description
#' Prints the seed and, when `obj` is a ScIGMA object with a `seed_log` field,
#' records it there (the log is exported with the results).
#'
#' @param step Character. Name of the stochastic step.
#' @param seed Integer. The seed used.
#' @param obj A `ScIGMA_object` (R6) or `NULL`.
#' @param verbose Logical. Print the message (set to `FALSE` to only record).
#'
#' @return The seed, invisibly.
#' @noRd
scigma_log_seed <- function(step, seed, obj = NULL, verbose = TRUE) {
    if (isTRUE(verbose)) {
        message(sprintf(
            "[ScIGMA][seed] %s: %d (RNG: Mersenne-Twister / Inversion / Rejection)",
            step,
            seed
        ))
    }
    if (is.environment(obj) && "seed_log" %in% names(obj)) {
        obj$seed_log[[step]] <- seed
    }
    invisible(seed)
}
