# COMPASS as a background job that can be followed and cancelled.
#
# The MCMC runs in a separate R process (callr): the application stays
# responsive, the progress of the chains is read from the files that they write,
# and the job can be stopped by killing the process. The previous implementation
# ran `promises::future_promise()` under the `sequential` plan that the server
# sets, i.e. in the main process: the whole application was blocked until the
# end of the MCMC, and a `future` job cannot be cancelled anyway.

#' Where the child process finds ScIGMA
#'
#' @return The source directory when the package is loaded with
#'   `pkgload::load_all()` (development), `NULL` when it is installed.
#' @noRd
scigma_dev_path <- function() {
    if (isTRUE(tryCatch(pkgload::is_dev_package("ScIGMA"), error = function(e) FALSE))) {
        return(getNamespaceInfo("ScIGMA", "path"))
    }
    NULL
}

#' Progress of the chains of a COMPASS run
#'
#' Each chain writes `<prefix>_progress_<chain>.txt` (see `Inference::write_progress`):
#' `<phase> <step> <total>`, or `done`. Phase 1 looks for the tree without copy
#' number alterations and phase 2, when `use_cna`, with them. A file that is
#' missing counts as 0; an incomplete or unreadable line (the chain is writing it)
#' gives `NA`, to be ignored.
#'
#' @param prefix Prefix given to `run_compass_mcmc(progress_prefix =)`.
#' @param n_chains Integer. Number of chains.
#' @param use_cna Logical. Whether the run has a second phase.
#' @return A list: `fraction` (mean over the chains that could be read, between 0
#'   and 1, `NA` if none) and `chains` (one value per chain).
#' @noRd
compass_job_progress <- function(prefix, n_chains, use_cna = TRUE) {
    n_phases <- if (isTRUE(use_cna)) 2 else 1
    chains <- vapply(
        seq_len(n_chains) - 1L,
        function(chain) {
            path <- paste0(prefix, "_progress_", chain, ".txt")
            line <- tryCatch(
                readLines(path, n = 1L, warn = FALSE),
                error = function(e) character(),
                warning = function(w) character()
            )
            if (length(line) == 0L) {
                return(0)
            }
            line <- trimws(line)
            if (identical(line, "done")) {
                return(1)
            }
            fields <- muffle_conditions(
                as.numeric(strsplit(line, "[[:space:]]+")[[1L]]),
                warnings = coercion_warnings()
            )
            if (length(fields) != 3L || anyNA(fields) || fields[[3L]] <= 0) {
                return(NA_real_)
            }
            min(1, ((fields[[1L]] - 1) + fields[[2L]] / fields[[3L]]) / n_phases)
        },
        numeric(1L)
    )
    list(
        fraction = if (all(is.na(chains))) NA_real_ else mean(chains, na.rm = TRUE),
        chains = chains
    )
}

#' Start COMPASS in a background process
#'
#' @param inputs List from `prepare_compass_inputs()`.
#' @param params List: `chains`, `chain_length`, `patient_sex`, `seed`.
#' @param prefix Prefix of the output files. Must be unique: everything that
#'   starts with `<prefix>_` is deleted by `compass_job_cleanup()`.
#' @return A `compass_job` (a list with the `callr` process, the prefix, the
#'   number of chains, `use_cna`, `target_vars`, `params` and the start time).
#' @noRd
compass_job_start <- function(
    inputs,
    params,
    prefix = tempfile("compass_job_")
) {
    args <- list(
        variant_matrices = inputs$variant_matrices,
        locus_regions = inputs$locus_regions,
        region_matrix = inputs$region_matrix,
        output_prefix = prefix,
        locus_names = inputs$locus_names,
        locus_chromosomes = inputs$locus_chromosomes,
        region_names = inputs$region_names,
        region_chromosomes = inputs$region_chromosomes,
        chains = as.integer(params$chains),
        chain_length = as.integer(params$chain_length),
        patient_sex = params$patient_sex,
        use_cna = inputs$use_cna,
        seed = params$seed,
        progress_prefix = prefix
    )
    process <- callr::r_bg(
        function(args, dev_path) {
            if (is.null(dev_path)) {
                loadNamespace("ScIGMA")
            } else {
                pkgload::load_all(dev_path, quiet = TRUE, export_all = FALSE)
            }
            do.call(get("run_compass_mcmc", envir = asNamespace("ScIGMA")), args)
        },
        args = list(args = args, dev_path = scigma_dev_path()),
        stdout = paste0(prefix, "_job.out"),
        stderr = paste0(prefix, "_job.err"),
        supervise = TRUE
    )
    structure(
        list(
            process = process,
            prefix = prefix,
            n_chains = as.integer(params$chains),
            use_cna = isTRUE(inputs$use_cna),
            target_vars = inputs$target_vars,
            params = params,
            started = Sys.time()
        ),
        class = "compass_job"
    )
}

#' State of a COMPASS job
#'
#' @param job A `compass_job`.
#' @return A list: `state` ("running", "success" or "error"), `message` (the
#'   error and the last lines of the error output when `state` is "error") and
#'   `progress` (see [compass_job_progress()]).
#' @noRd
compass_job_poll <- function(job) {
    progress <- compass_job_progress(job$prefix, job$n_chains, job$use_cna)
    if (job$process$is_alive()) {
        return(list(state = "running", message = NULL, progress = progress))
    }
    result <- tryCatch(job$process$get_result(), error = function(e) e)
    if (inherits(result, "error")) {
        log_file <- paste0(job$prefix, "_job.err")
        last_lines <- if (file.exists(log_file)) {
            utils::tail(readLines(log_file, warn = FALSE), 5L)
        } else {
            character()
        }
        return(list(
            state = "error",
            message = paste(c(conditionMessage(result), last_lines), collapse = "\n"),
            progress = progress
        ))
    }
    list(state = "success", message = NULL, progress = progress)
}

#' Delete the files of a COMPASS job
#' @param prefix Prefix of the job.
#' @noRd
compass_job_cleanup <- function(prefix) {
    unlink(Sys.glob(paste0(prefix, "_*")))
    invisible(NULL)
}

#' Cancel a COMPASS job
#'
#' Kills the process (and its threads), waits for it and deletes its files.
#'
#' @param job A `compass_job`.
#' @return `TRUE` when the process is gone.
#' @noRd
compass_job_cancel <- function(job) {
    if (job$process$is_alive()) {
        job$process$kill_tree()
        job$process$wait(5000)
    }
    compass_job_cleanup(job$prefix)
    !job$process$is_alive()
}
