# COMPASS as a background job (callr) that can be followed and cancelled. It used
# to run through promises::future_promise() under plan(sequential), i.e. in the
# main process: the application was blocked until the end of the MCMC, and
# nothing could stop it.

compass_output_suffixes <- c(
    "_tree.gv",
    "_cellAssignments.tsv",
    "_cellAssignmentProbs.tsv",
    "_nodes_genotypes.tsv"
)
read_compass_outputs <- function(prefix) {
    lapply(paste0(prefix, compass_output_suffixes), readLines)
}
job_inputs <- function() {
    inputs <- synthetic_compass_inputs()
    inputs$use_cna <- TRUE
    inputs
}
write_progress <- function(prefix, chain, text) {
    writeLines(text, paste0(prefix, "_progress_", chain, ".txt"))
}

test_that("the progress files of the chains are read, whatever their state", {
    prefix <- tempfile("progress_")
    write_progress(prefix, 0, "1 50 100") # first phase, half way
    write_progress(prefix, 1, "2 25 100") # second phase, a quarter
    write_progress(prefix, 2, "done")
    write_progress(prefix, 3, "1 5") # a line that is being written
    # chain 4 has no file yet

    with_cna <- compass_job_progress(prefix, 5, use_cna = TRUE)
    expect_equal(with_cna$chains, c(0.25, 0.625, 1, NA, 0))
    expect_equal(with_cna$fraction, mean(c(0.25, 0.625, 1, 0)))

    # Without the second phase the first one is the whole run
    without_cna <- compass_job_progress(prefix, 3, use_cna = FALSE)
    expect_equal(without_cna$chains, c(0.5, 1, 1)) # phase 2 is capped at the end
    expect_equal(compass_job_progress(prefix, 2, use_cna = TRUE)$chains[1], 0.25)

    # Nothing readable: no fraction
    write_progress(prefix, 0, "garbage")
    expect_true(is.na(compass_job_progress(prefix, 1)$fraction))
    expect_equal(compass_job_progress(tempfile(), 2)$fraction, 0)
})

test_that("reporting the progress does not change the results of COMPASS", {
    inputs <- synthetic_compass_inputs()
    run <- function(report) {
        prefix <- tempfile("compass_")
        utils::capture.output(suppressMessages(do.call(
            run_compass_mcmc,
            c(
                inputs,
                list(
                    output_prefix = prefix,
                    chains = 2L,
                    chain_length = 60L,
                    seed = 3L,
                    progress_prefix = if (report) prefix
                )
            )
        )))
        prefix
    }
    silent <- run(FALSE)
    reported <- run(TRUE)

    expect_identical(read_compass_outputs(silent), read_compass_outputs(reported))
    expect_false(file.exists(paste0(silent, "_progress_0.txt")))
    for (chain in 0:1) {
        expect_identical(readLines(paste0(reported, "_progress_", chain, ".txt")), "done")
    }
})

test_that("a job runs in the background, can be followed, and gives the results of the synchronous run", {
    skip_on_cran()
    inputs <- job_inputs()
    params <- list(chains = 2L, chain_length = 800L, patient_sex = "female", seed = 5L)

    started_at <- Sys.time()
    job <- compass_job_start(inputs, params)
    withr::defer(compass_job_cancel(job))
    # Starting does not wait for the MCMC
    expect_lt(as.numeric(difftime(Sys.time(), started_at, units = "secs")), 10)
    expect_s3_class(job, "compass_job")

    fractions <- numeric()
    deadline <- Sys.time() + 120
    repeat {
        polled <- compass_job_poll(job)
        if (!is.na(polled$progress$fraction)) {
            fractions <- c(fractions, polled$progress$fraction)
        }
        if (polled$state != "running" || Sys.time() > deadline) break
        Sys.sleep(0.2)
    }
    expect_identical(polled$state, "success")
    expect_gt(length(fractions), 1L)
    expect_equal(fractions[[length(fractions)]], 1)
    expect_lte(fractions[[1L]], fractions[[length(fractions)]])

    sync_prefix <- tempfile("sync_")
    utils::capture.output(suppressMessages(do.call(
        run_compass_mcmc,
        c(
            inputs[c(
                "variant_matrices", "locus_regions", "region_matrix",
                "locus_names", "locus_chromosomes", "region_names",
                "region_chromosomes", "use_cna"
            )],
            list(
                output_prefix = sync_prefix,
                chains = params$chains,
                chain_length = params$chain_length,
                patient_sex = params$patient_sex,
                seed = params$seed
            )
        )
    )))
    expect_identical(
        read_compass_outputs(job$prefix),
        read_compass_outputs(sync_prefix)
    )
})

test_that("a running job can be cancelled: the process stops and its files are removed", {
    skip_on_cran()
    params <- list(chains = 2L, chain_length = 5000000L, patient_sex = "female", seed = 1L)
    job <- compass_job_start(job_inputs(), params)
    withr::defer(compass_job_cancel(job))

    deadline <- Sys.time() + 120
    repeat {
        polled <- compass_job_poll(job)
        if (isTRUE(polled$progress$fraction > 0) || Sys.time() > deadline) break
        Sys.sleep(0.2)
    }
    expect_identical(polled$state, "running") # far from finished: progress has started
    expect_true(job$process$is_alive())

    elapsed <- system.time(stopped <- compass_job_cancel(job))[["elapsed"]]
    expect_true(stopped)
    expect_false(job$process$is_alive())
    expect_lt(elapsed, 10)
    expect_length(Sys.glob(paste0(job$prefix, "_*")), 0L)
})

test_that("an error in the process is reported with its message", {
    skip_on_cran()
    inputs <- job_inputs()
    inputs$region_matrix <- inputs$region_matrix[0, , drop = FALSE]
    job <- compass_job_start(
        inputs,
        list(chains = 2L, chain_length = 30L, patient_sex = "female", seed = 1L)
    )
    withr::defer(compass_job_cancel(job))

    deadline <- Sys.time() + 120
    repeat {
        polled <- compass_job_poll(job)
        if (polled$state != "running" || Sys.time() > deadline) break
        Sys.sleep(0.2)
    }
    expect_identical(polled$state, "error")
    expect_match(polled$message, "valid CNA region matrix")
})
