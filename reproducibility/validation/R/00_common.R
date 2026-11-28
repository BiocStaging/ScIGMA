# Shared by the scripts of the masking experiment (README.md): the package, the
# configuration, the output folders and the grid of the tasks.

# The package: the installed one, or the sources given by SCIGMA_SOURCE (development;
# COMPASS is then compiled without optimisation and runs about 20 times slower)
load_scigma <- function() {
    source_dir <- Sys.getenv("SCIGMA_SOURCE", "")
    if (nzchar(source_dir)) {
        suppressMessages(pkgload::load_all(source_dir, quiet = TRUE))
    } else {
        suppressMessages(library(ScIGMA))
    }
    if (!"validation_masking_task" %in% ls(asNamespace("ScIGMA"), all.names = TRUE)) {
        stop(
            "This installation of ScIGMA has no masking experiment: install the package of this repository (README.md).",
            call. = FALSE
        )
    }
    invisible(TRUE)
}

# An internal function of the package
v <- function(name) get(name, envir = asNamespace("ScIGMA"))

# Folder of the experiment, wherever the script is run from
validation_dir <- function() {
    file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
    if (length(file_arg) > 0L) {
        return(normalizePath(file.path(dirname(sub("^--file=", "", file_arg[1L])), "..")))
    }
    normalizePath(Sys.getenv("VALIDATION_DIR", "validation"))
}

read_validation_config <- function() {
    config::get(file = file.path(validation_dir(), "validation.yml"))
}

# New dated output folder: an existing folder is never reused
new_output_dir <- function() {
    root <- file.path(validation_dir(), "..", "results", "validation", "masking")
    dir <- file.path(root, format(Sys.time(), "%Y%m%d_%H%M%S"))
    if (dir.exists(dir)) {
        stop("The output folder exists already: ", dir, call. = FALSE)
    }
    dir.create(dir, recursive = TRUE)
    normalizePath(dir)
}

# Output folder given with --out= (or VALIDATION_OUT); `NULL` when none is given
output_dir_arg <- function(args) {
    out <- sub("^--out=", "", grep("^--out=", args, value = TRUE))
    if (length(out) == 0L) {
        out <- Sys.getenv("VALIDATION_OUT", "")
    }
    if (length(out) == 0L || !nzchar(out[[1L]])) {
        return(NULL)
    }
    normalizePath(out[[1L]], mustWork = FALSE)
}

# The tasks: population x fraction x mask seed x MCMC seed. The fraction 0 (nothing
# hidden: agreement of COMPASS with its input) is run once per population and MCMC seed.
task_grid <- function(cfg) {
    populations <- unlist(cfg$populations)
    fractions <- as.numeric(unlist(cfg$masking$fractions))
    mask_seeds <- as.integer(unlist(cfg$masking$seeds))
    mcmc_seeds <- as.integer(unlist(cfg$compass$seeds))
    observed <- expand.grid(mcmc_seed = mcmc_seeds, population = populations, stringsAsFactors = FALSE)
    observed$fraction <- 0
    observed$mask_seed <- mask_seeds[[1L]]
    hidden <- expand.grid(
        mcmc_seed = mcmc_seeds,
        mask_seed = mask_seeds,
        fraction = fractions,
        population = populations,
        stringsAsFactors = FALSE
    )
    columns <- c("population", "fraction", "mask_seed", "mcmc_seed")
    grid <- rbind(observed[, columns], hidden[, columns])
    grid$task <- seq_len(nrow(grid))
    grid[, c("task", columns)]
}

task_label <- function(task) sprintf("%04d", task)

# Versions of R and of the packages, the version of ScIGMA and the commit of the repository
write_session_info <- function(out) {
    commit <- tryCatch(
        system2("git", c("-C", validation_dir(), "rev-parse", "HEAD"), stdout = TRUE, stderr = FALSE),
        error = function(e) "unknown",
        warning = function(w) "unknown"
    )
    dirty <- tryCatch(
        length(system2("git", c("-C", validation_dir(), "status", "--porcelain", "--", "../../R", "../../src"),
                       stdout = TRUE, stderr = FALSE)) > 0L,
        error = function(e) NA,
        warning = function(w) NA
    )
    writeLines(
        c(
            paste("ScIGMA", as.character(utils::packageVersion("ScIGMA"))),
            paste("Commit", commit[[1L]], if (isTRUE(dirty)) "(R/ or src/ modified)" else ""),
            paste("Run", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
            "",
            utils::capture.output(utils::sessionInfo())
        ),
        file.path(out, "session_info.txt")
    )
}
