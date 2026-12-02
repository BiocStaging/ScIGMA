#!/usr/bin/env Rscript
# Install ScIGMA from its source tarball with the Bioconductor release it was validated with.
#
# Why this script: since 2026-11-25 the default Bioconductor release for R 4.6 is 3.24, whereas ScIGMA
# (its tests, its figures and its locked environment) was validated with Bioconductor 3.23. A plain
# install on a machine without Bioconductor takes 3.24. This script points the repositories at 3.23,
# installs the missing dependencies from there (binary packages on Windows and macOS) and compiles ScIGMA.
# It uses base R only (no remotes, no devtools).
#
# Usage, from a terminal (the folder of the tarball as working directory):
#   Rscript install_ScIGMA.R ScIGMA_<version>.tar.gz [--lib=<folder>] [--dry-run=TRUE]
# or, from R, with the folder holding this script and exactly one ScIGMA_*.tar.gz as working directory:
#   source("install_ScIGMA.R")
#
# --lib      install into this folder instead of the first folder of .libPaths() (created if missing).
# --dry-run  only list the packages that would be installed, install nothing.
#
# Needs: R >= 4.6.0; on Windows, Rtools45 (https://cran.r-project.org/bin/windows/Rtools/rtools45/rtools.html,
# the toolchain of R 4.5 and later), because the COMPASS backend is C++ and is compiled during the install.

bioc_version <- "3.23"
min_r_version <- "4.6.0"

args <- commandArgs(trailingOnly = TRUE)
option <- function(name, default = NULL) {
    hit <- grep(sprintf("^--%s=", name), args, value = TRUE)
    if (length(hit) > 0L) sub(sprintf("^--%s=", name), "", hit[[1L]]) else default
}
fail <- function(...) stop(..., call. = FALSE)

# ---- Checks before anything is installed
if (getRversion() < min_r_version) {
    fail("ScIGMA needs R >= ", min_r_version, "; this is R ", getRversion(), ". Install a recent R first.")
}

positional <- args[!startsWith(args, "--")]
tarball <- if (length(positional) > 0L) {
    positional[[1L]]
} else {
    found <- list.files(pattern = "^ScIGMA_.*\\.tar\\.gz$")
    if (length(found) == 1L) found else NA_character_
}
if (is.na(tarball) || !file.exists(tarball)) {
    fail("Give the path of the ScIGMA source tarball: Rscript install_ScIGMA.R ScIGMA_<version>.tar.gz")
}
tarball <- normalizePath(tarball, winslash = "/")

if (.Platform$OS.type == "windows") {
    rtools <- c(Sys.getenv("RTOOLS45_HOME", "C:/rtools45"), "C:/rtools45-aarch64")
    if (!any(dir.exists(rtools))) {
        warning(
            "Rtools45 was not found (looked in ", paste(unique(rtools), collapse = ", "), "). ",
            "The install needs it to compile the C++ code: https://cran.r-project.org/bin/windows/Rtools/rtools45/rtools.html ",
            "(install it, then run this script again).",
            call. = FALSE, immediate. = TRUE
        )
    }
}

# ---- Library, repositories
lib <- option("lib")
if (!is.null(lib)) {
    dir.create(lib, recursive = TRUE, showWarnings = FALSE)
    .libPaths(c(normalizePath(lib, winslash = "/"), .libPaths()))
}
message("Installing into: ", .libPaths()[[1L]])

bioc_url <- function(path) sprintf("https://bioconductor.org/packages/%s/%s", bioc_version, path)
options(
    repos = c(
        CRAN = "https://cloud.r-project.org",
        BioCsoft = bioc_url("bioc"),
        BioCann = bioc_url("data/annotation"),
        BioCexp = bioc_url("data/experiment")
    ),
    # Take the binary package of a dependency even when a newer source exists (no prompt, no compilation)
    install.packages.compile.from.source = "never"
)
message("Repositories: CRAN and Bioconductor ", bioc_version)

# ---- Dependencies that the tarball declares and that are missing or too old
# (Depends, Imports and LinkingTo; the packages they need are installed with them)
desc_dir <- tempfile("scigma_description_")
dir.create(desc_dir)
on.exit(unlink(desc_dir, recursive = TRUE), add = TRUE)
utils::untar(tarball, files = "ScIGMA/DESCRIPTION", exdir = desc_dir)
desc_file <- file.path(desc_dir, "ScIGMA", "DESCRIPTION")
if (!file.exists(desc_file)) fail(tarball, " has no ScIGMA/DESCRIPTION: it is not a ScIGMA source tarball.")
declared <- read.dcf(desc_file, fields = c("Depends", "Imports", "LinkingTo"))
declared <- trimws(unlist(strsplit(gsub("\\s+", " ", declared[!is.na(declared)]), ",")))
declared <- declared[nzchar(declared) & !grepl("^R( |\\(|$)", declared)]
dep_name <- sub("\\s*\\(.*$", "", declared)
dep_min <- ifelse(grepl(">=", declared), sub("^.*>=\\s*([0-9.-]+).*$", "\\1", declared), NA_character_)

installed <- utils::installed.packages()[, "Version"]
is_missing <- function(i) {
    !(dep_name[i] %in% names(installed)) ||
        (!is.na(dep_min[i]) && utils::compareVersion(installed[[dep_name[i]]], dep_min[i]) < 0L)
}
to_install <- unique(dep_name[vapply(seq_along(dep_name), is_missing, logical(1L))])
message(
    length(dep_name), " packages declared; ", length(to_install), " to install: ",
    if (length(to_install) > 0L) paste(to_install, collapse = ", ") else "none"
)
dry_run <- isTRUE(as.logical(option("dry-run", "FALSE")))
if (dry_run) message("Dry run: nothing installed.")

# ---- Install
if (!dry_run) {
    if (length(to_install) > 0L) utils::install.packages(to_install)
    still_missing <- setdiff(to_install, rownames(utils::installed.packages()))
    if (length(still_missing) > 0L) {
        fail("These packages could not be installed: ", paste(still_missing, collapse = ", "), ". See the messages above.")
    }
    utils::install.packages(tarball, repos = NULL, type = "source")

    # Check in a new R process that the package and its compiled code load
    loaded <- tryCatch(
        callr::r(
            function() {
                suppressMessages(library(ScIGMA))
                as.character(utils::packageVersion("ScIGMA"))
            },
            libpath = .libPaths()
        ),
        error = function(e) fail("ScIGMA was installed but does not load:\n", conditionMessage(e))
    )
    message("\nScIGMA ", loaded, " is installed and loads (compiled code included).")
    message("Start it with:  library(ScIGMA); run_app()")
    message("The Download tab offers an example dataset (57.7 MB) to try it on.")
}
