#' Machine description for the performance report
#'
#' @description
#' Reads the CPU model and the total RAM without a shell pipeline: Linux from
#' `/proc/meminfo`, `/proc/cpuinfo` (then `lscpu`), macOS from `sysctl`, Windows
#' from `wmic` (absent from recent Windows versions). Every value is validated
#' and any failure gives `"Unknown"`: the report must never abort the step that
#' it describes. Arguments of external commands are passed one by one and
#' contain no space, so that `system2()` does not need to quote them.
#'
#' @param os Character. Operating system name, as in `Sys.info()[["sysname"]]`.
#' @param read_lines Function reading the lines of a file (injectable for tests).
#' @param run_cmd Function `(command, args)` returning the standard output of a
#'   command as a character vector (injectable for tests).
#'
#' @return A list with `cpu` (character) and `tot_ram` (e.g. `"7.75 GB"`).
#' @noRd
scigma_machine_info <- function(
    os = Sys.info()[["sysname"]],
    read_lines = function(path) readLines(path, warn = FALSE),
    run_cmd = function(command, args) {
        system2(command, args = args, stdout = TRUE, stderr = FALSE)
    }
) {
    safely <- function(expr) {
        tryCatch(expr, error = function(e) NULL, warning = function(w) NULL)
    }
    # First non-empty element of a character vector, or NA
    first_value <- function(x) {
        x <- trimws(as.character(x))
        x <- x[!is.na(x) & nzchar(x)]
        if (length(x) >= 1L) x[[1L]] else NA_character_
    }
    # Strictly positive finite number, or NA
    as_amount <- function(x) {
        value <- muffle_conditions(as.numeric(first_value(x)), warnings = coercion_warnings())
        if (length(value) == 1L && is.finite(value) && value > 0) {
            value
        } else {
            NA_real_
        }
    }
    # Value of a "key<sep>value" line (e.g. "Model name:   CPU"), or NA
    field_value <- function(lines, key) {
        hit <- grep(paste0("^", key, "\\s*:"), lines, value = TRUE)
        first_value(sub(paste0("^", key, "\\s*:\\s*"), "", hit))
    }

    # A CPU name needs a letter or a digit: virtual machines may report "-"
    usable_cpu <- function(x) !is.na(x) && grepl("[[:alnum:]]", x)

    cpu <- NA_character_
    ram_gb <- NA_real_

    if (identical(os, "Darwin")) {
        cpu <- first_value(safely(run_cmd(
            "sysctl",
            c("-n", "machdep.cpu.brand_string")
        )))
        bytes <- as_amount(safely(run_cmd("sysctl", c("-n", "hw.memsize"))))
        ram_gb <- bytes / 1024^3
    } else if (identical(os, "Linux")) {
        kb <- as_amount(sub(
            "^MemTotal:\\s*([0-9]+).*$",
            "\\1",
            grep(
                "^MemTotal:",
                safely(read_lines("/proc/meminfo")),
                value = TRUE
            )
        ))
        ram_gb <- kb / 1024^2
        cpu <- field_value(safely(read_lines("/proc/cpuinfo")), "model name")
        if (!usable_cpu(cpu)) {
            # arm64 kernels and virtual machines may not report a model name
            cpu <- field_value(safely(run_cmd("lscpu", character())), "Model name")
        }
    } else if (identical(os, "Windows")) {
        cpu <- first_value(safely(run_cmd("wmic", c("cpu", "get", "name")))[-1L])
        bytes <- as_amount(safely(run_cmd(
            "wmic",
            c("computersystem", "get", "TotalPhysicalMemory")
        ))[-1L])
        ram_gb <- bytes / 1024^3
    }

    list(
        cpu = if (usable_cpu(cpu)) cpu else "Unknown",
        tot_ram = if (is.na(ram_gb)) "Unknown" else sprintf("%.2f GB", ram_gb)
    )
}


#' Profiling helper for ScIGMA
#'
#' @description
#' Wraps an expression to measure time and memory RAM impact,
#' and prints a report. The report is informative only: whatever fails while it
#' is built, the value of the expression is returned. Errors of the expression
#' itself are not caught.
#'
#' @param step_name Character. The name of the profiled step.
#' @param expr Expression. The R code to profile.
#' @param filepath Character (optional). Path to the loaded file to compute RAM/File size ratio.
#' @return The result of the expression.
#' @noRd
ScIGMA_profile <- function(step_name, expr, filepath = NULL) {
    # File size in MB
    file_size_mb <- NA
    if (!is.null(filepath) && file.exists(filepath)) {
        file_size_mb <- file.size(filepath) / (1024^2)
    }

    # RAM before
    gc_info_before <- gc(reset = TRUE)
    gc_before <- sum(gc_info_before[, 2])

    # Time before
    t0 <- Sys.time()

    # Execute expression in calling environment
    res <- withVisible(force(expr))

    # Everything below only reports: it must not cost the caller its result
    tryCatch(
        {
            # Time after
            t1 <- Sys.time()
            time_taken <- as.numeric(difftime(t1, t0, units = "secs"))

            # RAM after
            gc_info_after <- gc()
            gc_after <- sum(gc_info_after[, 2])
            ram_diff <- gc_after - gc_before

            # Ratio
            ratio_str <- "N/A"
            if (!is.na(file_size_mb) && file_size_mb > 0) {
                ratio_str <- sprintf("%.2f", ram_diff / file_size_mb)
            }

            # Machine specs
            os <- Sys.info()[["sysname"]]
            machine <- scigma_machine_info(os)

            report <- sprintf(
                "=== ScIGMA Performance Report ===\nStep: %s\nTime: %.2f seconds\nRAM Before: %.2f MB\nRAM After: %.2f MB\nRAM Impact (Delta): %.2f MB\nFile Size: %s MB\nRAM/File Size Ratio: %s\nOS: %s\nCPU: %s\nTotal RAM: %s\n=================================\n",
                step_name, time_taken, gc_before, gc_after, ram_diff,
                ifelse(is.na(file_size_mb), "N/A", sprintf("%.2f", file_size_mb)),
                ratio_str,
                os, machine$cpu, machine$tot_ram
            )

            message(report)
        },
        error = function(e) {
            message(
                "[ScIGMA] Performance report unavailable for step '",
                step_name,
                "': ",
                conditionMessage(e)
            )
        }
    )

    if (res$visible) {
        return(res$value)
    } else {
        return(invisible(res$value))
    }
}
