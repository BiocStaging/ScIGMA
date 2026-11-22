# The machine report must describe the machine without ever aborting the step it
# profiles. Regression: on Linux `system2("sh", c("-c", "awk ..."))` returned
# character(0), and `if (!is.na(numeric(0)))` raised an error after the work of
# the profiled step was done, so its result was lost.

fake_files <- function(files) {
    function(path) {
        if (is.null(files[[path]])) stop("cannot open file ", path)
        files[[path]]
    }
}
fake_commands <- function(outputs) {
    function(command, args) {
        key <- paste(c(command, args), collapse = " ")
        if (is.null(outputs[[key]])) stop("command failed: ", key)
        outputs[[key]]
    }
}

test_that("Linux: RAM and CPU come from /proc with known values", {
    info <- scigma_machine_info(
        os = "Linux",
        read_lines = fake_files(list(
            "/proc/meminfo" = c(
                "MemTotal:        8126204 kB",
                "MemFree:         5632000 kB"
            ),
            "/proc/cpuinfo" = c(
                "processor\t: 0",
                "model name\t: Intel(R) Xeon(R) CPU E5-2680 v4"
            )
        )),
        run_cmd = fake_commands(list())
    )
    expect_identical(info$tot_ram, "7.75 GB")
    expect_identical(info$cpu, "Intel(R) Xeon(R) CPU E5-2680 v4")
})

test_that("Linux arm64: the CPU model falls back to lscpu", {
    info <- scigma_machine_info(
        os = "Linux",
        read_lines = fake_files(list(
            "/proc/meminfo" = "MemTotal:       16777216 kB",
            "/proc/cpuinfo" = c("processor\t: 0", "CPU part\t: 0xd0c")
        )),
        run_cmd = fake_commands(list(
            "lscpu" = c("Architecture:          aarch64", "Model name:            Neoverse-N1")
        ))
    )
    expect_identical(info$tot_ram, "16.00 GB")
    expect_identical(info$cpu, "Neoverse-N1")
})

test_that("a placeholder CPU name ('-', as reported by some virtual machines) is not used", {
    info <- scigma_machine_info(
        os = "Linux",
        read_lines = fake_files(list(
            "/proc/meminfo" = "MemTotal:        8126204 kB",
            "/proc/cpuinfo" = c("processor\t: 0", "model name\t: -")
        )),
        run_cmd = fake_commands(list(
            "lscpu" = "Model name:            Neoverse-N1"
        ))
    )
    expect_identical(info$cpu, "Neoverse-N1")

    both_placeholders <- scigma_machine_info(
        os = "Linux",
        read_lines = fake_files(list(
            "/proc/meminfo" = "MemTotal:        8126204 kB",
            "/proc/cpuinfo" = "model name\t: -"
        )),
        run_cmd = fake_commands(list("lscpu" = "Model name:            -"))
    )
    expect_identical(both_placeholders$cpu, "Unknown")
    expect_identical(both_placeholders$tot_ram, "7.75 GB")
})

test_that("macOS and Windows values are parsed", {
    mac <- scigma_machine_info(
        os = "Darwin",
        run_cmd = fake_commands(list(
            "sysctl -n machdep.cpu.brand_string" = "Apple M4 Pro",
            "sysctl -n hw.memsize" = "51539607552"
        ))
    )
    expect_identical(mac$cpu, "Apple M4 Pro")
    expect_identical(mac$tot_ram, "48.00 GB")

    win <- scigma_machine_info(
        os = "Windows",
        run_cmd = fake_commands(list(
            "wmic cpu get name" = c("Name", "Intel(R) Core(TM) i7-1185G7  ", ""),
            "wmic computersystem get TotalPhysicalMemory" = c("TotalPhysicalMemory", "17179869184", "")
        ))
    )
    expect_identical(win$cpu, "Intel(R) Core(TM) i7-1185G7")
    expect_identical(win$tot_ram, "16.00 GB")
})

test_that("any failure of the sources gives 'Unknown' and never an error", {
    failing <- fake_commands(list())
    no_file <- fake_files(list())
    for (os in c("Linux", "Darwin", "Windows", "Plan9")) {
        info <- expect_no_error(scigma_machine_info(os, no_file, failing))
        expect_identical(info, list(cpu = "Unknown", tot_ram = "Unknown"))
    }

    # What the former awk call produced: no output at all, plus a warning
    empty <- function(command, args) {
        warning("running command had status 1")
        character(0)
    }
    info <- expect_no_error(scigma_machine_info("Darwin", no_file, empty))
    expect_identical(info, list(cpu = "Unknown", tot_ram = "Unknown"))

    # Unusable numbers
    garbage <- fake_commands(list(
        "sysctl -n machdep.cpu.brand_string" = "",
        "sysctl -n hw.memsize" = "not a number"
    ))
    expect_identical(
        scigma_machine_info("Darwin", no_file, garbage),
        list(cpu = "Unknown", tot_ram = "Unknown")
    )
})

test_that("the profiled value is returned whatever happens to the report", {
    local_mocked_bindings(
        scigma_machine_info = function(...) stop("machine report failure")
    )
    expect_message(
        value <- ScIGMA_profile("step", {
            message("work")
            42
        }),
        "Performance report unavailable"
    )
    expect_identical(value, 42)

    local_mocked_bindings(
        scigma_machine_info = function(...) list(cpu = character(0), tot_ram = NULL)
    )
    expect_no_error(suppressMessages(value <- ScIGMA_profile("step", "kept")))
    expect_identical(value, "kept")
})

test_that("visibility is preserved and errors of the step still propagate", {
    suppressMessages({
        expect_true(withVisible(ScIGMA_profile("step", 5))$visible)
        expect_false(withVisible(ScIGMA_profile("step", invisible(5)))$visible)
    })
    expect_error(
        suppressMessages(ScIGMA_profile("step", stop("failure of the step"))),
        "failure of the step"
    )
})

test_that("the report text is produced when the machine report works", {
    local_mocked_bindings(
        scigma_machine_info = function(...) list(cpu = "Test CPU", tot_ram = "8.00 GB")
    )
    expect_message(
        ScIGMA_profile("my step", 1),
        "Step: my step.*CPU: Test CPU.*Total RAM: 8.00 GB"
    )
})
