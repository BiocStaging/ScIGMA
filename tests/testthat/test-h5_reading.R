# Regressions found with reviewers' files:
# - 64-bit integers were converted to 32-bit by rhdf5: every value >= 2^31 (the
#   n_bases_* counters of a ~6,000-cell run) became NA with a warning;
# - FILTER_MASK stored as an HDF5 boolean (enumeration, as written by h5py) is
#   rejected by HDF5Array; the in-memory fallback must give the right matrix.

new_h5 <- function() {
    file <- tempfile(fileext = ".h5")
    rhdf5::h5createFile(file)
    file
}
# A 64-bit integer dataset written from doubles (HDF5 converts on write)
write_int64 <- function(file, name, values, signed = TRUE) {
    rhdf5::h5createDataset(
        file,
        name,
        dims = length(values),
        storage.mode = "double",
        H5type = if (signed) "H5T_STD_I64LE" else "H5T_STD_U64LE"
    )
    rhdf5::h5write(values, file, name)
}
mask_path <- "/assays/dna_variants/layers/FILTER_MASK"

test_that("whole numbers keep their digits when converted to character", {
    expect_identical(
        .as_character_exact(c(100000, 2^40, 1.5, NA, 7)),
        c("100000", "1099511627776", "1.5", NA, "7")
    )
    expect_identical(.as_character_exact(c(1L, 100000L, NA)), c("1", "100000", NA))
    expect_identical(.as_character_exact(c("a", "1e+05")), c("a", "1e+05"))
    expect_identical(.as_character_exact(factor(c("x", "y"))), c("x", "y"))
})

test_that("64-bit integers are read exactly, without warning or NA", {
    file <- new_h5()
    rhdf5::h5createGroup(file, "/ca")
    write_int64(file, "/ca/pos", c(7, 100000, 2^40))
    write_int64(file, "/ca/unsigned", c(0, 2^40), signed = FALSE)

    # The fixture triggers the former behaviour of a plain h5read()
    expect_true(anyNA(suppressWarnings(rhdf5::h5read(file, "/ca/pos"))))

    expect_no_warning(values <- .h5read_char(file, "/ca/pos"))
    expect_identical(values, c("7", "100000", "1099511627776"))
    expect_identical(.h5read_char(file, "/ca/unsigned"), c("0", "1099511627776"))
    expect_identical(.h5read_char(file, "/ca/absent", default = "none"), "none")
})

test_that("metadata counters above 2^31 are read exactly", {
    file <- new_h5()
    rhdf5::h5createGroup(file, "/assays")
    rhdf5::h5createGroup(file, "/assays/dna_variants")
    rhdf5::h5createGroup(file, "/assays/dna_variants/metadata")
    group <- "/assays/dna_variants/metadata"
    write_int64(file, paste0(group, "/n_bases_r1"), 6e9)
    write_int64(file, paste0(group, "/n_cells"), 1313)
    rhdf5::h5write("panel", file, paste0(group, "/panel"))

    expect_no_warning(meta <- .h5_read_metadata_group(file, group))
    expect_identical(meta$n_bases_r1, 6e9)
    expect_identical(meta$n_cells, 1313)
    expect_identical(meta$panel, "panel")
})

test_that("a type that HDF5Array reads is not read in memory", {
    file <- new_h5()
    rhdf5::h5createGroup(file, "/assays")
    rhdf5::h5createGroup(file, "/assays/dna_variants")
    rhdf5::h5createGroup(file, "/assays/dna_variants/layers")
    rhdf5::h5createDataset(
        file,
        mask_path,
        dims = c(6, 4),
        storage.mode = "integer",
        H5type = "H5T_STD_U8LE",
        chunk = c(3, 2)
    )
    values <- matrix(c(0L, 1L), nrow = 6, ncol = 4)
    rhdf5::h5write(values, file, mask_path)

    expect_no_message(mask <- .h5_delayed(file, mask_path))
    expect_equal(dim(mask), c(6L, 4L))
    expect_equal(as.integer(as.matrix(mask)), as.integer(values))
    expect_error(.h5_delayed(file, "/assays/absent"), "Dataset not found")
})

test_that("an HDF5 boolean (enumeration) is read in memory as the right logical matrix", {
    fixture <- test_path("fixtures", "filter_mask_bool.h5")
    skip_if_not(file.exists(fixture), "fixture not available")
    skip_if(
        !inherits(try(HDF5Array::HDF5Array(fixture, mask_path), silent = TRUE), "try-error"),
        "HDF5Array reads HDF5 booleans lazily in this version"
    )

    # Written by h5py: variant j (0-based), cell i (0-based) is TRUE iff (i + j) %% 7 == 0
    expect_message(
        mask <- .h5_delayed(fixture, mask_path),
        "cannot read lazily.*reading it into memory"
    )
    expect_s4_class(mask, "DelayedMatrix")
    expect_equal(dim(mask), c(12L, 20L)) # variants x cells
    values <- as.matrix(mask)
    expect_type(values, "logical")
    expect_false(anyNA(values))
    expected <- outer(0:11, 0:19, function(j, i) (i + j) %% 7 == 0)
    expect_identical(unname(values), expected)
    expect_identical(sum(values), 34L)
})

test_that("missing values after the in-memory read are reported", {
    local_mocked_bindings(
        h5read = function(...) matrix(c(1, NA, 3, 4), 2),
        .package = "rhdf5"
    )
    expect_warning(
        suppressMessages(.h5_read_in_memory("file.h5", "/layers/x", "reason")),
        "1 missing value"
    )
})

test_that("unrecognised enumeration labels fail instead of being guessed", {
    local_mocked_bindings(
        h5read = function(...) {
            f <- factor(c("red", "blue", "red", "blue"))
            dim(f) <- c(2L, 2L)
            f
        },
        .package = "rhdf5"
    )
    expect_error(
        suppressMessages(.h5_read_in_memory("file.h5", "/layers/x", "reason")),
        "unrecognised enumeration labels"
    )
})
