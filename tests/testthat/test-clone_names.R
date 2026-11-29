# One name per genotype signature, shared by the native and the COMPASS clones
# (R/utils_clone_names.R). Fixture: helper-synthetic.R. Native clones of
# precompass_origin_object() (origin_native_clones()): clone_01 all WT (c1, d1),
# clone_02 HET-HET-WT-HOM (c7), clone_03 HET-HET-WT-WT (d2), clone_04 HET-WT-WT-WT
# (c4), clone_05 WT-HET-WT-WT (c3). COMPASS nodes (write_fake_compass_output()):
# node 0 all WT (c1-c3), node 1 HET-WT-WT-WT (c4-c6), node 2 HET-HET-WT-HOM (c7, c8).

# COMPASS output with nodes of our own (rows: nodes 0-2, columns: v1-v4)
write_compass_nodes <- function(prefix, nodes) {
    write_fake_compass_output(prefix)
    header <- paste(c("node", "KIT", "KIT", "TP53", "TP53"), collapse = "\t")
    rows <- paste(rownames(nodes), apply(nodes, 1, paste, collapse = "\t"), sep = "\t")
    writeLines(c(header, rows), paste0(prefix, "_nodes_genotypes.tsv"))
    invisible(prefix)
}
run_fake_compass <- function(obj, nodes = NULL) {
    prefix <- file.path(withr::local_tempdir(.local_envir = parent.frame()), "fake")
    if (is.null(nodes)) {
        write_fake_compass_output(prefix)
    } else {
        write_compass_nodes(prefix, nodes)
    }
    suppressMessages(apply_compass_results(
        obj,
        prefix = prefix,
        target_vars = origin_variant_ids()[1:4],
        tree_dot_path = tempfile()
    ))
}
heatmap_clones <- function(obj, use_imputed) {
    generate_dna_variant_heatmap(
        obj,
        obj$variants.filtered,
        heatmap_include_all_samples = FALSE,
        use_imputed = use_imputed,
        show_origin = FALSE
    )$clones
}
named <- function(clones) {
    stats::setNames(as.character(clones), names(clones))[order(names(clones))]
}

test_that("the key of a signature does not depend on the order of the variants", {
    expect_identical(
        clone_signature_key(c("TP53:x:HET & KIT:y:WT", "KIT:y:WT & TP53:x:HET")),
        rep("KIT:y:WT & TP53:x:HET", 2)
    )
})

test_that("known signatures keep their name, the others take the next free number", {
    expect_identical(name_clone_signatures(c("a", "b", "c")), c("clone_01", "clone_02", "clone_03"))
    known <- c(b = "clone_01", z = "clone_04", c = "Blast")
    expect_identical(name_clone_signatures(c("a", "b", "c", "d"), known), c("clone_05", "clone_01", "Blast", "clone_06"))
    expect_identical(name_clone_signatures(character(0), known), character(0))
})

test_that("tied clones get the same names whatever the order of the variants", {
    ngt <- matrix(
        c(1L, 1L, 0L, 0L, 0L, 0L, 1L, 1L),
        ncol = 2,
        dimnames = list(c("a", "b", "c", "d"), c("v1", "v2"))
    )
    variants <- data.frame(variant_id = c("G1:v1", "G2:v2"))
    forward <- generate_clonal_labels(ngt, variants)$cell_metadata
    reverse <- generate_clonal_labels(ngt[, 2:1], variants[2:1, , drop = FALSE])$cell_metadata
    expect_identical(
        forward$clonal_cluster_id[order(forward$cell_barcode)],
        reverse$clonal_cluster_id[order(reverse$cell_barcode)]
    )
    # Ties broken by the key: "G1:v1:HET" comes before "G1:v1:WT"
    expect_identical(forward$clonal_cluster_id, c("clone_01", "clone_01", "clone_02", "clone_02"))
})

test_that("the native clones start the table of the names", {
    obj <- precompass_origin_object()
    clones <- build_native_clones(obj, obj$variants.filtered)
    expect_identical(named(clones), named(origin_native_clones()))
    expect_identical(obj$dna.clones_pre_compass, obj$dna.clones)
    expect_identical(obj$dna_clone_names$Source, rep("native", 5))
    expect_identical(obj$dna_clone_names$Clone, sprintf("clone_%02d", 1:5))
    # No cell with all its calls: no clone, no table
    masked <- precompass_origin_object()
    experiment <- masked$mae[["dna_variants"]]
    SummarizedExperiment::assay(experiment, "variant_filter_mask")[1, ] <- 1L
    masked$mae[["dna_variants"]] <- experiment
    expect_null(build_native_clones(masked, masked$variants.filtered))
    expect_null(masked$dna_clone_names)
})

test_that("a COMPASS clone takes the name of the native clone with the same genotype", {
    obj <- precompass_origin_object()
    build_native_clones(obj, obj$variants.filtered)
    run_fake_compass(obj)

    # node 0 = native clone_01, node 1 = native clone_04 (c4), node 2 = native clone_02 (c7);
    # numbered by their own sizes they would be clone_02, clone_01 and clone_03
    expected <- c(
        c1 = "clone_01", c2 = "clone_01", c3 = "clone_01",
        c4 = "clone_04", c5 = "clone_04", c6 = "clone_04",
        c7 = "clone_02", c8 = "clone_02"
    )
    expect_identical(named(obj$dna.clones), expected)
    expect_identical(obj$dna_clone_names$Source, rep("native", 5)) # no genotype of COMPASS only

    # Both views of the DNA heatmap give the same name to the same genotype
    expect_identical(named(heatmap_clones(obj, use_imputed = TRUE)), expected)
    expect_identical(
        named(heatmap_clones(obj, use_imputed = FALSE)),
        c(c1 = "clone_01", c3 = "clone_05", c4 = "clone_04", c7 = "clone_02")
    )

    # One colour per name, for the clones of both views
    colours <- obj$dna_clone_colors[sprintf("clone_%02d", 1:5)]
    expect_false(anyNA(colours))
    expect_length(unique(colours), 5L)
})

test_that("a genotype that only COMPASS sees takes the next free number", {
    obj <- precompass_origin_object()
    build_native_clones(obj, obj$variants.filtered)
    nodes <- rbind(
        "Node 0" = c(0L, 0L, 0L, 0L),
        "Node 1" = c(0L, 0L, 1L, 0L), # TP53 only: no native clone has it
        "Node 2" = c(1L, 1L, 0L, 2L)
    )
    run_fake_compass(obj, nodes)
    expect_identical(as.character(obj$dna.clones[c("c1", "c4", "c7")]), c("clone_01", "clone_06", "clone_02"))
    expect_identical(obj$dna_clone_names$Source, c(rep("native", 5), "compass"))
    expect_identical(named(heatmap_clones(obj, use_imputed = TRUE)), named(obj$dna.clones))

    # Without the COMPASS results, only the native names stay
    drop_compass_results(obj)
    expect_identical(obj$dna_clone_names$Source, rep("native", 5))
})

test_that("a renamed clone keeps its name in the native and the COMPASS views", {
    local_mocked_bindings(trigger = function(...) invisible(NULL), .package = "gargoyle")

    # Renamed after COMPASS
    obj <- precompass_origin_object()
    build_native_clones(obj, obj$variants.filtered)
    run_fake_compass(obj)
    obj$update_dna_clone_names("clone_04", "Blast")
    expect_identical(as.character(obj$dna.clones[c("c4", "c5", "c6")]), rep("Blast", 3))
    expect_identical(as.character(obj$dna.clones_pre_compass["c4"]), "Blast")
    expect_identical(
        as.character(heatmap_clones(obj, use_imputed = TRUE)[c("c1", "c4", "c5", "c6")]),
        c("clone_01", "Blast", "Blast", "Blast")
    )
    # The native view keeps the native clones (it used to draw the COMPASS ones after a renaming)
    expect_identical(
        named(heatmap_clones(obj, use_imputed = FALSE)),
        c(c1 = "clone_01", c3 = "clone_05", c4 = "Blast", c7 = "clone_02")
    )

    # Renamed before COMPASS: COMPASS takes the name
    obj <- precompass_origin_object()
    build_native_clones(obj, obj$variants.filtered)
    obj$update_dna_clone_names("clone_01", "Normal")
    run_fake_compass(obj)
    expect_identical(as.character(obj$dna.clones[c("c1", "c2", "c3")]), rep("Normal", 3))
})


test_that("tiny native clones take no colour of their own", {
    compass <- factor(c(rep("clone_01", 50), rep("clone_02", 30), rep("clone_03", 20)))
    # Two large native clones and 150 native clones of one cell each, out of 1,000 cells
    native <- factor(c(rep("clone_01", 400), rep("clone_04", 50), sprintf("clone_%03d", 100:249)))
    expect_identical(
        clone_palette_names(compass, native, n_cells = 1000),
        c("clone_01", "clone_02", "clone_03", "clone_04")
    )
    expect_identical(clone_palette_names(compass, NULL, n_cells = 1000), levels(compass))
    # "small" never takes a colour
    small <- factor(c(rep("small", 500), rep("clone_05", 20)))
    expect_identical(clone_palette_names(compass, small, n_cells = 1000), c(levels(compass), "clone_05"))
    # The COMPASS clones keep distinct colours whatever the number of tiny native clones
    colours <- generate_clone_palette(clone_palette_names(compass, native, n_cells = 1000))
    expect_length(unique(colours[levels(compass)]), 3L)
})
