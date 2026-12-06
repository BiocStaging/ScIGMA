# The links of the gating tree get one observer each; the list of linked subsets
# is reset when the root is rebuilt, so that a new subset of the same name gets a
# link again.

test_that("each subset of the gating tree gets a working link, also after a reset of the root", {
    obj <- origin_module_object()
    S4Vectors::metadata(obj$mae)$variant_filter <- "filtered"
    protein_flags <- c(
        "dnaVariant_filtered", "compass_completed", "umap_computed", "dataLoaded", "dnaVariant_selected",
        "dna_clones_renamed", "protein_normalized", "launch_umap", "clusters_computed", "gating_updated"
    )
    withCallingHandlers(
        shiny::testServer(
            mod_analysis_Protein_server,
            args = list(ScIGMA_data = obj),
            {
                do.call(gargoyle::init, as.list(protein_flags))
                session$flushReact()
                expect_identical(r_state$current_view, "root")
                expect_true("root" %in% listeners$ids)

                r_state$subsets[["g1"]] <- 1:2
                session$flushReact()
                expect_setequal(listeners$ids, c("root", "g1"))
                session$setInputs(go_g1 = 1)
                expect_identical(r_state$current_view, "g1")

                # Rebuilding the root forgets the subsets and their links
                session$setInputs(reset_root = 1)
                expect_identical(r_state$current_view, "root")
                expect_identical(names(r_state$subsets), "root")
                expect_identical(listeners$ids, "root")

                r_state$subsets[["g2"]] <- 1:3
                session$flushReact()
                session$setInputs(go_g2 = 1)
                expect_identical(r_state$current_view, "g2")
            }
        ),
        warning = function(w) {
            if (grepl("plotly_selected", conditionMessage(w), fixed = TRUE)) invokeRestart("muffleWarning")
        }
    )
})
