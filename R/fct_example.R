# The environment that keeps the example object for the session
.example_cache <- new.env(parent = emptyenv())

#' An example ScIGMA object
#'
#' @description
#' A small, complete analysis of the example data of the package, built with the
#' steps that the package exports, for the examples of the help pages and the
#' vignette. It is computed when first asked for (about ten seconds) and kept for
#' the rest of the session.
#'
#' @details
#' The example data (`inst/extdata/ScIGMA_example.h5`) are a subset of the public
#' dataset "4 Cell Line Mix for SNV, CNV, and Protein Multi-omics Analysis"
#' (Mission Bio, Tapestri; Zenodo, DOI 10.5281/zenodo.24992360; licence CC BY-SA
#' 4.0): 400 of its 1,313 cells, 1,000 of its 27,719 variants, its 127 amplicons,
#' its 10 antibodies and 2,000 empty droplets. The script
#' `system.file("scripts", "make_example_data.R", package = "ScIGMA")` makes them;
#' the annotation of the variants (`ScIGMA_example_vep.rds`) was fetched once from
#' the Ensembl VEP service so that the example needs no network.
#'
#' The object is the result of: [read_tapestri_h5()]; [filter_annotate_variants()]
#' (`min_cell_pt = 50`, `min_mut_cell_pt = 1`); [select_variants()] with the four
#' TP53 variants that tell the cell lines apart; [run_cnv_analysis()] (reference
#' clone `clone_03`, the one with none of the four variants, which is the TOM-1
#' cell line, taken as diploid: see the vignette);
#' [run_compass_inference()] (one chain of 300 steps, seed 42, which is short on
#' purpose: use 1,800 steps or more for an analysis); [run_protein_pca()] (NSP);
#' [run_protein_umap()]; [run_protein_clustering()] (resolution 0.2) and two gates
#' made with [set_protein_gates()] (the cells above the median of CD19, and of
#' CD34). Do not modify the object that is returned: it is shared by the calls of
#' the session; ask for a new one with `refresh = TRUE`.
#'
#' @param refresh Logical. Recompute the object instead of returning the one that
#'   the session already has.
#' @return A `ScIGMA_object`, see [ScIGMA_object].
#' @examples
#' obj <- example_scigma_object()
#' obj$mae
#' table(obj$dna.clones)
#' @export
example_scigma_object <- function(refresh = FALSE) {
    if (!isTRUE(refresh) && !is.null(.example_cache$object)) {
        return(.example_cache$object)
    }
    h5_file <- system.file("extdata", "ScIGMA_example.h5", package = "ScIGMA", mustWork = TRUE)
    vep_file <- system.file("extdata", "ScIGMA_example_vep.rds", package = "ScIGMA", mustWork = TRUE)
    progress <- pbapply::pboptions(type = "none")
    on.exit(pbapply::pboptions(progress), add = TRUE)

    # The progress messages of the steps are not wanted here
    muffle_conditions(messages = ".", {
        obj <- read_tapestri_h5(h5_file, sample_name = "ScIGMA_example")
        obj <- filter_annotate_variants(
            obj,
            min_cell_pt = 50,
            min_mut_cell_pt = 1,
            annotation = readRDS(vep_file)
        )
        obj <- select_variants(obj, c(
            "TP53:chr17:7577581:A/G", "TP53:chr17:7578176:C/T",
            "TP53:chr17:7578211:C/T", "TP53:chr17:7578523:T/TG"
        ))
        obj <- run_cnv_analysis(obj, diploid_reference = "clone_03")
        obj <- run_compass_inference(
            obj,
            chains = 1L,
            chain_length = 300L,
            patient_sex = "female",
            seed = 42L
        )
        obj <- run_protein_pca(obj, norm_method = "NSP", seed = 42L)
        obj <- run_protein_umap(obj, seed = 42L)
        obj <- run_protein_clustering(obj, resolution = 0.2, seed = 42L)
    })

    normalized <- as.matrix(SummarizedExperiment::assay(obj$mae[["proteins"]], "normalized"))
    above_median <- function(marker) names(which(normalized[marker, ] > stats::median(normalized[marker, ])))
    obj <- set_protein_gates(obj, list(
        CD19_high = above_median("CD19"),
        CD34_high = above_median("CD34")
    ))

    .example_cache$object <- obj
    obj
}
