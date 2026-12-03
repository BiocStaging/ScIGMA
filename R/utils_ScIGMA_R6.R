#' The ScIGMA object
#'
#' @description
#' An R6 object that holds the data and the results of an analysis. It is
#' created by [read_tapestri_h5()] and passed from one step of the analysis to
#' the next: the functions of the package read and write its fields, and, as for
#' any R6 object, they modify it in place, so that the object that a step returns
#' is the same object. It is not meant to be built by hand.
#'
#' @details
#' The data are in `mae`, a `MultiAssayExperiment::MultiAssayExperiment` with the
#' experiments `dna_variants` (variants x cells; the assays `gt` genotype, `dp`
#' depth, `gq` quality, `vaf` allele frequency and the Tapestri filter mask, and
#' after COMPASS `compass_imputed`), `amplicons` (amplicons x cells, the read
#' `counts`) and `proteins` (antibodies x cells, `counts` and, after
#' [run_protein_pca()], `normalized`). The genotype codes are 0 (reference), 1
#' (heterozygous), 2 (homozygous alternate) and 3 (missing). Large matrices are
#' read lazily from the HDF5 file (`DelayedArray`). The results of COMPASS, the
#' genome build and the empty droplets are in `S4Vectors::metadata(mae)`.
#'
#' The steps of the analysis fill the other fields in this order: the filtering
#' ([filter_annotate_variants()]) annotates the variants; [select_variants()] gives
#' the clones; [run_compass_inference()] replaces `dna.clones` by the COMPASS
#' clones; [run_cnv_analysis()] gives the ploidy of the clones; the protein steps
#' give `seurat_object`.
#'
#' @field mae The `MultiAssayExperiment` described in the details.
#' @field mae_raw The `mae` as it was loaded; `reset_analysis()` restores it.
#' @field backing_files List of the HDF5 files that back the matrices.
#' @field filetype Type of the file the object was read from.
#' @field dna.clones Named factor: the clone of each cell, by barcode. The native
#'   clones before COMPASS, the COMPASS clones after it.
#' @field dna.clones_pre_compass Named factor: the clones built from the native
#'   genotype calls, kept after COMPASS.
#' @field dna_clones_renamed The clones after the user renamed some of them.
#' @field dna_clone_colors Named character vector: the colour of each clone.
#' @field dna_clone_names Data frame (`Signature_Key`, `Clone`, `Source`): one
#'   name per genotype signature, native or COMPASS.
#' @field variants.filtered Data frame: the annotation of the selected variants,
#'   with a `label` column.
#' @field cnv_dp_filtered List: the result of the amplicon and cell filter of the
#'   copy-number analysis (`filtered_cnv_mtx`, `cell_selection`,
#'   `amplicon_selection`, `amplicon_meanCellRead_summary`).
#' @field is_cnv_filtered Logical: whether the copy-number filter was applied.
#' @field cnv.active.clones Named factor: the clones of the cells that the
#'   copy-number analysis uses.
#' @field ploidy.mtx Matrix of the ploidy of each amplicon (rows) in each clone
#'   (columns), relative to the diploid reference clone.
#' @field seurat_object The `Seurat` object of the proteins, with the normalized
#'   counts, the PCA, the neighbour graph and, once computed, the UMAP and the
#'   clusters (`seurat_clusters`).
#' @field protein_gates Named list of character vectors of barcodes, one element
#'   per manual gate of the proteins, see [set_protein_gates()].
#' @field protein_gating_tree List: the state of the gating panel of the
#'   application (gates and their cells).
#' @field umaps List: the quality metrics of the UMAP (`metrics`).
#' @field seed_log Named list: the seed that each random step used.
#' @field analysis_log List: every analysis step that was run, in order, with its
#'   time and parameters.
#' @field analysis_params List: the parameters of the last run of each step.
#'
#' @return A `ScIGMA_object`, an R6 object, as [read_tapestri_h5()] creates it.
#'
#' @importFrom R6 R6Class
#' @importFrom MultiAssayExperiment MultiAssayExperiment
#' @importFrom DelayedArray DelayedArray realize
#' @importFrom methods show
ScIGMA_object <- R6::R6Class(
    classname = "ScIGMA_object",
    public = list(
        mae = NULL,
        mae_raw = NULL, # Original dataset (immutable)
        backing_files = list(),
        filetype = NULL,
        dna.clones = NULL,
        dna_clones_renamed = NULL,
        variants.filtered = NULL,
        ploidy.mtx = NULL,
        is_cnv_filtered = FALSE,
        cnv_dp_filtered = NULL,
        seurat_object = NULL,
        protein_gating_tree = list(),
        umaps = list(),
        cnv.active.clones = NULL,
        dna.clones_pre_compass = NULL,
        dna_clone_colors = NULL,
        # One name per genotype signature, native and COMPASS (see utils_clone_names.R)
        dna_clone_names = NULL,
        protein_gates = NULL,
        seed_log = list(), # Seeds used by the stochastic steps (step = seed)
        # Reproducibility (utils_reproducibility.R): every analysis step run, with its time and parameters
        # (`analysis_log`), and the last parameters of each step (`analysis_params`)
        analysis_log = list(),
        analysis_params = list(),

        #' @description
        #' Records an analysis step and its parameters (see utils_reproducibility.R)
        #' @param step Character. Name of the step (one of `reproducibility_steps()`).
        #' @param params Named list of the parameters of the step.
        record_step = function(step, params = list()) {
            entry <- list(step = step, time = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"), params = params)
            self$analysis_log[[length(self$analysis_log) + 1L]] <- entry
            self$analysis_params[[step]] <- entry
            invisible(self)
        },

        #' @description
        #' Retrieves the empty drops matrix (DelayedArray) if extracted
        get_empty_drops = function() {
            if (!is.null(self$mae) && "empty_drops_mtx" %in% names(S4Vectors::metadata(self$mae))) {
                return(S4Vectors::metadata(self$mae)$empty_drops_mtx)
            }
            warning("No empty drops matrix found in the object.")
            return(NULL)
        },

        #' @description
        #' Renames a clone and synchronizes its color
        update_dna_clone_names = function(old_name, new_name) {
            # Use forcats::fct_recode to safely rename levels and preserve order/integers exactly
            levels_map <- stats::setNames(old_name, new_name)

            if (!is.null(self$dna.clones)) {
                self$dna.clones <- forcats::fct_recode(self$dna.clones, !!!levels_map)
                self$dna_clones_renamed <- self$dna.clones
            }
            if (!is.null(self$dna.clones_pre_compass)) {
                self$dna.clones_pre_compass <- forcats::fct_recode(self$dna.clones_pre_compass, !!!levels_map)
            }
            if (!is.null(self$dna_clone_colors)) {
                names(self$dna_clone_colors)[names(self$dna_clone_colors) == old_name] <- new_name
            }
            # A name is one genotype: the native and the COMPASS views both take the new name
            if (!is.null(self$dna_clone_names)) {
                self$dna_clone_names$Clone[self$dna_clone_names$Clone == old_name] <- new_name
            }
            if (is.function(self$record_step)) {
                self$record_step("clone_rename", list(old_name = old_name, new_name = new_name))
            }
            # Outside a Shiny session (a script, reproduce.R) there is nothing to notify
            if (!is.null(shiny::getDefaultReactiveDomain())) {
                gargoyle::trigger("dna_clones_renamed")
            }
            invisible(self)
        },
        #' @description Create an object.
        #' @param mae A `MultiAssayExperiment`, or `NULL`.
        #' @param mae_raw The `MultiAssayExperiment` as loaded; `mae` when `NULL`.
        #' @param backing_files List of the HDF5 files that back the matrices.
        #' @param filetype Type of the file the data come from.
        #' @param seurat_object A `Seurat` object of the proteins, or `NULL`.
        #' @return A new `ScIGMA_object`.
        initialize = function(mae = NULL,
                                mae_raw = NULL,
                                backing_files = list(),
                                filetype = NULL,
                                seurat_object = NULL) {
            if (!is.null(mae) && !inherits(mae, "MultiAssayExperiment")) {
                stop("mae must be a MultiAssayExperiment object.")
            }
            self$mae <- mae
            self$mae_raw <- if (is.null(mae_raw)) mae else mae_raw
            self$backing_files <- backing_files
            self$filetype <- filetype
            self$seurat_object <- seurat_object
        },
        #' @description Print the `MultiAssayExperiment` of the object.
        #' @param ... Not used.
        #' @return The object, invisibly.
        print = function(...) {
            message("ScIGMA_object (HDF5-backed MultiAssayExperiment wrapper)\n")
            if (!is.null(self$mae)) {
                methods::show(self$mae)
            } else {
                message("Empty object.\n")
            }
            invisible(self)
        },
        #' @description Go back to the data as they were loaded: the results of
        #'   every step (clones, copy number, proteins, gates, seeds) are removed
        #'   and `mae` is restored from `mae_raw`.
        #' @return The object, invisibly.
        reset_analysis = function() {
            if (!is.null(self$mae_raw)) {
                self$mae <- self$mae_raw
            }

            self$dna.clones <- NULL
            self$dna_clones_renamed <- NULL
            self$variants.filtered <- NULL
            self$ploidy.mtx <- NULL
            self$cnv_dp_filtered <- NULL
            self$is_cnv_filtered <- FALSE
            self$seurat_object <- NULL
            self$protein_gating_tree <- list()
            self$umaps <- list()
            self$cnv.active.clones <- NULL
            self$dna.clones_pre_compass <- NULL
            self$dna_clone_colors <- NULL
            self$dna_clone_names <- NULL
            self$protein_gates <- NULL
            self$seed_log <- list()
            # The loading step stays: the file is the same
            self$analysis_params <- self$analysis_params["load"]
            self$analysis_params <- self$analysis_params[!vapply(self$analysis_params, is.null, logical(1))]
            if (length(self$analysis_log) > 0L) {
                self$analysis_log[[length(self$analysis_log) + 1L]] <- list(
                    step = "reset", time = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"), params = list()
                )
            }

            # `self$mae <- self$mae_raw` above already restores the metadata written
            # at loading time (genome_version, empty_drops_mtx, ...) and drops the
            # ones produced by the analysis (compass, protein_normalize_method).
            invisible(self)
        }
    )
)
