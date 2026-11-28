#' @importFrom R6 R6Class
#' @importFrom MultiAssayExperiment MultiAssayExperiment
#' @importFrom DelayedArray DelayedArray realize
#' @importFrom methods show
#' @keywords internal
#' @noRd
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
            gargoyle::trigger("dna_clones_renamed")
            invisible(self)
        },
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
        print = function(...) {
            message("ScIGMA_object (HDF5-backed MultiAssayExperiment wrapper)\n")
            if (!is.null(self$mae)) {
                methods::show(self$mae)
            } else {
                message("Empty object.\n")
            }
            invisible(self)
        },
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

            # `self$mae <- self$mae_raw` above already restores the metadata written
            # at loading time (genome_version, empty_drops_mtx, ...) and drops the
            # ones produced by the analysis (compass, protein_normalize_method).
            invisible(self)
        }
    )
)
