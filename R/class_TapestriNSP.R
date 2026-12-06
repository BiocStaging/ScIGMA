# Translated into R from the Python module missionbio/demultiplex/protein/nsp.py
# of missionbio.demultiplex 6.8.0 (Mission Bio, Inc.; package metadata: MIT
# and GPL-3), classes NSP and ExpressionProfile. See inst/COPYRIGHTS.

# R6 and other dependencies are loaded via the package namespace

# =========================================================================
# CLASS : ExpressionProfile
# =========================================================================
#' Density profile of one antibody
#'
#' @description
#' An R6 class that estimates the density of a numeric vector, here the
#' arcsinh-transformed protein counts of one antibody over the cells, and lists
#' its local maxima (peaks) and local minima (valleys). It is the building block
#' of the search for a scaling factor of \code{\link{NSP}}.
#'
#' @details
#' The values are divided by their maximum and their Gaussian kernel density is
#' estimated on \code{NUM_BINS} points with \code{stats::density(cut = 1)}. A
#' grid point is a peak (a valley) when its density is the maximum (the minimum)
#' of a window of half a bandwidth on each side and when more than five cells lie
#' within two bandwidths of it. The positions of the peaks and valleys are given
#' back on the scale of the input. The calls are \code{ExpressionProfile$new(bandwidth)}
#' and \code{fit(expression)}, which returns the object invisibly so that calls
#' can be chained.
#'
#' The class is a translation into R of the Python class
#' \code{ExpressionProfile} of the module
#' \code{missionbio/demultiplex/protein/nsp.py} of the Mission Bio package
#' missionbio.demultiplex 6.8.0 (see the file COPYRIGHTS).
#'
#' @field NUM_BINS Number of points of the density grid (1000).
#' @field bandwidth Bandwidth of the Gaussian kernel, on the normalised scale
#'   (0.02 by default).
#' @field expression_ The values given to \code{fit()}.
#' @field liklihood_ Density on the grid. The name keeps the spelling of the field.
#' @field grid_ Points of the density grid inside the range of the values.
#' @field peaks_ Data frame of the peaks: \code{x} (position, on the scale of the
#'   input) and \code{p} (density).
#' @field valleys_ Data frame of the valleys, with the same columns.
#'
#' @return An \code{ExpressionProfile} object (R6).
#' @examples
#' set.seed(1)
#' # Two populations of cells: low and high counts of one antibody
#' counts <- c(rpois(150, 2), rpois(150, 200))
#' profile <- ExpressionProfile$new(bandwidth = 0.02)
#' profile$fit(asinh(counts))
#' profile$peaks_
#' profile$valleys_
#' @export
ExpressionProfile <- R6Class(
    "ExpressionProfile",
    public = list(
        NUM_BINS = 1000,
        bandwidth = NULL,
        expression_ = NULL,
        liklihood_ = NULL,
        grid_ = NULL,
        peaks_ = NULL,
        valleys_ = NULL,

        #' @description Create a profile.
        #' @param bandwidth Bandwidth of the Gaussian kernel, on the normalised
        #'   scale (values divided by their maximum).
        #' @return A new `ExpressionProfile` object.
        initialize = function(bandwidth = 0.02) {
            self$bandwidth <- bandwidth
        },

        #' @description Estimate the density of the values and list its peaks and
        #'   valleys.
        #' @param expression Numeric vector, one value per cell (all non-negative
        #'   for the normalisation by the maximum to make sense).
        #' @return The object, invisibly. The results are in `peaks_`, `valleys_`,
        #'   `grid_` and `liklihood_`.
        fit = function(expression) {
            self$expression_ <- expression
            expr_max <- max(expression)
            expr_norm <- if (expr_max == 0) expression else expression / expr_max

            kde <- stats::density(
                expr_norm,
                bw = self$bandwidth,
                kernel = "gaussian",
                n = self$NUM_BINS,
                cut = 1
            )

            filt <- (kde$x >= min(expr_norm)) & (kde$x <= max(expr_norm))
            grid <- kde$x[filt]
            likelihood <- kde$y[filt]

            # Row of an extremum, or NULL when too few cells lie around it
            extremum_row <- function(index) {
                center <- grid[index]
                num_cells <- sum(
                    expr_norm > (center - 2 * self$bandwidth) &
                        expr_norm < (center + 2 * self$bandwidth)
                )
                if (num_cells > 5) {
                    data.frame(x = center * expr_max, p = likelihood[index])
                } else {
                    NULL
                }
            }

            half_window_size <- as.integer(self$bandwidth / (grid[2] - grid[1]) / 2)

            peak_rows <- list()
            valley_rows <- list()
            for (i in seq_along(grid)) {
                win_start <- max(1, i - half_window_size)
                win_end <- min(length(grid), i + half_window_size)
                window_lik <- likelihood[win_start:win_end]

                if (likelihood[i] == max(window_lik)) {
                    peak_rows <- c(peak_rows, list(extremum_row(i)))
                }
                if (likelihood[i] == min(window_lik)) {
                    valley_rows <- c(valley_rows, list(extremum_row(i)))
                }
            }
            empty <- data.frame(x = numeric(), p = numeric())
            peaks <- do.call(rbind, c(list(empty), peak_rows))
            valleys <- do.call(rbind, c(list(empty), valley_rows))

            self$liklihood_ <- likelihood
            self$grid_ <- grid
            self$peaks_ <- peaks
            self$valleys_ <- valleys
            invisible(self)
        }
    )
)

# =========================================================================
# CLASS : NSP (Noise corrected and Scaled Protein counts)
# =========================================================================
#' Noise corrected and scaled protein counts (NSP)
#'
#' @description
#' An R6 class that normalises the protein read counts of a single-cell
#' experiment (cells x antibodies). It looks for a scaling factor from the peaks
#' of the density of each antibody (\code{\link{ExpressionProfile}}), applies the
#' arcsinh transformation, fits for each cell a two-component Gaussian mixture to
#' separate its signal from its background, and corrects each count for the
#' background and the signal level of its cell.
#'
#' @details
#' \code{transform(reads, scale = NULL)} returns a matrix of the same dimensions
#' as \code{reads}. Cells without any read are kept as rows of zeros, with a
#' warning. When \code{random_state} is given, one seeded stream covers the whole
#' transformation (jitter, subsampling, k-means initialisation) and the random
#' number generator of the session is restored afterwards. Called alone,
#' \code{arcsinh()} draws from the session generator. The fields ending with an
#' underscore hold the intermediate results of the last call to \code{transform()}.
#' The function \code{\link{normalize_protein_nsp}} applies the method to the
#' protein experiment of a ScIGMA object.
#'
#' The class is a translation into R of the Python class
#' \code{NSP} of the module
#' \code{missionbio/demultiplex/protein/nsp.py} of the Mission Bio package
#' missionbio.demultiplex 6.8.0 (see the file COPYRIGHTS).
#'
#' @field jitter Standard deviation of the Gaussian noise added to the counts
#'   before the arcsinh transformation (0.5 by default).
#' @field random_state Integer seed of the transformation, or \code{NULL}.
#' @field sample_size Number of cells used to fit the signal and background
#'   models (\code{Inf}, all the cells, by default).
#' @field max_zero_read_cells Largest share of cells that may have no read left
#'   after scaling for a candidate scale to be kept (0.05 by default).
#' @field scale_ Scaling factor applied by the last call.
#' @field scales_,antibodies_ Candidate scaling factors and the antibodies that support each.
#' @field profiles_ List of the \code{ExpressionProfile} objects, one per antibody.
#' @field subset_ Cells used for the fit.
#' @field reads_ Reads of the cells that have at least one read.
#' @field background_,signal_ Background and signal level of each fitted cell.
#' @field f_sig_,f_back_ Linear functions of the total reads that give the
#'   signal and the background of a cell.
#'
#' @return An \code{NSP} object (R6).
#' @examples
#' set.seed(1)
#' # 60 cells, 3 abundant and 3 scarce antibodies
#' reads <- cbind(
#'     matrix(stats::rpois(60 * 3, lambda = 300), nrow = 60),
#'     matrix(stats::rpois(60 * 3, lambda = 3), nrow = 60)
#' )
#' colnames(reads) <- paste0("AB", 1:6)
#' nsp <- NSP$new(random_state = 1L)
#' normalized <- nsp$transform(reads)
#' dim(normalized)
#' @export
NSP <- R6Class(
    "NSP",
    public = list(
        jitter = NULL,
        random_state = NULL,
        sample_size = NULL,
        max_zero_read_cells = NULL,
        profiles_ = list(),
        subset_ = NULL,
        scale_ = NULL,
        scales_ = NULL,
        antibodies_ = NULL,
        reads_ = NULL,
        background_ = NULL,
        signal_ = NULL,
        f_sig_ = NULL,
        f_back_ = NULL,

        #' @description Create a normaliser.
        #' @param jitter Standard deviation of the Gaussian noise added to the
        #'   counts before the arcsinh transformation.
        #' @param random_state Integer seed of the transformation, or `NULL` to draw
        #'   from the random number generator of the session.
        #' @param sample_size Number of cells used to fit the signal and background
        #'   models (`Inf` for all the cells).
        #' @param max_zero_read_cells Largest share of cells that may have no read
        #'   left after scaling for a candidate scale to be kept.
        #' @return A new `NSP` object.
        initialize = function(
            jitter = 0.5,
            random_state = NULL,
            sample_size = Inf,
            max_zero_read_cells = 0.05
        ) {
            self$jitter <- jitter
            self$random_state <- random_state
            self$sample_size <- sample_size
            self$max_zero_read_cells <- max_zero_read_cells
        },

        #' @description Normalise a matrix of protein read counts.
        #' @param reads Numeric matrix of counts, cells in rows and antibodies in
        #'   columns.
        #' @param scale Scaling factor, or `NULL` to look for it with
        #'   `scaling_factor()`.
        #' @return A numeric matrix with the dimensions of `reads`; the rows of the
        #'   cells without any read are zero.
        transform = function(reads, scale = NULL) {
            # A single seeded stream covers the whole transform (jitter, subsampling
            # and k-means initialisations); the session RNG is restored on exit.
            if (!is.null(self$random_state)) {
                scigma_local_seed(self$random_state)
            }

            self$scale_ <- 1
            self$reads_ <- reads
            self$profiles_ <- list()

            no_reads <- rowSums(reads) == 0
            if (all(no_reads)) {
                return(matrix(0, nrow = nrow(reads), ncol = ncol(reads)))
            }
            if (any(no_reads)) {
                warning(sprintf(
                    "NSP ignored %d cells with 0 protein reads.",
                    sum(no_reads)
                ))
            }

            pos_reads <- reads[!no_reads, , drop = FALSE]
            if (nrow(pos_reads) == 1) {
                normal_counts <- (reads - min(reads)) / max(1, max(reads) - min(reads))
                return(private$expand_to_all_cells(reads, normal_counts))
            }

            if (is.null(scale)) {
                sf <- self$scaling_factor(pos_reads)
                scale <- sf$scale
                if (length(sf$ab) <= ncol(pos_reads) / 2) scale <- 1
            }

            normal_counts <- self$arcsinh(pos_reads / scale)
            total_reads <- log10(rowSums(pos_reads))

            num_cells <- min(self$sample_size, nrow(pos_reads))
            subset <- sample(seq_len(nrow(pos_reads)), num_cells, replace = FALSE)

            message("Fitting GMMs...")
            gmm_res <- private$cell_signal_and_background(normal_counts[
                subset,
                ,
                drop = FALSE
            ])
            signal <- gmm_res$signal
            background <- gmm_res$background

            df_sig <- data.frame(signal = signal, tr = total_reads[subset])
            fit_sig <- lm(signal ~ tr, data = df_sig)

            df_back <- data.frame(background = background, tr = total_reads[subset])
            fit_back <- lm(background ~ tr, data = df_back)

            f_sig <- function(x) coef(fit_sig)[1] + coef(fit_sig)[2] * x
            f_back <- function(x) coef(fit_back)[1] + coef(fit_back)[2] * x

            cell_factor <- f_back(total_reads)
            true_signal <- f_sig(total_reads) - f_back(total_reads)
            ab_factor <- colSums(pos_reads > 0) / nrow(pos_reads)

            normal_counts <- normal_counts - outer(cell_factor, ab_factor, "*")
            normal_counts <- sweep(normal_counts, 1, pmax(true_signal, 1), `/`)

            self$scale_ <- scale
            self$subset_ <- subset
            self$reads_ <- pos_reads
            self$signal_ <- signal
            self$background_ <- background
            self$f_sig_ <- f_sig
            self$f_back_ <- f_back

            return(private$expand_to_all_cells(reads, normal_counts))
        },

        #' @description Look for the scaling factor from the peaks of the density
        #'   of each antibody, after the arcsinh transformation.
        #' @param reads Numeric matrix of counts, cells in rows and antibodies in
        #'   columns.
        #' @param jitter Standard deviation of the Gaussian noise added before the
        #'   arcsinh transformation.
        #' @return A list: `scale` (the scaling factor, 1 when none is found) and
        #'   `ab` (the indices of the antibodies that support it).
        scaling_factor = function(reads, jitter = 0.5) {
            asinh_vals <- self$arcsinh(reads, jitter = jitter)
            bins <- seq(0, 19, by = 1)
            peaks <- private$get_ab_profile_peaks(asinh_vals)

            ps <- private$get_possible_scales(bins, peaks)
            self$scales_ <- ps$scales
            self$antibodies_ <- ps$antibodies

            hs <- private$get_highest_possible_scale(
                reads,
                self$scales_,
                self$antibodies_
            )
            list(scale = hs$scale, ab = hs$ab)
        },

        #' @description Add Gaussian noise to the counts and apply the inverse
        #'   hyperbolic sine.
        #' @param reads Numeric matrix of counts.
        #' @param jitter Standard deviation of the noise; the `jitter` field when
        #'   `NULL`.
        #' @return A numeric matrix with the dimensions of `reads`.
        arcsinh = function(reads, jitter = NULL) {
            # Seeded by transform(); called on its own, it draws from the session RNG.
            jitter <- if (is.null(jitter)) self$jitter else jitter
            noise <- matrix(
                rnorm(length(reads), 0, jitter),
                nrow = nrow(reads),
                ncol = ncol(reads)
            )
            asinh(reads + noise)
        }
    ),

    private = list(
        cell_signal_and_background = function(asinh_reads) {
            pbapply::pboptions(type = "txt")
            means_mat <- do.call(
                rbind,
                pbapply::pblapply(seq_len(nrow(asinh_reads)), function(i) {
                    x <- asinh_reads[i, ]
                    muffle_conditions({
                        km <- kmeans(x, centers = 2)
                        mc <- mclust::Mclust(
                            x,
                            G = 2,
                            modelNames = "V",
                            initialization = list(z = mclust::unmap(km$cluster)),
                            verbose = FALSE
                        )
                        if (is.null(mc)) c(km$centers) else mc$parameters$mean
                    }, warnings = kmeans_convergence_warnings())
                })
            )
            list(
                signal = apply(means_mat, 1, max),
                background = apply(means_mat, 1, min)
            )
        },

        get_ab_profile_peaks = function(asinh) {
            self$profiles_ <- list()
            lapply(seq_len(ncol(asinh)), function(i) {
                prof <- ExpressionProfile$new()
                prof$fit(asinh[, i])
                self$profiles_[[i]] <- prof
                if (nrow(prof$peaks_) > 0) {
                    prof$peaks_$x[prof$peaks_$x > 1]
                } else {
                    numeric(0)
                }
            })
        },

        get_possible_scales = function(bins, peaks) {
            if (all(vapply(peaks, length, integer(1)) == 0)) {
                return(list(scales = numeric(), antibodies = list()))
            }

            bin_ids <- private$get_bin_ids_with_most_peaks(bins, peaks)
            all_scales <- numeric()
            all_antibodies <- list()

            for (b in bin_ids) {
                low_bin <- bins[b]
                high_bin <- bins[b + 1] # Shifted R indexing (bins[1]=0, bins[2]=1)
                p_in_bin <- lapply(peaks, function(p) p[p >= low_bin & p < high_bin])
                n_peaks <- vapply(p_in_bin, length, integer(1))

                if (max(n_peaks) == 1) {
                    sc <- 0
                    ab <- integer()
                    for (i in seq_along(p_in_bin)) {
                        if (length(p_in_bin[[i]]) > 0) {
                            sc <- sc + p_in_bin[[i]][1]
                            ab <- c(ab, i)
                        }
                    }
                    all_scales <- c(all_scales, sinh(sc / length(ab)))
                    all_antibodies <- append(all_antibodies, list(ab))
                } else {
                    sub_bins <- seq(low_bin, high_bin, length.out = 3)
                    sub_res <- private$get_possible_scales(sub_bins, p_in_bin)
                    all_scales <- c(all_scales, sub_res$scales)
                    all_antibodies <- append(all_antibodies, sub_res$antibodies)
                }
            }
            list(scales = all_scales, antibodies = all_antibodies)
        },

        get_highest_possible_scale = function(reads, scales, abs) {
            if (length(scales) == 0) {
                return(list(scale = 1.0, ab = integer()))
            }
            valid <- integer()
            for (i in order(scales)) {
                if (
                    mean(rowSums(round(reads / scales[i])) == 0) <=
                        self$max_zero_read_cells
                ) {
                    valid <- c(valid, i)
                }
            }
            if (length(valid) == 0) {
                return(list(scale = 1.0, ab = integer()))
            }

            n_abs <- vapply(abs[valid], length, integer(1))
            best_idx <- valid[n_abs == max(n_abs)]
            best_idx <- best_idx[length(best_idx)] # Takes the largest (last)
            list(scale = scales[best_idx], ab = abs[[best_idx]])
        },

        get_bin_ids_with_most_peaks = function(bins, peaks) {
            ids <- unlist(lapply(peaks, function(p) unique(findInterval(p, bins))))
            if (length(ids) == 0) {
                return(integer())
            }
            tbl <- table(ids)
            as.integer(names(tbl)[tbl == max(tbl)])
        },

        expand_to_all_cells = function(reads, norm) {
            no_reads <- rowSums(reads) == 0
            if (any(no_reads)) {
                res <- matrix(0, nrow(reads), ncol(reads))
                res[!no_reads, ] <- norm
                return(res)
            }
            norm
        }
    )
)
