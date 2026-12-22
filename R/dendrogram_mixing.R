#' Main function for dendrogram-based mixing
#'
#' This function performs dendrogram-based hierarchical clustering
#' for mixture model parameters.
#'
#' @param ps A finite numeric vector of at least two strictly positive mixture
#'   weights summing to one. Sums within `1e-8` of one are normalized to remove
#'   rounding error. Remove zero-weight components before calling this function.
#' @param thetas Finite component means: a numeric vector for one-dimensional
#'   data, a numeric matrix with one row per component, or a list of numeric
#'   vectors of equal length (one vector per component).
#' @param sigmas Optional component variances/covariances. For one-dimensional
#'   data, supply a positive numeric vector or a list of positive scalars or
#'   1-by-1 matrices. For multivariate data, supply a list of symmetric positive
#'   definite numeric matrices of the same dimension as the means. Matrices
#'   symmetric to relative tolerance `1e-8` are explicitly symmetrized.
#'
#' @return A list containing hierarchical clustering results (`hc`),
#'   intermediate mixing measures (`Gs`), and merge history (`merge_pair`).
#'   `hc$height` contains the individual merge costs in merge order, as in
#'   [stats::hclust()]. `Gs[[1]]` is the input measure and `Gs[[s + 1]]` is the
#'   measure after `s` merges. Its cumulative merge cost is
#'   `sum(hc$height[seq_len(s)])`, with zero cost at the input level.
#' @details Gaussian location-scale merge costs can decrease between successive
#'   merges. Consequently, `stats::cutree(hc, k = ...)` can be used to obtain a
#'   partition, but `stats::cutree(hc, h = ...)` requires monotone heights and
#'   may fail. [plot_dendrogram_mixing()] displays cumulative merge costs,
#'   which are nondecreasing, rather than the individual costs in `hc$height`.
#' @export
dendrogram_mixing <- function(ps, thetas, sigmas=NULL) {
     inputs <- validate_mixing_inputs(ps, thetas, sigmas)
     ps <- inputs$ps
     thetas <- inputs$thetas
     sigmas <- inputs$sigmas

     if(is.null(sigmas)==TRUE){
          if (ncol(thetas)==1){
               ## 1d strong identifiability
               return(dendrogram_mixing_1d_strong(ps, thetas[, 1]))
          } else {
               ## multi-dimensional strong identifiability
               return(dendrogram_mixing_multid_strong(ps, thetas))
          }
     }

     if(is.null(sigmas)==FALSE){
          if (ncol(thetas)==1){
               ## 1d location-scale Gaussian (weak identifiable)
               return(dendrogram_mixing_1d_weak(ps, thetas[, 1], sigmas))
          } else {
               ## multi-dimensional location-scale Gaussian (weak identifiable)
               return(dendrogram_mixing_multid_weak(ps, thetas, sigmas))
          }
     }
}

# Validate once at the public boundary, before any merge arithmetic.
validate_mixing_inputs <- function(ps, thetas, sigmas) {
     real_numeric <- function(x) is.numeric(x) && !is.complex(x)
     numeric_vector <- function(x) real_numeric(x) && is.null(dim(x))
     fail <- function(message) stop(message, call. = FALSE)
     tolerance <- 1e-8

     if (!numeric_vector(ps) || length(ps) < 2L ||
         any(!is.finite(ps)) || any(ps <= 0)) {
          fail("'ps' must be a finite numeric vector of at least two strictly positive weights; remove zero-weight components.")
     }
     total <- sum(ps)
     if (!is.finite(total) || abs(total - 1) > tolerance) {
          fail("'ps' must sum to one (absolute tolerance 1e-8).")
     }
     ps <- ps / total
     K <- length(ps)

     if (is.list(thetas) && !is.data.frame(thetas)) {
          valid <- vapply(thetas, function(x) numeric_vector(x) &&
                               length(x) > 0L && all(is.finite(x)), logical(1))
          if (length(thetas) != K || !all(valid) ||
              length(unique(lengths(thetas))) != 1L) {
               fail("'thetas' must contain one finite numeric vector of equal positive length per component.")
          }
          thetas <- do.call(rbind, thetas)
     } else if (numeric_vector(thetas)) {
          thetas <- matrix(thetas, ncol = 1L)
     }
     if (!is.matrix(thetas) || !real_numeric(thetas) ||
         nrow(thetas) != K || ncol(thetas) < 1L || any(!is.finite(thetas))) {
          fail("'thetas' must be finite numeric means with one row per component and at least one column.")
     }
     d <- ncol(thetas)
     if (is.null(sigmas)) return(list(ps = ps, thetas = thetas, sigmas = NULL))

     if (d == 1L) {
          if (is.list(sigmas) && !is.data.frame(sigmas)) {
               valid <- vapply(sigmas, function(x) real_numeric(x) &&
                                    length(x) == 1L &&
                                    (is.null(dim(x)) || identical(dim(x), c(1L, 1L))), logical(1))
               if (length(sigmas) != K || !all(valid)) {
                    fail("'sigmas' must contain one positive scalar variance or 1-by-1 matrix per component.")
               }
               sigmas <- unlist(sigmas, use.names = FALSE)
          }
          if (!numeric_vector(sigmas) || length(sigmas) != K ||
              any(!is.finite(sigmas)) || any(sigmas <= 0)) {
               fail("'sigmas' must contain one finite strictly positive variance per component.")
          }
     } else {
          if (!is.list(sigmas) || is.data.frame(sigmas) || length(sigmas) != K) {
               fail("'sigmas' must be a list of one covariance matrix per component.")
          }
          for (i in seq_len(K)) {
               S <- sigmas[[i]]
               if (!is.matrix(S) || !real_numeric(S) ||
                   !identical(dim(S), c(d, d)) || any(!is.finite(S))) {
                    fail(sprintf("'sigmas[[%d]]' must be a finite numeric %d-by-%d covariance matrix.", i, d, d))
               }
               scale <- max(abs(S))
               if (scale == 0 || max(abs(S / scale - t(S) / scale)) > tolerance) {
                    fail(sprintf("'sigmas[[%d]]' must be symmetric and positive definite.", i))
               }
               S <- S / 2 + t(S) / 2
               if (inherits(tryCatch(chol(S), error = function(e) e), "error")) {
                    fail(sprintf("'sigmas[[%d]]' must be positive definite.", i))
               }
               sigmas[[i]] <- S
          }
     }
     list(ps = ps, thetas = thetas, sigmas = sigmas)
}
