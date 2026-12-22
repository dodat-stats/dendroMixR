library(dendroMixR)

# Optional dependency: test real fitted inputs when mclust is installed.
if (requireNamespace("mclust", quietly = TRUE)) {
    library(mclust)
    set.seed(1009)
    for (d in c(1L, 2L, 4L)) {
        n <- 600L
        groups <- sample(c(-1, 1), n, replace = TRUE)
        x <- matrix(rnorm(n * d), n, d) + 2 * groups
        for (K in c(2L, 6L)) {
            fit <- Mclust(if (d == 1L) as.vector(x) else x, G = K,
                          modelNames = if (d == 1L) "V" else "VVV", verbose = FALSE)
            stopifnot(length(fit$parameters$pro) == K)
            means <- if (d == 1L) fit$parameters$mean else t(fit$parameters$mean)
            covs <- if (d == 1L) fit$parameters$variance$sigmasq else
                lapply(seq_len(K), function(j) fit$parameters$variance$sigma[, , j])
            obj <- dendrogram_mixing(fit$parameters$pro, means, covs)
            stopifnot(length(obj$Gs) == K, length(obj$hc$height) == K - 1L,
                      all(is.finite(obj$hc$height)), all(obj$hc$height >= 0),
                      length(unique(stats::cutree(obj$hc, k = K))) == K)
            # Merging must preserve the fitted distribution's first two moments.
            moments <- function(g) {
                mu <- as.matrix(g$thetas)
                list(mean = colSums(mu * g$ps),
                     second = Reduce(`+`, lapply(seq_along(g$ps), function(j)
                         g$ps[j] * (tcrossprod(mu[j, ]) +
                             if (d == 1L) g$sigmas[j] else g$sigmas[[j]]))))
            }
            initial <- moments(obj$Gs[[1]])
            for (g in obj$Gs) stopifnot(isTRUE(all.equal(initial, moments(g), tolerance = 1e-10)))
            if (requireNamespace("ggplot2", quietly = TRUE)) {
                plotted <- ggplot2::ggplot_build(plot_dendrogram_mixing(obj, dim = d))
                stopifnot(length(plotted$data) > 0L)
            }
        }
    }
    cat("Six mclust fits passed in dimensions 1, 2, and 4, including plot construction.\n")
}
