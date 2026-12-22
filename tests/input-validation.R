library(dendroMixR)

expect_error <- function(expr, pattern) {
    error <- tryCatch({ force(expr); NULL }, error = identity)
    stopifnot(inherits(error, "error"), grepl(pattern, conditionMessage(error), fixed = TRUE))
}
p <- c(.4, .6)
m <- c(-1, 2)
for (bad in list(numeric(), 1, c(0, 1), c(-.1, 1.1), c(NA, 1),
                 c(Inf, 1), c(.4, .5), c(1, 1), c(TRUE, FALSE),
                 c(".4", ".6"), c(.4, .6) + 0i, matrix(p, 2))) {
    expect_error(dendrogram_mixing(bad, m), "'ps'")
}
for (bad in list(c(0, NA), c(0, Inf), c("a", "b"), c(0, 1, 2),
                 matrix(numeric(), 2, 0), list(0:1, 2), list(0, "a"),
                 array(1:4, c(2, 1, 2)), data.frame(x = m))) {
    expect_error(dendrogram_mixing(p, bad), "'thetas'")
}
for (bad in list(1, c(1, 0), c(1, -1), c(1, NA), c(1, Inf),
                 list(1, 1:2), list(1, NA), c("1", "2"))) {
    expect_error(dendrogram_mixing(p, m, bad), "'sigmas'")
}
means <- cbind(m, m + 1)
for (bad in list(c(1, 2), list(diag(2)), list(diag(2), diag(3)),
                 list(diag(2), matrix(c(1, 0, .1, 1), 2)),
                 list(diag(2), diag(c(1, 0))),
                 list(diag(2), diag(c(1, -1))),
                 list(diag(2), matrix(NA_real_, 2, 2)))) {
    expect_error(dendrogram_mixing(p, means, bad), "'sigmas")
}
# Equivalent documented input forms must produce the same measure path.
a <- dendrogram_mixing(p, m, c(1, 2))
b <- dendrogram_mixing(p, as.list(m), list(1, matrix(2, 1, 1)))
stopifnot(isTRUE(all.equal(a$Gs, b$Gs)), identical(a$hc$height, b$hc$height))
a <- dendrogram_mixing(p, means, list(diag(2), 2 * diag(2)))
b <- dendrogram_mixing(p, list(means[1, ], means[2, ]), list(diag(2), 2 * diag(2)))
stopifnot(isTRUE(all.equal(a$Gs, b$Gs)))
rounded <- dendrogram_mixing(p * (1 + 1e-10), m)
stopifnot(abs(sum(rounded$Gs[[1]]$ps) - 1) < 1e-15)
S <- matrix(c(1, .2, .2 + 1e-10, 1), 2)
a <- dendrogram_mixing(p, means, list(S, diag(2)))
stopifnot(isSymmetric(a$Gs[[1]]$sigmas[[1]]))
# Duplicated atoms and tied costs are valid inputs, not validation failures.
a <- dendrogram_mixing(rep(1/3, 3), c(0, 0, 1))
stopifnot(a$hc$height[1] == 0)
expect_error(plot_dendrogram_mixing(NULL), "'dmm'")
for (bad in list(NA, Inf, 0, 2, 1.5, c(1, 2), "1")) {
    expect_error(plot_dendrogram_mixing(a, dim = bad), "'dim'")
}
