# Main function for dendrogram-based mixing

This function performs dendrogram-based hierarchical clustering for
mixture model parameters.

## Usage

``` r
dendrogram_mixing(ps, thetas, sigmas = NULL)
```

## Arguments

- ps:

  A finite numeric vector of at least two strictly positive mixture
  weights summing to one. Sums within `1e-8` of one are normalized to
  remove rounding error. Remove zero-weight components before calling
  this function.

- thetas:

  Finite component means: a numeric vector for one-dimensional data, a
  numeric matrix with one row per component, or a list of numeric
  vectors of equal length (one vector per component).

- sigmas:

  Optional component variances/covariances. For one-dimensional data,
  supply a positive numeric vector or a list of positive scalars or
  1-by-1 matrices. For multivariate data, supply a list of symmetric
  positive definite numeric matrices of the same dimension as the means.
  Matrices symmetric to relative tolerance `1e-8` are explicitly
  symmetrized.

## Value

A list containing hierarchical clustering results (`hc`), intermediate
mixing measures (`Gs`), and merge history (`merge_pair`). `hc$height`
contains the individual merge costs in merge order, as in
[`stats::hclust()`](https://rdrr.io/r/stats/hclust.html). `Gs[[1]]` is
the input measure and `Gs[[s + 1]]` is the measure after `s` merges. Its
cumulative merge cost is `sum(hc$height[seq_len(s)])`, with zero cost at
the input level.

## Details

Gaussian location-scale merge costs can decrease between successive
merges. Consequently, `stats::cutree(hc, k = ...)` can be used to obtain
a partition, but `stats::cutree(hc, h = ...)` requires monotone heights
and may fail.
[`plot_dendrogram_mixing()`](https://dodat-stats.github.io/dendroMixR/reference/plot_dendrogram_mixing.md)
displays cumulative merge costs, which are nondecreasing, rather than
the individual costs in `hc$height`.
