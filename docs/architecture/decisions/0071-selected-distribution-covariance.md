# 0071: Read covariance for selected distribution points

Status: accepted

## Context

`HistogramAccumulator` keeps the block sums needed to estimate every point of a distribution, including correlations between points. The covariance was not exposed, so users could not fit a profile with its full covariance matrix. Returning the full matrix by default is unsafe for distributions with many points: `RegionDensityMatrix` can hold one million points.

## Decision

`covariance(observable; points)` returns the batch-means covariance matrix of the selected linear point indices, in the requested order. The accumulator computes the same delta-method covariance of the ratio estimates that supplies `distribution(observable).error`, including the shared fluctuations in denominators. Selecting points at the call site bounds the returned dense matrix to the fit's needs.

## Not adopted

- Returning all point covariances from `distribution`: the result would allocate a dense quadratic-size matrix even when callers only need means and errors.
- A lazy covariance operator: fitting libraries expect a concrete matrix, while a lazy object would need a new API for products and factorisation.
