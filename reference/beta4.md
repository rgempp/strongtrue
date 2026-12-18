# Four-parameter beta distribution

Density, distribution function, quantile function and random generation
for the beta distribution with shape parameters `alpha`, `beta` on the
interval `[l, u]`.

## Usage

``` r
dbeta4(x, alpha, beta, l = 0, u = 1, log = FALSE)

pbeta4(q, alpha, beta, l = 0, u = 1, lower.tail = TRUE, log.p = FALSE)

qbeta4(p, alpha, beta, l = 0, u = 1, lower.tail = TRUE, log.p = FALSE)

rbeta4(n, alpha, beta, l = 0, u = 1)
```

## Arguments

- x, q:

  Vector of quantiles.

- alpha, beta:

  Positive shape parameters.

- l, u:

  Lower and upper bounds, `0 <= l < u <= 1` for proportion-correct true
  scores (any `l < u` is accepted).

- log, log.p:

  Logical; return log values.

- lower.tail:

  Logical; if `TRUE`, probabilities are `P[X <= x]`.

- p:

  Vector of probabilities.

- n:

  Number of observations.

## Value

`dbeta4` gives the density, `pbeta4` the distribution function, `qbeta4`
the quantile function and `rbeta4` random deviates.
