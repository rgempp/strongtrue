# Lord's k from the reliability

Lord's (1965) `k` summarises the heterogeneity of item difficulties in
the two-term approximation to the compound binomial distribution (see
[`dcbinom2()`](https://gempp.cl/strongtrue/reference/dcbinom2.md)).
Following Hanson (1991), the average error variance under the
approximation is set equal to `variance * (1 - reliability)` and the
resulting equation is solved for `k`: \$\$k =
\frac{n\[(n-1)\rho\sigma^2 - n\sigma^2 + \mu(n-\mu)\]} {2\[\mu(n-\mu) -
\rho\sigma^2\]},\$\$ where `n` is the number of items, `mu` and
`sigma^2` are the mean and variance of the number-correct scores and
`rho` is the reliability (usually KR-20). Negative values (which arise
when the reliability does not exceed the one implied by the binomial
model, e.g. KR-21) are set to zero, which reduces the model to the
binomial error model.

## Usage

``` r
lord_k(mean, variance, n_items, reliability, truncate = TRUE)
```

## Arguments

- mean, variance:

  Mean and variance of the observed number-correct scores. The variance
  must use the divisor `N` (population variance), as the moments
  returned by
  [`stst_fit()`](https://gempp.cl/strongtrue/reference/stst_fit.md) do.

- n_items:

  Number of items.

- reliability:

  Reliability coefficient, in `(0, 1)`.

- truncate:

  Logical; if `TRUE` (default) negative values are set to 0.

## Value

A single number, Lord's `k`.

## References

Hanson, B. A. (1991). *Method of moments estimates for the
four-parameter beta compound binomial model and the calculation of
classification consistency indexes* (ACT Research Report 91-5). American
College Testing.

Lord, F. M. (1965). A strong true-score theory, with applications.
*Psychometrika, 30*, 239-270.

## Examples

``` r
lord_k(mean = 14.118, variance = 3.987^2, n_items = 23, reliability = 0.72)
#> [1] 1.168612
```
