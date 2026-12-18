# Observed-score distribution under a beta true-score model

Marginal probabilities `P(X = x)`, `x = 0, ..., n`, when the
proportion-correct true score follows a four-parameter beta distribution
and the conditional error distribution is binomial (`k = 0`) or Lord's
two-term compound binomial (`k != 0`).

## Usage

``` r
dbetacbinom(
  n,
  alpha,
  beta,
  l = 0,
  u = 1,
  k = 0,
  nodes = 200L,
  method = c("exact", "quadrature")
)
```

## Arguments

- n:

  Number of items.

- alpha, beta, l, u:

  Parameters of the four-parameter beta true-score distribution.

- k:

  Lord's k.

- nodes:

  Number of quadrature nodes (`method = "quadrature"`).

- method:

  `"exact"` or `"quadrature"`.

## Value

Numeric vector of length `n + 1` named `0:n`.

## Details

With `method = "exact"` (default) the beta binomial probabilities are
obtained from the finite double sum of Lord (1964) as derived in Hanson
(1991), whose terms are all non-negative; for `k != 0` Hanson's (1991)
correction of the `k = 0` probabilities is then applied. This is
accurate also when `alpha` or `beta` is smaller than one, where the
integrand is singular at a limit. With `method = "quadrature"` the
integral over `[l, u]` is computed by Gauss-Legendre quadrature with
`nodes` nodes.

For `k > 0` the two-term approximation may give slightly negative
probabilities in the tails; they are returned as computed (not
truncated).

## References

Hanson, B. A. (1991). *Method of moments estimates for the
four-parameter beta compound binomial model and the calculation of
classification consistency indexes* (ACT Research Report 91-5). American
College Testing.

Lord, F. M. (1965). A strong true-score theory, with applications.
*Psychometrika, 30*, 239-270.

## Examples

``` r
p <- dbetacbinom(20, alpha = 3, beta = 2, l = 0.1, u = 0.95, k = 1)
round(p, 4)
#>      0      1      2      3      4      5      6      7      8      9     10 
#> 0.0002 0.0013 0.0039 0.0087 0.0156 0.0243 0.0342 0.0449 0.0557 0.0661 0.0754 
#>     11     12     13     14     15     16     17     18     19     20 
#> 0.0833 0.0889 0.0919 0.0916 0.0875 0.0790 0.0656 0.0474 0.0263 0.0081 
sum(p)
#> [1] 1
```
