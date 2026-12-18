# Lord's two-term approximation to the compound binomial

Conditional probability of a number-correct score given the
proportion-correct true score `tau`, under Lord's (1965) two-term
approximation to the compound binomial distribution: \$\$P(X = x \mid
\tau, k) = b(x; n, \tau) - k\\\tau(1-\tau) \[b(x; n-2, \tau) - 2 b(x-1;
n-2, \tau) + b(x-2; n-2, \tau)\].\$\$ With `k = 0` it reduces to the
binomial distribution.

## Usage

``` r
dcbinom2(x, n, tau, k = 0, truncate = FALSE)
```

## Arguments

- x:

  Vector of scores (integers in `0:n`).

- n:

  Number of items.

- tau:

  Proportion-correct true score (scalar).

- k:

  Lord's k (heterogeneity of item difficulties).

- truncate:

  Logical; if `TRUE`, negative probabilities that the approximation can
  produce are set to zero and the result renormalised over `0:n`.

## Value

Vector of probabilities.
