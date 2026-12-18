# Profile likelihood of Lord's k

Refits the four-parameter beta compound binomial model by maximum
likelihood with Lord's `k` fixed at each of a grid of values and returns
the maximised log-likelihood, the other parameters and the implied
reliability. A flat profile shows that the score distribution carries
little information about `k`.

## Usage

``` r
profile_k(fit, k = NULL)

# S3 method for class 'stst_profile_k'
plot(x, level = 0.95, ...)
```

## Arguments

- fit:

  A fitted `"stst_fit"` object (any model or method; the profile is
  always computed with the 4PCB model by maximum likelihood, with the
  limits fixed or free as in `fit`).

- k:

  Values of `k` (non-negative). Default: 21 values from 0 to
  `min((n - 2) / 2, max(4 * k_fit, 2))`, where `k_fit` is the `k` of
  `fit`.

- x:

  An object of class `"stst_profile_k"`.

- level:

  For `plot`: draw a horizontal line at the chi-square (1 df) quantile
  of this level, a rough guide only (`k = 0` is a boundary).

- ...:

  Further graphical parameters for `plot`.

## Value

A data.frame of class `"stst_profile_k"` with columns `k`, `logLik`,
`deviance` (`2 * (max(logLik) - logLik)`), `alpha`, `beta`, `l`, `u`,
`reliability` (model-implied) and `converged`; the attribute `"k_fit"`
holds the `k` of `fit`.

## Why profile k

Lord's `k` enters the observed-score distribution only through a small
correction to the binomial error model, so with short tests and moderate
samples very different values of `k`, each with its own true-score
distribution, fit the score frequencies almost equally well: `k` is
weakly identified by the score distribution. For that reason
[`stst_fit()`](https://gempp.cl/strongtrue/reference/stst_fit.md) takes
`k` from a reliability coefficient by default (Lord, 1965). The profile
makes the weak identification visible for a given data set: the deviance
`2 * (max(logLik) - logLik)` stays small over a wide range of `k`, while
the implied reliability changes. It also shows how the other parameters
trade off against `k`.

## References

Lord, F. M. (1965). A strong true-score theory, with applications.
*Psychometrika, 30*, 239-270.

## Examples

``` r
d <- epqr[epqr$scale == "Extraversion" & epqr$sex == "M", c("score", "freq")]
fit <- stst_fit(d, n_items = 23, reliability = 0.72, method = "ml")
# \donttest{
pk <- profile_k(fit, k = seq(0, 4, by = 0.5))
pk[, c("k", "deviance", "reliability")]
#>     k  deviance reliability
#> 1 0.0 3.0257830   0.6870714
#> 2 0.5 2.8762301   0.7012735
#> 3 1.0 2.6537277   0.7153926
#> 4 1.5 2.3618461   0.7294286
#> 5 2.0 2.0045037   0.7433858
#> 6 2.5 1.5857266   0.7572672
#> 7 3.0 1.1095028   0.7710776
#> 8 3.5 0.5796967   0.7848228
#> 9 4.0 0.0000000   0.7985082
plot(pk)

# }
```
