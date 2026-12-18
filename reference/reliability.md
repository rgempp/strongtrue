# Reliability and standard error of measurement implied by the model

Reliability and overall standard error of measurement (SEM) of the raw
scores, and of scale scores given a conversion table, implied by a
fitted strong true score model.

## Usage

``` r
reliability(fit, scale = NULL, var = c("observed", "model"))
```

## Arguments

- fit:

  A fitted `"stst_fit"` object.

- scale:

  Optional conversion table: a data.frame with columns `raw` (all of
  `0:n`) and `scale_score` (or `scale`), such as the rows of
  [epqr_scale](https://gempp.cl/strongtrue/reference/epqr_scale.md) for
  one scale, sex and form, or a numeric vector of scale scores for
  `0:n`.

- var:

  Which variance of the scale scores enters the reliability:
  `"observed"` (default) or `"model"`.

## Value

An object of class `"stst_reliability"`: a list with `raw` (`sem`,
`var_error`, `var_true`, `var_model`, `var_observed`,
`reliability_model`, `reliability_observed`, `reliability`) and, if
`scale` is given, `scale` (`sem`, `var_error`, `mean`, `var_true`,
`var_model`, `var_observed`, `reliability_model`,
`reliability_observed`, `reliability`).

## Raw scores

With `tau` distributed as the fitted beta, the error variance is
`E[(n - 2 k) tau (1 - tau)]` (closed form), the true-score variance
`n^2 Var(tau)`, and the model variance of the observed scores is their
sum (`Var(X) = E[Var(X | tau)] + Var(E[X | tau])`, an identity also for
the two-term approximation). `reliability_model` is the ratio of the
true to the model variance; `reliability_observed = 1 - sem^2 / Var(X)`
uses the variance of the observed scores instead. For method-of-moments
fits that fit the variance, both coincide with the reliability used to
compute Lord's `k` (for `k` computed from a reliability).

## Scale scores

With conversion table `s(x)`, the scale SEM is
`sqrt(E[Var(s(X) | tau)])`, the expectation taken over the fitted
true-score distribution, and the reliability is
`1 - E[Var(s(X) | tau)] / Var(s(X))` (Kolen, Hanson and Brennan, 1992).
`Var(s(X))` is the variance of the scale scores of the observed
distribution (`reliability_observed`, the default and the convention of
the RG Equate program) or of the fitted distribution
(`reliability_model`, equal to `Var(E[s(X) | tau]) / Var(s(X))`); `var`
selects which one is returned as `reliability`.

The expectation over `tau` is computed with a Gauss-Jacobi rule for the
beta distribution itself, with `n + 2` nodes: the conditional variance
is a polynomial in `tau` of degree at most `2n`, so the rule is exact
(to rounding), whatever the values of `alpha` and `beta`. This matters
when `alpha < 1` or `beta < 1`: the density is then unbounded at a limit
and rules based on equally spaced points or on Gauss-Legendre nodes
converge slowly. (In the Psychoticism (men) case of Gempp and Chesta,
2007, `alpha = 0.43`, the 2007 program gives a scale SEM that is 2.3e-4
below the exact value; see the tests.)

## References

Kolen, M. J., Hanson, B. A., & Brennan, R. L. (1992). Conditional
standard errors of measurement for scale scores. *Journal of Educational
Measurement*, 29, 285-307.

## Examples

``` r
d <- epqr[epqr$scale == "Extraversion" & epqr$sex == "M", c("score", "freq")]
fit <- stst_fit(d, n_items = 23, reliability = 0.72)
tab <- epqr_scale[epqr_scale$scale == "Extraversion" &
                  epqr_scale$sex == "M" & epqr_scale$form == "new", ]
reliability(fit)
#> Raw scores:
#>   SEM = 2.11; reliability = 0.72 (model variance) / 0.72 (observed variance)
reliability(fit, scale = tab)
#> Raw scores:
#>   SEM = 2.11; reliability = 0.72 (model variance) / 0.72 (observed variance)
#> Scale scores:
#>   SEM = 3.651; reliability = 0.7198 (observed variance) / 0.7199 (model variance)
```
