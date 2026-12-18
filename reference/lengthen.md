# Predicted distribution for a test of a different length

Observed-score distribution and reliability of a test with `n_new` items
whose items are drawn like those of the fitted test, under the fitted
strong true score model.

## Usage

``` r
lengthen(fit, n_new, k_new = NULL)
```

## Arguments

- fit:

  A fitted `"stst_fit"` object.

- n_new:

  Number of items of the new test (integer, at least 3 if `k_new > 0`).

- k_new:

  Lord's `k` of the new test; default `k * n_new / n`.

## Value

An object of class `"stst_lengthen"`: a list with `n_new`, `k_new`,
`params` (the beta parameters, which do not change), `prob` (named
probabilities of the new scores `0:n_new`), `mean`, `sd` (of the model
distribution), `reliability` (model implied, `n_new^2 Var(tau)` over the
variance of the new scores), `sem`, `reliability_original`,
`reliability_sb` (Spearman-Brown prediction from the original model
reliability) and `n`, `k` (original).

## Assumptions

The distribution of the proportion-correct true score `tau` (`alpha`,
`beta`, `l`, `u`) is the same for the new test. Lord's `k` enters the
error variance as `Var(X | tau) = n tau (1 - tau) - 2 k tau (1 - tau)`,
i.e. `n` times the variance of the item success probabilities given
`tau` equals `2 k tau (1 - tau)`; Lord's formula gives `k` as
proportional to `n` times the variance of the item difficulties. For
items with the same difficulty variance, `k / n` is therefore constant,
and the default is `k_new = k * n_new / n`. With this choice the model
reliability of the new test is exactly the Spearman-Brown prophecy of
the model reliability of the original test, for any `k`: the error
variance is multiplied by `n_new / n` and the true-score variance by
`(n_new / n)^2`. Keeping `k` unchanged is not appropriate for parallel
lengthening (it would make the items more homogeneous); use `k_new` to
override the default, e.g. `k_new = 0` for a binomial error model, or
`k_new = k` to see the sensitivity to this assumption.

## References

Lord, F. M. (1965). A strong true-score theory, with applications.
*Psychometrika, 30*, 239-270.

Lord, F. M., & Novick, M. R. (1968). *Statistical theories of mental
test scores*. Addison-Wesley.

## Examples

``` r
d <- epqr[epqr$scale == "Extraversion" & epqr$sex == "M", c("score", "freq")]
fit <- stst_fit(d, n_items = 23, reliability = 0.72)
L <- lengthen(fit, n_new = 46)
L
#> Predicted test of 46 items (original: 23), Lord's k = 2.338
#> Observed scores: mean = 28.24, sd = 7.395
#> Reliability = 0.8372 (original 0.72; Spearman-Brown 0.8372), SEM = 2.984
lengthen(fit, n_new = 46, k_new = fit$params[["k"]])$reliability
#> [1] 0.8295689
```
