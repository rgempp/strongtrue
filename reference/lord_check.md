# Check the negative probabilities of Lord's two-term approximation

Lord's (1965) two-term approximation to the compound binomial
distribution is not a probability distribution for every true score: for
some `tau` and extreme scores `x` it gives small negative values of
`P(X = x | tau, k)`, and, more rarely, negative marginal probabilities.
`lord_check()` quantifies them under a fitted model, so that the user
can judge whether the results depend on how they are handled.

## Usage

``` r
lord_check(fit, m = 200L)

# S3 method for class 'stst_lord_check'
print(x, digits = 3, ...)
```

## Arguments

- fit:

  A fitted `"stst_fit"` object.

- m:

  Number of Gauss-Jacobi nodes for the expectations over `tau`.

- x:

  An object of class `"stst_lord_check"`.

- digits:

  Digits to print.

- ...:

  Ignored.

## Value

An object of class `"stst_lord_check"`: a list with `k`, `k_ratio`
(`k / n`), `min_marginal` and `neg_marginal` (smallest and sum of the
negative marginal probabilities), `neg_conditional` (expected negative
mass of `P(X = x | tau)` per examinee, over the fitted true-score
distribution), `max_neg_conditional` (most negative mass at any `tau`),
`csem_change` (mean absolute change of the conditional standard
deviation when the negative probabilities are set to zero and the rest
renormalised, relative to the mean CSEM) and `csem_change_max` (largest
absolute change, raw-score units).

## How the package handles them

The marginal distribution of the observed scores
([`dbetacbinom()`](https://gempp.cl/strongtrue/reference/dbetacbinom.md))
is computed exactly from the two-term approximation and sums to 1;
negative marginal values are kept in the moments and fitted frequencies
(as in the reference programs), floored at `1e-12` inside the ML
log-likelihood (only cells with observed frequency \> 0 enter it) and
set to zero, with renormalisation, by
[`simulate.stst_fit()`](https://gempp.cl/strongtrue/reference/stst_fit-inference.md).
The conditional CSEM given `tau` uses the closed-form variance
`(n - 2k) tau (1 - tau)` and the scale-score CSEM the probabilities as
computed, without truncation, as the reference programs do. Where a
probability must be nonnegative (the posterior of `tau` in
[`true_score()`](https://gempp.cl/strongtrue/reference/true_score.md)
and `csem(at = "observed")`, and the conditional classification indices
of [`classify()`](https://gempp.cl/strongtrue/reference/classify.md)),
negative values are set to zero and the distribution renormalised.

The size of the problem depends mainly on `k / n`. In the data sets used
to validate the package (`k / n` up to about .10) the expected negative
mass per examinee is below `1e-3` and truncation changes the conditional
standard deviation by less than 0.5% on average; with `k / n` near .2
the change can reach several percent at the extremes of the scale. A
note is added to the fit when the expected negative mass exceeds `1e-3`
or a marginal probability is negative.

## References

Lord, F. M. (1965). A strong true-score theory, with applications.
*Psychometrika, 30*, 239-270.

## Examples

``` r
d <- epqr[epqr$scale == "Lie" & epqr$sex == "F", c("score", "freq")]
fit <- stst_fit(d, n_items = 21, reliability = 0.78)
lord_check(fit)
#> Negative probabilities of Lord's two-term approximation
#> k = 3.055, k/n = 0.145
#> Marginal: smallest probability 0.00035; negative mass 0
#> Conditional: expected negative mass per examinee -0.00129 (worst tau: -0.00757)
#> Effect of truncation on the conditional SD: 0.97% on average, at most 0.0544 raw points
```
