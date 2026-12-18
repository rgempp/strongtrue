# Posterior of the true score given the observed score

Empirical Bayes estimate of the proportion-correct true score `tau` of
an examinee with number-correct score `x`, with posterior standard
deviation and an equal-tailed credible interval, under a fitted strong
true score model.

## Usage

``` r
true_score(fit, x = 0:fit$n_items, level = 0.95, scale = NULL, grid = 4000L)
```

## Arguments

- fit:

  A fitted `"stst_fit"` object.

- x:

  Observed number-correct scores, integers in `0:n`; default all scores.

- level:

  Credibility level of the interval.

- scale:

  Optional conversion table (see
  [`csem()`](https://gempp.cl/strongtrue/reference/csem.md)).

- grid:

  Number of prior atoms.

## Value

A data.frame with one row per score: `x`, the posterior mean `tau`
(`tau_mean`), `tau_sd`, `tau_lower`, `tau_upper` for the proportion
correct, the same quantities in the raw-score metric
(`raw_mean = n * tau_mean`, `raw_sd`, `raw_lower`, `raw_upper`),
`raw_rmse` (the root mean squared error of the observed score as an
estimate of the true score, `sqrt(E[(x - n tau)^2 | X = x])`) and, with
`scale`, in the scale metric (`scale_mean`, `scale_sd`, `scale_lower`,
`scale_upper`). The credibility level is in the attribute `"level"`.

## Method

The prior of `tau` is the fitted four-parameter beta distribution (an
empirical Bayes prior: its parameters are estimated from the same test
data, and their uncertainty is ignored, see
[`stst_boot()`](https://gempp.cl/strongtrue/reference/stst_boot.md)) and
the likelihood is `P(X = x | tau)`, the binomial or Lord two-term
probability of
[`dcbinom2()`](https://gempp.cl/strongtrue/reference/dcbinom2.md) with
the fitted `k`. The posterior density is proportional to their product.
The two-term approximation can give small negative probabilities; they
are floored at 0 in the likelihood and the posterior is renormalised.
The posterior is represented by `grid = 4000` atoms placed at equally
spaced quantiles of the prior (probability integral transform), which is
accurate also when `alpha < 1` or `beta < 1`. The summaries are the
posterior mean (expected a posteriori, EAP), the posterior standard
deviation and the equal-tailed credible interval, whose limits are the
posterior quantiles at `(1 - level) / 2` and `1 - (1 - level) / 2` (the
likelihood is treated as constant within the mass of each atom, which
makes the posterior distribution function linear in the prior one). With
the default grid the mean and standard deviation are accurate to about
`1e-5` and the interval limits to about `1e-4` in the proportion-correct
metric.

This is the interval estimation of true scores with a beta prior used
for number-correct scores and, through the transformation, for scale
scores in Lee, Brennan and Kolen (2002; ACT Research Report 2002-5).
With a conversion table `s(x)`, the true scale score of an examinee with
true score `tau` is `E[s(X) | tau]` (the expected scale score), and the
summaries for the scale metric are those of the posterior distribution
of that function of `tau`.

## Three measures of error for an observed score

For an examinee with observed score `x`, three different quantities are
often called "the error" and should not be confused:

- the CSEM, `sqrt(Var(X | tau))`, the spread of the observed scores of
  one examinee over hypothetical replications; it is a function of the
  true score (see
  [`csem()`](https://gempp.cl/strongtrue/reference/csem.md)), and
  `csem(at = "observed")` averages it over the posterior of `tau` given
  `x`, `sqrt(E[Var(X | tau) | X = x])`;

- the posterior standard deviation of the true score,
  `raw_sd = sqrt(Var(n tau | X = x))`, the uncertainty about the true
  score of an examinee whose observed score is `x`; it is smaller than
  the CSEM because the prior (the true-score distribution) adds
  information, and it goes with the posterior mean `raw_mean`, which is
  shrunk toward the mean of the group;

- the root mean squared error of the observed score itself as an
  estimate of the true score,
  `raw_rmse = sqrt(E[(x - n tau)^2 | X = x])`, equal to
  `sqrt(raw_sd^2 + (x - raw_mean)^2)`; it includes the bias of `x`,
  which is large at the extremes of the distribution.

To describe the precision of a test at a score level use the CSEM; to
report an interval for the true score of a person use the posterior
(`raw_lower`, `raw_upper`); to judge how far the reported score itself
is likely to be from the true score use `raw_rmse`. All three are
model-based and assume the fitted true-score distribution is the right
prior for the examinee.

## References

Lee, W.-C., Brennan, R. L., & Kolen, M. J. (2002). *Interval estimation
for true scores under various scale transformations* (ACT Research
Report 2002-5). ACT, Inc.

## Examples

``` r
d <- epqr[epqr$scale == "Extraversion" & epqr$sex == "M", c("score", "freq")]
fit <- stst_fit(d, n_items = 23, reliability = 0.72)
true_score(fit, x = c(0, 5, 12, 23))
#>    x  tau_mean     tau_sd tau_lower tau_upper  raw_mean    raw_sd raw_lower
#> 1  0 0.3022137 0.02974439 0.2635341 0.3757918  6.950915 0.6841210  6.061285
#> 2  5 0.3530148 0.05633939 0.2712640 0.4836643  8.119341 1.2958060  6.239073
#> 3 12 0.5410708 0.08689228 0.3720570 0.7089326 12.444629 1.9985224  8.557311
#> 4 23 0.8205060 0.03144042 0.7385303 0.8552829 18.871638 0.7231296 16.986196
#>   raw_upper raw_rmse
#> 1   8.64321 6.984500
#> 2  11.12428 3.377781
#> 3  16.30545 2.047385
#> 4  19.67151 4.191215
tab <- epqr_scale[epqr_scale$scale == "Extraversion" &
                  epqr_scale$sex == "M" & epqr_scale$form == "new", ]
true_score(fit, x = c(5, 12), scale = tab)
#>    x  tau_mean     tau_sd tau_lower tau_upper  raw_mean   raw_sd raw_lower
#> 1  5 0.3530148 0.05633939  0.271264 0.4836643  8.119341 1.295806  6.239073
#> 2 12 0.5410708 0.08689228  0.372057 0.7089326 12.444629 1.998522  8.557311
#>   raw_upper raw_rmse scale_mean scale_sd scale_lower scale_upper
#> 1  11.12428 3.377781   41.72646 2.241744    38.47360    46.92500
#> 2  16.30545 2.047385   49.20922 3.457474    42.48415    55.88853
predict(fit, newdata = c(5, 12))
#>    x  tau_mean     tau_sd tau_lower tau_upper  raw_mean   raw_sd raw_lower
#> 1  5 0.3530148 0.05633939  0.271264 0.4836643  8.119341 1.295806  6.239073
#> 2 12 0.5410708 0.08689228  0.372057 0.7089326 12.444629 1.998522  8.557311
#>   raw_upper raw_rmse
#> 1  11.12428 3.377781
#> 2  16.30545 2.047385
```
