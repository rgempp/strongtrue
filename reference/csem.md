# Conditional standard error of measurement

Conditional standard error of measurement (CSEM) implied by a fitted
strong true score model, for raw scores and, given a conversion table,
for scale scores.

## Usage

``` r
csem(
  fit,
  scale = NULL,
  at = c("true", "observed"),
  tau = NULL,
  within = 1,
  grid = 4000L,
  se = c("none", "boot"),
  R = 200L,
  boot_type = c("parametric", "nonparametric", "persons"),
  level = 0.95,
  seed = NULL
)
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

- at:

  `"true"` (default) for the CSEM conditional on `tau`, or `"observed"`
  for the CSEM conditional on the observed score.

- tau:

  Values of `tau` in `[0, 1]` for `at = "true"`; default a grid of 101
  values on `[l, u]`.

- within:

  Half-width of the interval used for `prob_within`.

- grid:

  Number of prior atoms for the posterior (`at = "observed"`).

- se:

  `"none"` (default) or `"boot"`: bootstrap standard errors and
  percentile intervals for the CSEMs (see the section on uncertainty).

- R:

  Number of bootstrap replicates when `se = "boot"`.

- boot_type:

  `"parametric"` (default), `"nonparametric"` or `"persons"` (fits to an
  item matrix; also resamples KR-20), passed to
  [`stst_boot()`](https://gempp.cl/strongtrue/reference/stst_boot.md) as
  `type`.

- level:

  Confidence level of the percentile intervals.

- seed:

  Optional seed for the bootstrap (see
  [`stst_boot()`](https://gempp.cl/strongtrue/reference/stst_boot.md)).

## Value

A data.frame of class `"stst_csem"` (with a
[plot](https://gempp.cl/strongtrue/reference/plot.stst_csem.md) method).
For `at = "true"`: `tau`, `csem_raw` and, with `scale`,
`expected_scale`, `csem_scale`, `prob_within`. For `at = "observed"`:
`x`, `prob` (the model probability of the score), `csem_raw` and, with
`scale`, `expected_scale` (posterior mean of the true scale score) and
`csem_scale`. With `se = "boot"`, columns `se_csem_raw`,
`lower_csem_raw`, `upper_csem_raw` (and the same for `csem_scale`) are
added, and the attribute `"boot"` holds `R`, the number of successful
replicates, `type` and `level`.

## Conditional on the true score (`at = "true"`)

Given the proportion-correct true score `tau`, the number-correct score
follows Lord's two-term approximation (see
[`dcbinom2()`](https://gempp.cl/strongtrue/reference/dcbinom2.md)),
whose mean is `n * tau` and whose variance is
`(n - 2 k) * tau * (1 - tau)`. The raw CSEM is therefore
`sqrt((n - 2 k) tau (1 - tau))` (the binomial error
`sqrt(n tau (1 - tau))` when `k = 0`). For a conversion table `s(x)` the
conditional mean and standard deviation of the scale score are computed
from the probabilities `P(X = x | tau)`: `E[s(X) | tau]` is the true
scale score and `sd[s(X) | tau]` the scale CSEM (Kolen, Hanson and
Brennan, 1992; Brennan and Lee, 1999). The column `prob_within` is
`P(|s(X) - E[s(X) | tau]| <= within)`, as in the conditional s.e.m.
output of RG Equate. No truncation of negative probabilities is applied
(the reference programs do not).

By default `tau` is a grid of 101 values on `[l, u]`. To obtain the
plug-in CSEM at the observed scores, as binomial programs such as BINSS
do, use `tau = (0:n) / n` (and `k = 0` for a binomial model).

## Conditional on the observed score (`at = "observed"`)

The CSEM of an examinee with number-correct score `x` is the root of the
posterior expectation of the conditional error variance,
`sqrt(E[Var(X | tau) | X = x])` (and the same for the scale score),
where the posterior of `tau` given `X = x` is that of
[`true_score()`](https://gempp.cl/strongtrue/reference/true_score.md):
the fitted beta distribution as prior and the two-term probabilities as
likelihood. This averages over the plausible true scores of examinees
with that score instead of plugging in `x / n`, and is defined at the
extreme scores, where the posterior is concentrated near the limits of
the true-score distribution. It is still a measure of the variability of
observed scores around the true score, not of the uncertainty about the
true score of an examinee with score `x`: that is the posterior standard
deviation of
[`true_score()`](https://gempp.cl/strongtrue/reference/true_score.md)
(`raw_sd`), which is smaller. See the section "Three measures of error
for an observed score" in
[`true_score()`](https://gempp.cl/strongtrue/reference/true_score.md).

## Uncertainty of the CSEMs

With `se = "boot"`, the model is refitted to `R` bootstrap samples of
the score distribution with
[`stst_boot()`](https://gempp.cl/strongtrue/reference/stst_boot.md)
(same model, method, reliability and bounds; `k` recomputed from the
stored reliability), and the CSEMs are recomputed at the same `tau`
values or observed scores. The standard errors are the standard
deviations of the replicates and the intervals are percentile intervals.
They reflect the sampling variability of the fitted true-score model,
not uncertainty about the choice of model; the reliability coefficient
is held fixed except with `boot_type = "persons"`. Replicates that fail
to fit are dropped; their number is stored in the attribute `"boot"`.

## References

Brennan, R. L., & Lee, W.-C. (1999). Conditional scale-score standard
errors of measurement under binomial and compound binomial assumptions.
*Educational and Psychological Measurement, 59*(1), 5-24.

Kolen, M. J., Hanson, B. A., & Brennan, R. L. (1992). Conditional
standard errors of measurement for scale scores. *Journal of Educational
Measurement*, 29, 285-307.

Lord, F. M. (1965). A strong true-score theory, with applications.
*Psychometrika, 30*, 239-270.

## Examples

``` r
d <- epqr[epqr$scale == "Extraversion" & epqr$sex == "M", c("score", "freq")]
fit <- stst_fit(d, n_items = 23, reliability = 0.72)
head(csem(fit, tau = c(0.2, 0.5, 0.8)))
#>   tau csem_raw
#> 1 0.2 1.818221
#> 2 0.5 2.272776
#> 3 0.8 1.818221
tab <- epqr_scale[epqr_scale$scale == "Extraversion" &
                  epqr_scale$sex == "M" & epqr_scale$form == "new", ]
head(csem(fit, scale = tab, tau = c(0.2, 0.5, 0.8)))
#>   tau csem_raw expected_scale csem_scale prob_within
#> 1 0.2 1.818221       35.63800   3.145523   0.2045041
#> 2 0.5 2.272776       47.57500   3.931903   0.3387445
#> 3 0.8 1.818221       59.51421   3.151305   0.2045041
head(csem(fit, scale = tab, at = "observed"))
#>   x         prob csem_raw expected_scale csem_scale
#> 1 0 5.158926e-06 2.083013       39.70508   3.603613
#> 2 1 6.864629e-05 2.095251       39.98968   3.624784
#> 3 2 4.168236e-04 2.108359       40.31221   3.647462
#> 4 3 1.593068e-03 2.122931       40.69536   3.672671
#> 5 4 4.402915e-03 2.139227       41.15985   3.700862
#> 6 5 9.541187e-03 2.157205       41.72646   3.731964
# \donttest{
# bootstrap standard errors and 95% intervals of the scale CSEM
cb <- csem(fit, scale = tab, at = "observed", se = "boot", R = 30, seed = 1)
head(cb[, c("x", "csem_scale", "se_csem_scale", "lower_csem_scale",
            "upper_csem_scale")])
#>   x csem_scale se_csem_scale lower_csem_scale upper_csem_scale
#> 1 0   3.603613     0.1828859         3.239403         3.848114
#> 2 1   3.624784     0.1635815         3.309236         3.855727
#> 3 2   3.647462     0.1459505         3.381071         3.864680
#> 4 3   3.672671     0.1295757         3.445139         3.875288
#> 5 4   3.700862     0.1152412         3.490919         3.887881
#> 6 5   3.731964     0.1039838         3.530147         3.902751
# }
```
