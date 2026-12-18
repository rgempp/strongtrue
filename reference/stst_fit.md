# Fit a strong true score model

Fits the two-parameter beta binomial (`"2PB"`), the four-parameter beta
binomial (`"4PB"`) or the four-parameter beta compound binomial
(`"4PCB"`) model to number-correct scores by the method of moments
(Hanson, 1991) or by maximum likelihood.

## Usage

``` r
stst_fit(
  x,
  n_items = NULL,
  model = c("4PCB", "4PB", "2PB"),
  method = c("moments", "ml"),
  k = "lord",
  reliability = NULL,
  bounds = c(NA, NA),
  control = list(),
  ...
)
```

## Arguments

- x:

  Item response matrix or data.frame (0/1, persons in rows), vector of
  total scores, or frequency table of total scores (a data.frame with
  columns `score` and `freq`, or a one-dimensional `table`).

- n_items:

  Number of items; required unless `x` is an item matrix.

- model:

  One of `"4PCB"` (default), `"4PB"`, `"2PB"`.

- method:

  `"moments"` (Hanson, 1991) or `"ml"` (maximum likelihood).

- k:

  Lord's k for `model = "4PCB"`: `"lord"` to compute it from
  `reliability` with
  [`lord_k()`](https://gempp.cl/strongtrue/reference/lord_k.md), or a
  number (`0` gives the 4PB model). `"estimate"` (only with
  `method = "ml"`) estimates `k` by maximum likelihood. Ignored (set
  to 0) for `"4PB"` and `"2PB"`.

- reliability:

  Reliability used to compute Lord's k. If `x` is an item matrix, KR-20
  is used by default. Must be supplied for total scores and frequency
  tables when `k = "lord"` in the `"4PCB"` model.

- bounds:

  Optional fixed limits `c(l, u)` of the true-score distribution; `NA`
  means free. Not used with `"2PB"`.

- control:

  For `method = "ml"`, a list with `boundary_tol` (default `1e-3`),
  `k_max` (default 5, upper limit for estimated `k`) and `maxit`
  (default 500, optimiser iterations).

- ...:

  Reserved.

## Value

An object of class `"stst_fit"`: a list with components `call`, `model`,
`method`, `n_items`, `N`, `freq` (observed frequencies over
`0:n_items`), `params` (named vector `alpha`, `beta`, `l`, `u`, `k`),
`moments` (matrix with rows mean, sd, skew, kurt and columns `raw`,
`fitted`, `true`; the `true` mean and sd are on the raw-score scale,
skewness and kurtosis are those of the proportion-correct true score),
`fit_rule` (list with `moments_fit`, `rule`, `notes`), `fitted`
(probabilities `prob` and expected frequencies `freq`), `reliability`
(input value, KR-20/KR-21 if available, and the model-implied value
`implied`, the ratio of the true-score variance to the observed
variance), `gof` (list with Pearson and likelihood-ratio chi-square
statistics, degrees of freedom and p-values), `npar` (number of free
parameters), `warnings` and, for `method = "ml"`, `ml`. For maximum
likelihood fits `moments_fit` in `fit_rule` is `NA` and the chi-square
degrees of freedom subtract the number of free parameters; the `true`
moments are those of the fitted beta distribution, and the implied
reliability is the true-score variance over the variance of the fitted
observed distribution.

## Model

The proportion-correct true score `tau` follows a beta distribution on
`[l, u]` with shape parameters `alpha` and `beta` (`l = 0`, `u = 1` for
`"2PB"`). Given `tau`, the number-correct score is binomial (`"2PB"`,
`"4PB"`) or follows Lord's (1965) two-term approximation to the compound
binomial with parameter `k` (`"4PCB"`; see
[`dcbinom2()`](https://gempp.cl/strongtrue/reference/dcbinom2.md)).

## Method of moments

Lord's `k` is obtained from the reliability with
[`lord_k()`](https://gempp.cl/strongtrue/reference/lord_k.md) (negative
values are set to zero). The first four moments of `tau` follow from the
factorial moments of the observed scores through Lord's recursion (Keats
& Lord, 1962, when `k = 0`; Lord, 1965; Hanson, 1991). Then:

- `"4PCB"`/`"4PB"` with free limits: the four-parameter beta is fitted
  to the true-score mean, variance, skewness and kurtosis (four
  moments). If that solution does not exist or is inadmissible
  (`alpha <= 0`, `beta <= 0`, `l < 0` or `u > 1`), the first three
  moments are fitted and the lower limit is chosen so that the fitted
  true-score kurtosis is as close as possible to the one implied by the
  data: the boundary solutions `l = 0` and `u = 1` are compared first
  and a grid search over `l > 0` can replace them only if it gives a
  strictly smaller squared kurtosis difference (Hanson, 1991). If no
  admissible three-moment solution exists, two moments are fitted with
  `l = 0`, `u = 1`.

- `bounds`: if one limit is fixed, three moments are fitted with that
  limit; if both are fixed (or `model = "2PB"`), two moments.

The rule actually used is stored in the `fit_rule` component, and
reasons for fallbacks are reported as warnings.

## Maximum likelihood

With `method = "ml"` the observed frequencies are multinomial with cell
probabilities `P(X = x)`, `x = 0, ..., n`, given by the model's marginal
distribution, computed exactly with
[`dbetacbinom()`](https://gempp.cl/strongtrue/reference/dbetacbinom.md).
The log-likelihood `sum(freq * log(prob))` is maximised over the
unconstrained parameters `log(alpha)`, `log(beta)` and, for the limits,
`l = plogis(a)`, `u = l + (1 - l) * plogis(b)` (so that
`0 <= l < u <= 1`), with
[`stats::optim()`](https://rdrr.io/r/stats/optim.html) (L-BFGS-B, with
box constraints on the unconstrained parameters) and
[`stats::nlminb()`](https://rdrr.io/r/stats/nlminb.html) as fallback.
The start is the moment solution (the defaults of an ordinary beta fit
if the moment solution is not available). Fixed `bounds` are respected
(and the corresponding parameters are not estimated); `"2PB"` fixes
`l = 0`, `u = 1`.

*Lord's k.* By default (`k = "lord"`) `k` is fixed at Lord's value
computed from the reliability exactly as for the method of moments, so
ML is conditional on that `k` and its sampling variability is ignored in
[`vcov.stst_fit()`](https://gempp.cl/strongtrue/reference/stst_fit-inference.md).
With `k = "estimate"` (4PCB only) `k` is estimated by ML in `[0, k_max]`
(`k_max = 5` or twice the starting value if larger; see `control`),
started at Lord's `k` when a reliability is available (else 0.5).
Because `k` and the shape of the true-score distribution act on the same
features of the data (the variance of the observed scores beyond the
binomial), `k` is weakly identified: expect large standard errors, a
singular Hessian, or estimates at `0` or `k_max`. The two-term
approximation can give negative probabilities; they are floored at
`1e-12` in the likelihood and reported with a warning.

*Boundaries.* If a free limit ends within `boundary_tol` (default
`1e-3`) of `0` (for `l`), of `1` (for `u`), or `k` of `0`, the model is
refitted with that value fixed; the final fit does not count it as an
estimated parameter and the `boundary` component of `ml` and the notes
say so.

Standard errors, intervals, the log-likelihood, model comparison and
simulation are described in
[stst_fit-inference](https://gempp.cl/strongtrue/reference/stst_fit-inference.md).
The `ml` component of the result holds the optimiser (`optimizer`),
`convergence` code (0 is success), `iterations`, `loglik`, the Hessian
and the free parameters.

## Conventions

Sample moments use the divisor `N`; kurtosis is not excess kurtosis (a
normal distribution has kurtosis 3). The fitted observed-score
distribution is `N` times the model probabilities; with `k > 0` the
two-term approximation can produce negative fitted probabilities, which
are kept (as in the reference programs) and reported in a warning. In
the chi-square statistics cells with non-positive fitted frequency are
skipped (likelihood-ratio statistic) or pooled into one cell (Pearson
statistic); the degrees of freedom are the number of cells used minus 1
minus the number of moments fitted. The cells are not collapsed
otherwise, so fitted frequencies below 5 are not pooled.

## References

Hanson, B. A. (1991). *Method of moments estimates for the
four-parameter beta compound binomial model and the calculation of
classification consistency indexes* (ACT Research Report 91-5). American
College Testing.

Keats, J. A., & Lord, F. M. (1962). A theoretical distribution for
mental test scores. *Psychometrika, 27*(1), 59-72.

Lord, F. M. (1965). A strong true-score theory, with applications.
*Psychometrika, 30*, 239-270.

Lord, F. M., & Novick, M. R. (1968). *Statistical theories of mental
test scores*. Addison-Wesley.

## Examples

``` r
set.seed(1)
tau <- rbeta4(500, 4, 3, 0.1, 0.95)
x <- rbinom(500, 30, tau)
fit <- stst_fit(x, n_items = 30, model = "4PB")
fit
#> Strong true score model: 4PB (method of moments)
#> Call: stst_fit(x = x, n_items = 30, model = "4PB")
#> N = 500, items = 30, moments fitted = 4 (4 moments)
#> 
#> Parameters:
#>   alpha    beta       l       u       k 
#> 4.56200 3.39100 0.06158 0.96820 0.00000 
#> 
#> Implied reliability: 0.7531
#> Chi-square: Pearson = 28.39 (df = 26), LR = 27.6 (df = 26)
coef(fit)
#>      alpha       beta          l          u          k 
#> 4.56164134 3.39098366 0.06157936 0.96816733 0.00000000 
# \donttest{
fit_ml <- stst_fit(x, n_items = 30, model = "4PB", method = "ml")
summary(fit_ml)
#> Strong true score model: 4PB
#> Call: stst_fit(x = x, n_items = 30, model = "4PB", method = "ml")
#> N = 500, items = 30
#> Maximum likelihood (L-BFGS-B): converged after 7 iterations
#> logLik = -1525 (df = 3), AIC = 3057, BIC = 3069
#> Boundary solution for: u 
#> 
#> Parameters:
#> (std.error is NA for parameters held fixed or if the Hessian is not positive definite)
#>       estimate std.error      z  Pr(>|z|)
#> alpha   5.2270    1.9500 2.6810 7.336e-03
#> beta    3.9930    0.5995 6.6610 2.721e-11
#> l       0.0338    0.1299 0.2602 7.947e-01
#> u       1.0000        NA     NA        NA
#> k       0.0000        NA     NA        NA
#> 
#> Moments (true mean and sd on the raw-score scale):
#>          raw fitted    true
#> mean 17.4500 17.450 17.4500
#> sd    5.1800  5.178  4.4930
#> skew -0.1829 -0.168 -0.1539
#> kurt  2.5270  2.546  2.5420
#> 
#> Reliability:
#> model-implied 
#>        0.7528 
#> (Lord's k: none (binomial errors))
#> 
#> Goodness of fit:
#>         chisq df      p
#> Pearson 28.08 27 0.4067
#> LR      27.40 27 0.4424
#> 
#> Notes:
#>   - Boundary solution: upper limit u = 1; the model was refitted with this value fixed.
confint(fit_ml)
#>          2.5 %    97.5 %
#> alpha 1.406119 9.0483024
#> beta  2.818236 5.1682293
#> l     0.000000 0.2884527
# }
```
