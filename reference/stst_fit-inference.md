# Inference for `stst_fit` objects

Log-likelihood, variance matrix, Wald confidence intervals, model
comparison and simulation for fitted strong true score models.

## Usage

``` r
# S3 method for class 'stst_fit'
logLik(object, ...)

# S3 method for class 'stst_fit'
vcov(object, free_only = TRUE, ...)

# S3 method for class 'stst_fit'
confint(
  object,
  parm,
  level = 0.95,
  log_shapes = FALSE,
  method = c("wald", "boot"),
  boot = NULL,
  R = 200,
  type = c("parametric", "nonparametric", "persons"),
  seed = NULL,
  ...
)

# S3 method for class 'stst_fit'
anova(object, ..., boot = 0L, seed = NULL)

# S3 method for class 'stst_fit'
simulate(
  object,
  nsim = 1,
  seed = NULL,
  N = NULL,
  type = c("freq", "scores"),
  ...
)
```

## Arguments

- object:

  A fitted `"stst_fit"` object.

- ...:

  For `anova`, further fitted objects; ignored elsewhere.

- free_only:

  For `vcov`: return only the free parameters (default). If `FALSE` all
  five parameters are returned, with `NA` rows for the fixed ones.

- parm:

  Names of the parameters (`"alpha"`, `"beta"`, `"l"`, `"u"`, `"k"`);
  default: the free ones.

- level:

  Confidence level.

- log_shapes:

  For `confint`: log-scale intervals for `alpha`, `beta`.

- method:

  For `confint`: `"wald"` (default) or `"boot"`.

- boot:

  For `anova`: number of parametric bootstrap replicates for the
  likelihood-ratio tests (0, the default, for none).

- R:

  For `confint(method = "boot")`: number of bootstrap replicates.

- type:

  For `simulate`: `"freq"` (default): frequency tables (a data.frame
  with the scores `0:n_items` as row names and one column `sim_i` per
  replicate); `"scores"`: vectors of total scores (`N` rows). For
  `confint(method = "boot")`: `"parametric"` (default) or
  `"nonparametric"` bootstrap, see
  [`stst_boot()`](https://gempp.cl/strongtrue/reference/stst_boot.md).

- seed:

  `NULL` or an integer, as in
  [`stats::simulate()`](https://rdrr.io/r/stats/simulate.html) (also
  used by `confint(method = "boot")`).

- nsim:

  Number of tables or score vectors to simulate.

- N:

  Number of examinees to simulate (default: the observed `N`).

## Value

`logLik` an object of class `"logLik"` with attributes `df` and `nobs`;
`vcov` a matrix (or `NULL` for moment fits); `confint` a matrix with
columns for the two limits; `anova` an object of classes `"anova"` and
`"data.frame"` with the number of parameters, log-likelihood, AIC, BIC
and the likelihood-ratio tests; `simulate` a data.frame.

## Log-likelihood

[`logLik()`](https://rdrr.io/r/stats/logLik.html) is the multinomial
log-likelihood of the observed score frequencies,
`sum(freq * log(prob))`, evaluated at the estimates (for both estimation
methods); it is the log-likelihood of the `N` individual scores, so the
multinomial coefficient is not included. Fitted probabilities below
`1e-12` (the two-term approximation can give negative ones) are floored
at that value. The degrees of freedom are the number of free parameters:
for `method = "ml"` the parameters that were estimated (`alpha`, `beta`,
the limits that are not fixed and `k` when `k = "estimate"`; a limit
found to be on its boundary is refitted as fixed and not counted); for
`method = "moments"`, the number of moments fitted.
[`AIC()`](https://rdrr.io/r/stats/AIC.html) and
[`BIC()`](https://rdrr.io/r/stats/AIC.html) therefore work. Note that
moment estimates are not maximisers, so their `logLik` is not larger
than that of the ML fit of the same model.

## Variance matrix and intervals

For `method = "ml"`, [`vcov()`](https://rdrr.io/r/stats/vcov.html)
inverts the numerical Hessian of the negative log-likelihood
([`stats::optimHess()`](https://rdrr.io/r/stats/optim.html)) in the
unconstrained parameters (`log(alpha)`, `log(beta)`, logit-type
transforms of the limits, and of `k` when estimated) and maps it to the
natural parameters by the delta method. By default only the free
parameters are returned. Fixed parameters (user `bounds`, boundary
solutions, `k` fixed at Lord's value) have no sampling variance here: in
particular, with `k = "lord"` the uncertainty in `k` is ignored. If the
Hessian is not positive definite (for example when the likelihood is
flat in a direction, as can happen for `k` and the limits), the matrix
is `NA` with a warning. For `method = "moments"`,
[`vcov()`](https://rdrr.io/r/stats/vcov.html) returns `NULL` with a
message: use the bootstrap
([`stst_boot()`](https://gempp.cl/strongtrue/reference/stst_boot.md),
whose [`vcov()`](https://rdrr.io/r/stats/vcov.html) method gives the
covariance of the replicates) or `method = "ml"`.

[`confint()`](https://rdrr.io/r/stats/confint.html) gives Wald intervals
`estimate +/- z * se`. With `log_shapes = TRUE` the intervals for
`alpha` and `beta` are computed on the log scale and back-transformed,
which keeps them positive. Intervals for the limits are truncated to
`[0, 1]`.

With `method = "boot"` the intervals are the equal-tailed percentile
intervals of the bootstrap replicates of the parameters
([`stst_boot()`](https://gempp.cl/strongtrue/reference/stst_boot.md),
with `R` replicates of the given `type`, or a `stst_boot` object passed
as `boot`); this is also the way to obtain intervals for moment
estimates. For a moment fit `method = "wald"` (the default) is not
available, and a message announces that the bootstrap is used (an
explicit `method = "wald"` is an error).

## Model comparison

[`anova()`](https://rdrr.io/r/stats/anova.html) compares two or more
fits to the same frequency table. Between consecutive models, a
likelihood-ratio test is reported when both were fitted by maximum
likelihood and one is a restriction of the other (the restricted model
fixes at a value parameters that the larger model estimates, e.g. 2PB in
4PB, or `k = 0` in the model with `k` estimated; the other parameters
are free or fixed identically). The test has degrees of freedom equal to
the difference in the number of free parameters. When the restriction
puts a parameter on the boundary of its space (`l = 0`, `u = 1` or
`k = 0`, as when the 2PB model is compared with the 4PB model) the test
is not regular and the chi-square reference distribution does not hold
(Self & Liang, 1987). In the simplest case, one parameter on the
boundary and the others interior, the null distribution is a mixture of
chi-squares with fewer degrees of freedom and the chi-square p-value is
conservative. With both limits on the boundary and the shape parameters
adapting to them, as in 2PB against 4PB, the size and even the direction
of the error are not known in general (for the Extraversion scale of men
in [epqr](https://gempp.cl/strongtrue/reference/epqr.md) the bootstrap
p-value is larger than the chi-square one). A note says that the
chi-square p-value is conservative (one parameter on the boundary) or
only approximate (more than one). With `boot = B` (B \> 0) a parametric
bootstrap p-value is added (column `Pr(boot)`): `B` frequency tables are
simulated from the restricted fit, both models are refitted by maximum
likelihood with their own specifications, and the p-value is
`(1 + #{LR* >= LR}) / (1 + B')`, with `B'` the number of successful
replicates. Otherwise only the information criteria are reported. The
Pearson and likelihood-ratio goodness-of-fit statistics of a fit (see
[`stst_fit()`](https://gempp.cl/strongtrue/reference/stst_fit.md)) are
also approximate: their degrees of freedom do not account for limits
chosen by the fallback rules or fixed at a boundary, and expected
frequencies below about 5 make the chi-square approximation poor;
[`simulate()`](https://rdrr.io/r/stats/simulate.html) can be used for a
parametric bootstrap of them.

## Simulation

[`simulate()`](https://rdrr.io/r/stats/simulate.html) draws `nsim`
multinomial frequency tables of size `N` (default: the observed `N`)
from the fitted cell probabilities (negative probabilities, if any, are
set to zero and the rest renormalised). The `seed` argument is handled
as in [`stats::simulate()`](https://rdrr.io/r/stats/simulate.html): the
random-number state is restored on exit and the seed used is stored in
the `"seed"` attribute.

## References

Self, S. G., & Liang, K.-Y. (1987). Asymptotic properties of maximum
likelihood estimators and likelihood ratio tests under nonstandard
conditions. *Journal of the American Statistical Association, 82*(398),
605-610.

## Examples

``` r
d <- epqr[epqr$scale == "Extraversion" & epqr$sex == "M", c("score", "freq")]
f2 <- stst_fit(d, n_items = 23, model = "2PB", method = "ml")
f4 <- stst_fit(d, n_items = 23, model = "4PB", method = "ml")
logLik(f4)
#> 'log Lik.' -2205.008 (df=4)
AIC(f2, f4)
#>    df      AIC
#> f2  2 4422.093
#> f4  4 4418.015
vcov(f4)
#>             alpha        beta            l            u
#> alpha  0.50039885  0.29091440 -0.039781778  0.017858720
#> beta   0.29091440  0.19716318 -0.020658642  0.013504595
#> l     -0.03978178 -0.02065864  0.003568059 -0.001192903
#> u      0.01785872  0.01350460 -0.001192903  0.001060426
confint(f4)
#>           2.5 %    97.5 %
#> alpha 0.4730604 3.2459734
#> beta  0.4068378 2.1474058
#> l     0.1439004 0.3780504
#> u     0.7921607 0.9198099
anova(f2, f4)
#> Analysis of deviance / information criteria for strong true score models
#> 
#> Fitted to N = 796 examinees, 23 items. LR tests compare each model with the previous one when they are nested (ML fits).
#> 
#> Models 1 and 2: the restriction puts l = 0, u = 1 on the boundary of the parameter space; the chi-square p-value is only approximate (use `boot` for a parametric bootstrap p-value).
#> 
#>    npar  logLik    AIC    BIC  Chisq Df Pr(>Chisq)  
#> f2    2 -2209.1 4422.1 4431.5                       
#> f4    4 -2205.0 4418.0 4436.7 8.0783  2    0.01761 *
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
# \donttest{
anova(f2, f4, boot = 99, seed = 1)
#> Analysis of deviance / information criteria for strong true score models
#> 
#> Fitted to N = 796 examinees, 23 items. LR tests compare each model with the previous one when they are nested (ML fits).
#> 
#> Models 1 and 2: the restriction puts l = 0, u = 1 on the boundary of the parameter space; the chi-square p-value is only approximate; see the parametric bootstrap p-value.
#> 
#> Models 1 and 2: parametric bootstrap from the restricted model, 98 of 99 replicates successful.
#> 
#>    npar  logLik    AIC    BIC  Chisq Df Pr(>Chisq) Pr(boot)  
#> f2    2 -2209.1 4422.1 4431.5                                
#> f4    4 -2205.0 4418.0 4436.7 8.0783  2   0.017612   0.0404 *
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
# }
sim <- simulate(f4, nsim = 2, seed = 1)
colSums(sim)
#> sim_1 sim_2 
#>   796   796 
```
