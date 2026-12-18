# Bootstrap for strong true score fits

Refits the model to resampled score frequencies and summarises the
sampling distribution of the parameters or of any function of the fit
(reliability, CSEM, posterior summaries, ...). It also provides the
uncertainty of method-of-moments fits, for which there is no analytic
variance matrix.

## Usage

``` r
stst_boot(
  fit,
  R = 200,
  type = c("parametric", "nonparametric", "persons"),
  statistic = function(fit) coef(fit),
  seed = NULL
)

# S3 method for class 'stst_boot'
print(x, digits = max(3L, getOption("digits") - 3L), ...)

# S3 method for class 'stst_boot'
confint(object, parm, level = 0.95, ...)

# S3 method for class 'stst_boot'
vcov(object, ...)

# S3 method for class 'stst_boot'
plot(
  x,
  parm,
  level = 0.95,
  col = "#56B4E9",
  line_col = "#D55E00",
  breaks = "Sturges",
  ...
)
```

## Arguments

- fit:

  A fitted `"stst_fit"` object.

- R:

  Number of bootstrap replicates.

- type:

  `"parametric"` (default), `"nonparametric"` or `"persons"` (item
  matrices only).

- statistic:

  A function of a `"stst_fit"` object that returns a numeric vector of
  fixed length (default [`coef()`](https://rdrr.io/r/stats/coef.html),
  the parameters). For example
  `function(f) c(rel = reliability(f)$raw$reliability_model)`.

- seed:

  `NULL` or an integer; the random-number state is restored on exit, as
  in [`stats::simulate()`](https://rdrr.io/r/stats/simulate.html).

- x:

  An object of class `"stst_boot"`.

- digits:

  Digits to print.

- ...:

  Ignored.

- object:

  An object of class `"stst_boot"` (for `confint` and `vcov`).

- parm:

  Names or indices of the statistics; default those that vary across
  replicates.

- level:

  Confidence level.

- col, line_col:

  Colours of the histogram bars and of the lines that mark the estimate
  (solid) and the percentile interval (dashed).

- breaks:

  Passed to [`graphics::hist()`](https://rdrr.io/r/graphics/hist.html).

## Value

`stst_boot` returns an object of class `"stst_boot"`, a list with `t0`
(the statistic on the original fit), `replicates` (matrix with one row
per successful replicate), `se` (standard deviation of the replicates),
`bias` (mean of the replicates minus `t0`), `R`, `n_ok`, `n_failed`,
`type` and `seed`. `confint` gives equal-tailed percentile intervals of
the replicates and `vcov` their covariance matrix.

## Details

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws one
histogram of the replicates per statistic (those that vary, unless
`parm` is given), with the estimate on the original fit and the
equal-tailed percentile interval of `level`.

## Resampling

`type = "parametric"` draws `R` multinomial frequency tables of size `N`
from the fitted cell probabilities (with
[`simulate.stst_fit()`](https://gempp.cl/strongtrue/reference/stst_fit-inference.md);
negative probabilities are set to zero). `type = "nonparametric"` draws
them from the observed relative frequencies (resampling examinees with
replacement). Each table is analysed with the same specification as the
original fit: the model, estimation method, fixed limits, `control` and
Lord's `k`. If `k` was computed from a reliability, the same reliability
value is used (the value supplied or, for item matrices, the KR-20 of
the original data, which is not resampled) and `k` is recomputed from
the resampled moments; a user-supplied `k` is kept and an estimated `k`
is re-estimated. The nonparametric bootstrap therefore resamples the
score distribution only.

`type = "persons"` is available when the model was fitted to an item
matrix: it resamples examinees (rows of the matrix) with replacement and
refits the model to each resampled matrix, recomputing KR-20 and Lord's
`k` from it (unless a reliability was supplied to
[`stst_fit()`](https://gempp.cl/strongtrue/reference/stst_fit.md), which
is then kept). It therefore also reflects the sampling variability of
the reliability coefficient, which the other two types hold fixed.

Refits that fail (an error, no admissible solution, or non-convergence
of the ML optimiser) are dropped and counted in `n_failed`; with `R`
small and small samples the bootstrap distribution then rests on the
successful refits only, which can bias it. Warnings of the refits are
suppressed.

## Examples

``` r
d <- epqr[epqr$scale == "Extraversion" & epqr$sex == "M", c("score", "freq")]
fit <- stst_fit(d, n_items = 23, reliability = 0.72)
b <- stst_boot(fit, R = 20, seed = 1)
b
#> Bootstrap (parametric): 20 replicates requested, 20 successful, 0 failed
#>       estimate      bias std.error
#> alpha   1.7740  0.151700   0.80590
#> beta    1.2150  0.076650   0.44660
#> l       0.2589 -0.007508   0.07011
#> u       0.8570  0.003133   0.03073
#> k       1.1690  0.061080   0.51990
confint(b)
#>           2.5 %    97.5 %
#> alpha 0.8364340 3.5549263
#> beta  0.6529852 2.1054254
#> l     0.1335279 0.3556654
#> u     0.8147286 0.9198997
#> k     0.2838325 2.0975259
# \donttest{
b2 <- stst_boot(fit, R = 200, type = "nonparametric", seed = 2,
                statistic = function(f) reliability(f)$raw$reliability_model)
confint(b2)
#>    2.5 % 97.5 %
#> V1  0.72   0.72
confint(fit, method = "boot", R = 100, seed = 3)
#>           2.5 %    97.5 %
#> alpha 0.7718360 3.4824428
#> beta  0.5760832 2.2893345
#> l     0.1105198 0.3569707
#> u     0.8036294 0.9223215
#> k     0.1228419 1.8691239
# }
```
