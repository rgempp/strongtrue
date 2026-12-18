# Methods for `stst_fit` objects

Methods for `stst_fit` objects

## Usage

``` r
# S3 method for class 'stst_fit'
print(x, digits = max(3L, getOption("digits") - 3L), ...)

# S3 method for class 'stst_fit'
summary(object, ...)

# S3 method for class 'summary.stst_fit'
print(x, digits = max(3L, getOption("digits") - 3L), ...)

# S3 method for class 'stst_fit'
coef(object, ...)

# S3 method for class 'stst_fit'
fitted(object, ...)

# S3 method for class 'stst_fit'
residuals(object, type = c("pearson", "response", "deviance"), ...)

# S3 method for class 'stst_fit'
nobs(object, ...)

# S3 method for class 'stst_fit'
plot(x, which = 1:2, main = NULL, col = c("grey70", "#D55E00", "#0072B2"), ...)
```

## Arguments

- x, object:

  An object of class `"stst_fit"` (or `"summary.stst_fit"` for the print
  method of the summary).

- digits:

  Number of significant digits to print.

- ...:

  Further arguments: ignored by `print`, `summary`, `coef`, `fitted`,
  `residuals` and `nobs`; passed to
  [`graphics::plot()`](https://rdrr.io/r/graphics/plot.default.html) for
  the first panel of `plot`.

- type:

  For `residuals`: `"pearson"` (default; `(O - E) / sqrt(E)`, `NA` where
  the fitted frequency is not positive), `"response"` (`O - E`) or
  `"deviance"` (signed square root of the cell contribution to the
  likelihood-ratio statistic).

- which:

  For `plot`: `1` for observed against fitted frequencies, `2` for the
  true-score density; the default shows both side by side.

- main:

  Optional title for `plot`; a vector of length 2 titles the two panels
  when both are shown.

- col:

  For `plot`: colours of the observed frequencies, the fitted
  frequencies and the true-score density, in that order (Okabe-Ito
  colours by default).

## Value

`print` returns `x` invisibly. `summary` returns an object of class
`"summary.stst_fit"` (a list with `coefficients`, `moments`, `gof`,
`reliability` and `fit_rule`). `coef` returns the named parameter vector
`alpha`, `beta`, `l`, `u`, `k`. `fitted` returns the expected
frequencies over `0:n_items`, `residuals` the residuals, `nobs` the
number of examinees `N`, and `plot` returns `NULL` invisibly.

## Examples

``` r
fit <- stst_fit(table(rbinom(300, 20, rbeta(300, 4, 3))), n_items = 20,
                model = "2PB")
summary(fit)
#> Strong true score model: 2PB
#> Call: stst_fit(x = table(rbinom(300, 20, rbeta(300, 4, 3))), n_items = 20,      model = "2PB")
#> N = 300, items = 20
#> Rule: 2 moments (both limits fixed) (2 moments fitted)
#> 
#> Parameters:
#>       estimate
#> alpha    3.814
#> beta     3.076
#> l        0.000
#> u        1.000
#> k        0.000
#> 
#> Moments (true mean and sd on the raw-score scale):
#>          raw  fitted    true
#> mean 11.0700 11.0700 11.0700
#> sd    4.1040  4.1040  3.5400
#> skew -0.2879 -0.1375 -0.4103
#> kurt  2.4960  2.3980  2.6030
#> 
#> Reliability:
#> model-implied 
#>        0.7438 
#> (Lord's k: none (binomial errors))
#> 
#> Goodness of fit:
#>         chisq df      p
#> Pearson 22.52 18 0.2097
#> LR      22.11 18 0.2270
round(head(fitted(fit)), 2)
#>     0     1     2     3     4     5 
#>  0.42  1.43  3.11  5.41  8.21 11.35 
round(head(residuals(fit)), 2)
#>     0     1     2     3     4     5 
#> -0.64  2.14 -0.63 -0.17  1.67  0.49 
nobs(fit)
#> [1] 300
plot(fit)
```
