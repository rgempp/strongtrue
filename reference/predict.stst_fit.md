# Predict the true score of new examinees

[`predict()`](https://rdrr.io/r/stats/predict.html) method for
`"stst_fit"` objects: the posterior of the true score given observed
scores, see
[`true_score()`](https://gempp.cl/strongtrue/reference/true_score.md).

## Usage

``` r
# S3 method for class 'stst_fit'
predict(object, newdata, level = 0.95, scale = NULL, ...)
```

## Arguments

- object:

  A fitted `"stst_fit"` object.

- newdata:

  Observed number-correct scores: a numeric vector, or a data.frame with
  a column `score` (or `x`). Default: all scores `0:n`.

- level, scale, ...:

  `level` and `scale` as in
  [`true_score()`](https://gempp.cl/strongtrue/reference/true_score.md);
  other arguments (e.g. `grid`) are passed to it.

## Value

The data.frame of
[`true_score()`](https://gempp.cl/strongtrue/reference/true_score.md),
with one row for each element of `newdata`.

## See also

[`true_score()`](https://gempp.cl/strongtrue/reference/true_score.md)

## Examples

``` r
d <- epqr[epqr$scale == "Extraversion" & epqr$sex == "M", c("score", "freq")]
fit <- stst_fit(d, n_items = 23, reliability = 0.72)
predict(fit, newdata = c(8, 15))
#>    x  tau_mean     tau_sd tau_lower tau_upper  raw_mean   raw_sd raw_lower
#> 1  8 0.4153370 0.07470873 0.2896203 0.5746820  9.552751 1.718301  6.661268
#> 2 15 0.6482911 0.08403002 0.4749525 0.8002522 14.910695 1.932691 10.923906
#>   raw_upper raw_rmse
#> 1  13.21769 2.315943
#> 2  18.40580 1.934753
```
