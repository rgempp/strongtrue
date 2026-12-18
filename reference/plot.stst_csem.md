# Plot conditional standard errors of measurement

Plots the CSEM returned by
[`csem()`](https://gempp.cl/strongtrue/reference/csem.md) against the
true score (`at = "true"`) or the observed score (`at = "observed"`), in
the raw or the scale metric. When the CSEMs were computed with
`se = "boot"`, the percentile intervals are drawn as a shaded band.

## Usage

``` r
# S3 method for class 'stst_csem'
plot(
  x,
  metric = c("auto", "raw", "scale"),
  band = TRUE,
  add = FALSE,
  col = "#0072B2",
  band_col = "#0072B233",
  xlab = NULL,
  ylab = NULL,
  main = NULL,
  ylim = NULL,
  ...
)
```

## Arguments

- x:

  An object returned by
  [`csem()`](https://gempp.cl/strongtrue/reference/csem.md).

- metric:

  `"auto"` (default: the scale metric when a conversion table was given,
  the raw metric otherwise), `"raw"` or `"scale"`.

- band:

  Draw the bootstrap interval band when it is available.

- add:

  Add to the current plot instead of starting a new one.

- col:

  Colour of the CSEM curve.

- band_col:

  Colour of the band (default: the curve colour, transparent).

- xlab, ylab, main:

  Axis labels and title; defaults depend on `at` and `metric`.

- ylim:

  Limits of the vertical axis; by default from zero to the largest CSEM
  or interval limit.

- ...:

  Further graphical parameters passed to
  [`graphics::plot()`](https://rdrr.io/r/graphics/plot.default.html)
  (for a new plot) or
  [`graphics::lines()`](https://rdrr.io/r/graphics/lines.html) (with
  `add = TRUE`).

## Value

`x`, invisibly.

## Examples

``` r
d <- epqr[epqr$scale == "Extraversion" & epqr$sex == "M", c("score", "freq")]
fit <- stst_fit(d, n_items = 23, reliability = 0.72)
tab <- epqr_scale[epqr_scale$scale == "Extraversion" &
                  epqr_scale$sex == "M" & epqr_scale$form == "new", ]
plot(csem(fit, scale = tab))
plot(csem(fit, scale = tab, at = "observed"), add = TRUE, col = "#D55E00")

# \donttest{
plot(csem(fit, scale = tab, at = "observed", se = "boot", R = 30, seed = 1))

# }
```
