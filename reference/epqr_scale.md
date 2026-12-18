# Raw-to-scale conversion tables for the EPQ-R scales

Conversion tables from number-correct scores to scale scores for the
eight EPQ-R scale and sex combinations of
[epqr](https://gempp.cl/strongtrue/reference/epqr.md), from the analyses
of Gempp and Chesta (2007). They are the conversion inputs of
[`csem()`](https://gempp.cl/strongtrue/reference/csem.md),
[`reliability()`](https://gempp.cl/strongtrue/reference/reliability.md)
and
[`true_score()`](https://gempp.cl/strongtrue/reference/true_score.md).

## Usage

``` r
epqr_scale
```

## Format

A data.frame with 416 rows and 5 variables:

- scale:

  Scale, as in [epqr](https://gempp.cl/strongtrue/reference/epqr.md).

- sex:

  `"M"` or `"F"`.

- form:

  `"old"`: the conversion of the original form (the input scale file of
  the equating analysis, scale scores rounded); `"new"`: the conversion
  of the equated new form (the scale scores reported by the equating
  program, used for the conditional s.e.m. and the scale reliability of
  Gempp and Chesta, 2007).

- raw:

  Number-correct score, `0:n_items` of the scale.

- scale_score:

  Scale score.

To use a table, take the rows of one scale, sex and form and pass them
as `scale`; the column `scale_score` is recognised as the scale score
(the columns used are `raw` and `scale_score`).

## Source

EPQ-R conversion tables, analysis files of Gempp and Chesta (2007); data
supplied by the package author.

## References

Gempp, R., & Chesta, S. (2007). Errores estándar de medida condicionales
para las normas metropolitanas de la adaptación chilena del EPQ-R:
Aplicación de un modelo binomial a un test de personalidad. *Terapia
Psicológica, 25*(1), 51-62.

## Examples

``` r
tab <- epqr_scale[epqr_scale$scale == "Extraversion" &
                  epqr_scale$sex == "M" & epqr_scale$form == "new", ]
head(tab)
#>           scale sex form raw scale_score
#> 25 Extraversion   M  new   0       27.68
#> 26 Extraversion   M  new   1       29.41
#> 27 Extraversion   M  new   2       31.14
#> 28 Extraversion   M  new   3       32.87
#> 29 Extraversion   M  new   4       34.60
#> 30 Extraversion   M  new   5       36.33
```
