# EPQ-R frequency distributions (Chilean sample)

Frequency distributions of number-correct scores on four scales of the
Eysenck Personality Questionnaire-Revised (EPQ-R), Chilean
standardisation sample (Kaplan & Liberman, 1992), separately for men and
women. They are the eight distributions analysed with the four-parameter
beta compound binomial model in Gempp and Chesta (2007).

## Usage

``` r
epqr
```

## Format

A data.frame with 208 rows and 4 variables:

- scale:

  Scale: `"Extraversion"`, `"Neuroticism"`, `"Psychoticism"` or `"Lie"`
  (the L scale; labelled Veracidad in the original analysis files).

- sex:

  `"M"` (men) or `"F"` (women).

- score:

  Number-correct score, `0:n_items` for the scale.

- freq:

  Number of examinees with that score.

The attribute `"cases"` is a data.frame with one row per scale and sex
(`scale`, `sex`, `n_items`, `N`, `reliability`); the named vectors in
the attributes `"n_items"` and `"reliability"` give the number of items
and the (two-decimal) reliability coefficient used in the original
analysis, with names of the form `"Extraversion.M"`. The reliability is
needed to compute Lord's k.

## Source

EPQ-R Chilean sample, analysis files of Gempp and Chesta (2007); data
supplied by the package author.

## Details

The frequency tables are those used as input in the original analyses;
they do not reproduce exactly the means reported in the published
descriptive table of the standardisation sample (differences in the
second decimal), so they should be regarded as the analysis files rather
than as the original raw data.

## References

Gempp, R., & Chesta, S. (2007). Errores estándar de medida condicionales
para las normas metropolitanas de la adaptación chilena del EPQ-R:
Aplicación de un modelo binomial a un test de personalidad. *Terapia
Psicológica, 25*(1), 51-62.

Kaplan, M., & Liberman, L. (1992). *Estandarización del Test EPQ-R
(Eysenck Personality Questionnaire, Revised version) adaptación
Bustos-Meneses 1991, a la población urbana adulta del área metropolitana
de Chile* \[Tesis de licenciatura no publicada\]. Escuela de Psicología,
Universidad Diego Portales.

## Examples

``` r
cases <- attr(epqr, "cases")
d <- epqr[epqr$scale == "Extraversion" & epqr$sex == "M", ]
fit <- stst_fit(d[, c("score", "freq")], n_items = 23, reliability = 0.72)
coef(fit)
#>     alpha      beta         l         u         k 
#> 1.7739904 1.2151876 0.2588756 0.8569746 1.1689744 
```
