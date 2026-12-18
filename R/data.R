#' EPQ-R frequency distributions (Chilean sample)
#'
#' Frequency distributions of number-correct scores on four scales of the
#' Eysenck Personality Questionnaire-Revised (EPQ-R), Chilean standardisation
#' sample (Kaplan & Liberman, 1992), separately for men and women. They are the eight distributions
#' analysed with the four-parameter beta compound binomial model in
#' Gempp and Chesta (2007).
#'
#' The frequency tables are those used as input in the original analyses;
#' they do not reproduce exactly the means reported in the published
#' descriptive table of the standardisation sample (differences in the second
#' decimal), so they should be regarded as the analysis files rather than as
#' the original raw data.
#'
#' @format A data.frame with 208 rows and 4 variables:
#' \describe{
#'   \item{scale}{Scale: `"Extraversion"`, `"Neuroticism"`, `"Psychoticism"`
#'     or `"Lie"` (the L scale; labelled Veracidad in the original analysis
#'     files).}
#'   \item{sex}{`"M"` (men) or `"F"` (women).}
#'   \item{score}{Number-correct score, `0:n_items` for the scale.}
#'   \item{freq}{Number of examinees with that score.}
#' }
#' The attribute `"cases"` is a data.frame with one row per scale and sex
#' (`scale`, `sex`, `n_items`, `N`, `reliability`); the named vectors in the
#' attributes `"n_items"` and `"reliability"` give the number of items and the
#' (two-decimal) reliability coefficient used in the original analysis, with
#' names of the form `"Extraversion.M"`. The reliability is needed to compute
#' Lord's k.
#' @source EPQ-R Chilean sample, analysis files of Gempp and Chesta (2007);
#'   data supplied by the package author.
#' @references Gempp, R., & Chesta, S. (2007). Errores estándar de medida
#'   condicionales para las normas metropolitanas de la adaptación chilena
#'   del EPQ-R: Aplicación de un modelo binomial a un test de personalidad.
#'   *Terapia Psicológica, 25*(1), 51-62.
#'
#'   Kaplan, M., & Liberman, L. (1992). *Estandarización del Test EPQ-R
#'   (Eysenck Personality Questionnaire, Revised version) adaptación
#'   Bustos-Meneses 1991, a la población urbana adulta del área metropolitana
#'   de Chile* \[Tesis de licenciatura no publicada\]. Escuela de Psicología,
#'   Universidad Diego Portales.
#' @examples
#' cases <- attr(epqr, "cases")
#' d <- epqr[epqr$scale == "Extraversion" & epqr$sex == "M", ]
#' fit <- stst_fit(d[, c("score", "freq")], n_items = 23, reliability = 0.72)
#' coef(fit)
"epqr"

#' Raw-to-scale conversion tables for the EPQ-R scales
#'
#' Conversion tables from number-correct scores to scale scores for the
#' eight EPQ-R scale and sex combinations of [epqr], from the analyses of
#' Gempp and Chesta (2007). They are the conversion inputs of [csem()], [reliability()]
#' and [true_score()].
#'
#' @format A data.frame with 416 rows and 5 variables:
#' \describe{
#'   \item{scale}{Scale, as in [epqr].}
#'   \item{sex}{`"M"` or `"F"`.}
#'   \item{form}{`"old"`: the conversion of the original form (the input
#'     scale file of the equating analysis, scale scores rounded); `"new"`: the
#'     conversion of the equated new form (the scale scores reported by the
#'     equating program, used for the conditional s.e.m. and the scale
#'     reliability of Gempp and Chesta, 2007).}
#'   \item{raw}{Number-correct score, `0:n_items` of the scale.}
#'   \item{scale_score}{Scale score.}
#' }
#' To use a table, take the rows of one scale, sex and form and pass them
#' as `scale`; the column `scale_score` is recognised as the scale score
#' (the columns used are `raw` and `scale_score`).
#' @source EPQ-R conversion tables, analysis files of Gempp and Chesta
#'   (2007); data supplied by the package author.
#' @references Gempp, R., & Chesta, S. (2007). Errores estándar de medida
#'   condicionales para las normas metropolitanas de la adaptación chilena
#'   del EPQ-R: Aplicación de un modelo binomial a un test de personalidad.
#'   *Terapia Psicológica, 25*(1), 51-62.
#' @examples
#' tab <- epqr_scale[epqr_scale$scale == "Extraversion" &
#'                   epqr_scale$sex == "M" & epqr_scale$form == "new", ]
#' head(tab)
"epqr_scale"
