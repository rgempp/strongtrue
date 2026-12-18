# Classification consistency and accuracy

Classification consistency and accuracy of decisions based on cut scores
of the observed number-correct score, implied by a fitted strong true
score model: the beta-binomial approach of Hanson and Brennan (1990),
extended to several categories (`classify()`), and the procedure of
Livingston and Lewis (1995) for scores that are not numbers of
dichotomous items (`classify_ll()`).

## Usage

``` r
classify(
  fit,
  cuts,
  metric = c("raw", "proportion"),
  method = c("HB", "LL"),
  true_cuts = NULL,
  conditional = FALSE,
  tau = NULL,
  ...
)

classify_ll(
  x,
  reliability,
  cuts,
  min = NULL,
  max = NULL,
  metric = c("raw", "proportion"),
  true_cuts = NULL,
  model = c("4PB", "2PB"),
  bounds = c(NA, NA),
  conditional = FALSE,
  tau = NULL,
  ...
)

# S3 method for class 'stst_class'
print(x, digits = 4L, ...)

# S3 method for class 'stst_class'
summary(object, ...)

# S3 method for class 'summary.stst_class'
print(x, digits = 4L, ...)
```

## Arguments

- fit:

  A fitted `"stst_fit"` object.

- cuts:

  Increasing cut scores. With `metric = "raw"` they are in the raw-score
  metric (`0` to `n_items`; for `classify_ll()`, the metric of the
  reported scores); with `metric = "proportion"`, proportions of the
  score range (`x = p * n_items`, or `min + p * (max - min)`).

- metric:

  `"raw"` (default) or `"proportion"`: the metric of `cuts`.

- method:

  `"HB"` (Hanson and Brennan, 1990; the error model of the fit) or
  `"LL"` (Livingston and Lewis, 1995: always the binomial error model).

- true_cuts:

  Optional true cut scores in the proportion-correct metric (one for
  each cut, increasing, in `[0, 1]`); default `cuts / n_items` (see
  Definitions).

- conditional:

  Logical; also return conditional indices.

- tau:

  Grid of true scores in `[0, 1]` for `conditional$by_tau`; default 101
  values on `[l, u]`.

- ...:

  Ignored.

- x:

  For `classify_ll()`, the reported scores: a numeric vector, a
  data.frame with columns `score` and `freq`, or a one-dimensional
  `table`. For the methods, an object of class `"stst_class"`.

- reliability:

  Reliability of the reported scores (`classify_ll()`), in `(0, 1)`.

- min, max:

  Lowest and highest possible score for `classify_ll()`; default the
  lowest and highest observed score (as BB-CLASS does).

- model:

  `"4PB"` (default) or `"2PB"` true-score distribution for
  `classify_ll()`.

- bounds:

  Optional fixed limits `c(l, u)` (`NA` = free) of the four-parameter
  beta, as in
  [`stst_fit()`](https://gempp.cl/strongtrue/reference/stst_fit.md).

- digits:

  Digits to print.

- object:

  An object of class `"stst_class"`.

## Value

An object of class `"stst_class"`, a list with `method`, `model`,
`n_items` (the number of items, or the effective test length), `params`
(fitted beta and `k`), `cuts` (a data.frame with the cut scores `cut`,
for `method = "HB"` the integer score that reaches them `cut_int`, and
the true cuts `true_cut`; for `classify_ll()` `cut` is on the rescaled
metric and `cut_reported` gives the cuts in the reported metric),
`categories`, `accuracy`, `consistency` (each a list with the `K x K`
table and the indices), `overall` (named vector `accuracy`,
`false_positive`, `false_negative`, `consistency`, `chance`, `kappa`),
`by_cut`, `actual` (tables relative to the observed proportions, when
the data are available), `conditional` (`NULL` unless requested) and,
for `classify_ll()`, `ll` (effective test length, moments, fit rule).

## Definitions

With `K - 1` cut scores `x_1 < ... < x_(K-1)` an examinee is placed in
category `j + 1` when the observed score `X` reaches `x_j` but not
`x_(j+1)` (`X >= x_j`, the BB-CLASS convention); with `method = "HB"`
non-integer cut scores act as the next integer. Let `g` be the fitted
beta distribution of the proportion-correct true score `tau` and
`P(X = x | tau)` the error model (binomial or Lord's two-term compound
binomial,
[`dcbinom2()`](https://gempp.cl/strongtrue/reference/dcbinom2.md)).
*True* categories are defined with true cut scores `t_1 < ... < t_(K-1)`
in the proportion-correct metric: `tau` is in category `j + 1` when
`t_j <= tau < t_(j+1)`. By default `t_j = x_j / n` (BB-CLASS's default
`tcut`); `true_cuts` overrides it.

- *Accuracy.* The joint distribution of the true category (rows) and of
  the category of the observed score on the same occasion (columns),
  `P(tau in t, X in x) = int_t P(X in x | tau) g(tau) dtau`. `accuracy`
  (the probability of a correct classification) is its trace;
  `false_positive` is the sum of the entries above the diagonal (true
  category lower than the observed one) and `false_negative` the sum
  below it, as in BB-CLASS.

- *Consistency.* The joint distribution of the categories of two
  independent parallel administrations,
  `P(X1 in i, X2 in j) = int P(X in i | tau) P(X in j | tau) g(tau) dtau`;
  `consistency` is its trace (`p`), `chance` is `sum_j P(X in j)^2`
  (`p_c`) and `kappa = (p - p_c) / (1 - p_c)`.

- `by_cut` repeats the indices dichotomising at each cut.

- `actual` rescales the columns of both tables to the observed category
  proportions of the data (the "actual observed scores" tables of
  BB-CLASS and the version of Livingston and Lewis, 1995, that compares
  the model with the actual score distribution).

## Computation

Integrals are not evaluated on a grid of `tau`. Those over the whole
distribution use a Gauss-Jacobi rule for the beta (exact, since the
integrands are polynomials in `tau`); those over an interval between
true cuts use cumulative integrals with rules that incorporate the
singularity of the density at a limit, so results are accurate when
`alpha < 1` or `beta < 1`. They agree with the 1000-point quadrature of
BB-CLASS (Brennan, 2004) to its printed precision. With `k > 0` the
two-term approximation can give small negative probabilities; they are
not truncated here, so all tables sum to one exactly.

## Conditional indices (`conditional = TRUE`)

`conditional$by_score` gives, for each observed score `x` and its
category, the posterior probability of each true category given `X = x`
(`post_t1`, ...), the conditional `accuracy` (the posterior probability
that the examinee's true category is the category assigned by `x`) and
the conditional `consistency` (the probability that a second parallel
administration gives the same category, averaged over the posterior of
`tau`). `conditional$by_tau` gives, on a grid of true scores, the
probabilities of the observed categories given `tau`, the accuracy (the
probability of the category of `tau`) and the consistency
`sum_j P(X in j | tau)^2`. Averaged with the observed-score
probabilities (`by_score$prob`) or integrated over `g`, they give the
marginal indices.

## Livingston and Lewis procedure

`classify_ll()` computes the effective test length
`n_eff = ((mean - min) (max - mean) - r var) / (var (1 - r))`, rounded
to the nearest integer (halves up), where `mean` and `var` (divisor `N`)
are the moments of the reported scores, `min` and `max` the lowest and
highest score and `r` the reliability. Scores are rescaled to
`0, ..., n_eff` (`(X - min) n_eff / (max - min)`) and the beta-binomial
model is fitted by the method of moments (Hanson, 1991) to the first
four moments of the rescaled scores (which are not rounded), always with
the binomial error model. Cuts in the reported metric are rescaled in
the same way, `x'_j = n_eff (x_j - min) / (max - min)`, which is
generally not an integer. The rescaled scores are treated as rounded
continuous scores (linear interpolation of the distribution function
between `x - 1/2` and `x + 1/2`, as in Livingston and Lewis, 1995, p.
184): the score `x` is below the cut `c` with probability
`min(max(c + 1/2 - x, 0), 1)`. For example, with `c = 21.91` the score
22 is assigned to the lower category with probability `0.41`. With this
rule the manual's example (non-integer rescaled cuts) is reproduced; the
manual does not say how integer rescaled cuts are treated, and here they
split the score at the cut in two halves (a cut at 0 or below classifies
everybody in the upper category). `classify()` with `method = "LL"` on a
fit to scores that already are on the `0, ..., n_eff` scale applies the
same binomial error model and interpolation, ignoring `k`;
`method = "HB"` always uses crisp integer cuts (`X >= ceiling(cut)`).
The default true cut scores are `(x_j - min) / (max - min)`. The actual
observed category proportions (`actual`) are computed from the reported
scores with crisp cuts (`X >= x_j`).

The model for the rescaled scores is fitted by the method of moments
with the same rules as
[`stst_fit()`](https://gempp.cl/strongtrue/reference/stst_fit.md) (four
moments, falling back to three or two; the rule and any note are stored
in `ll`). The chi-square goodness of fit of the manual is not computed.
`classify_ll()` has no bootstrap (there is no `"stst_fit"` object); to
bootstrap LL results fit the rescaled integer scores with
[`stst_fit()`](https://gempp.cl/strongtrue/reference/stst_fit.md) and
use `method = "LL"`.

## References

Brennan, R. L. (2004). *Manual for BB-CLASS: A Computer Program that
uses the Beta-Binomial Model for Classification Consistency and
Accuracy* (CASMA Research Report No. 9). Center for Advanced Studies in
Measurement and Assessment, University of Iowa.

Hanson, B. A. (1991). *Method of moments estimates for the
four-parameter beta compound binomial model and the calculation of
classification consistency indexes* (ACT Research Report 91-5). American
College Testing.

Hanson, B. A., & Brennan, R. L. (1990). An investigation of
classification consistency indexes estimated under alternative strong
true score models. *Journal of Educational Measurement*, 27, 345-359.

Lee, W., Hanson, B. A., & Brennan, R. L. (2002). Estimating consistency
and accuracy indices for multiple classifications. *Applied
Psychological Measurement*, 26(4), 412-432.

Livingston, S. A., & Lewis, C. (1995). Estimating the consistency and
accuracy of classifications based on test scores. *Journal of
Educational Measurement*, 32, 179-197.

## Examples

``` r
d <- epqr[epqr$scale == "Extraversion" & epqr$sex == "M", c("score", "freq")]
fit <- stst_fit(d, n_items = 23, reliability = 0.72)
cl <- classify(fit, cuts = 12)
cl
#> Classification consistency and accuracy, Hanson and Brennan (1990)
#> Model: 4PCB beta(1.774, 1.215) on [0.2589, 0.857], Lord's k = 1.169; items = 23; 2 categories
#> Cut scores (observed score >= cut):
#>   cut  cut_int  true_cut
#>    12       12    0.5217
#> 
#> Accuracy (rows: true category, columns: observed category)
#>       x1      x2      marg  
#> t1    0.2099  0.0756  0.2855
#> t2    0.0572  0.6573  0.7145
#> marg  0.2671  0.7329  1.0000
#> correct = 0.8672; false positive = 0.0756; false negative = 0.0572
#> 
#> Consistency (two parallel administrations)
#>       x1      x2      marg  
#> x1    0.1768  0.0903  0.2671
#> x2    0.0903  0.6425  0.7329
#> marg  0.2671  0.7329  1.0000
#> p = 0.8193; p chance = 0.6085; kappa = 0.5385; misclassification = 0.1807
classify(fit, cuts = c(8, 15))$overall
#>       accuracy false_positive false_negative    consistency         chance 
#>     0.78280179     0.12489942     0.09229879     0.70632818     0.44671375 
#>          kappa 
#>     0.46922263 
head(classify(fit, cuts = 12, conditional = TRUE)$conditional$by_score)
#>   x         prob category  accuracy consistency   post_t1      post_t2
#> 1 0 5.158926e-06        1 1.0000000   0.9773514 1.0000000 0.000000e+00
#> 2 1 6.864629e-05        1 1.0000000   0.9702820 1.0000000 0.000000e+00
#> 3 2 4.168236e-04        1 0.9999677   0.9611054 0.9999677 3.231787e-05
#> 4 3 1.593068e-03        1 0.9993846   0.9484751 0.9993846 6.154461e-04
#> 5 4 4.402915e-03        1 0.9975763   0.9306833 0.9975763 2.423745e-03
#> 6 5 9.541187e-03        1 0.9927391   0.9054972 0.9927391 7.260899e-03

# sampling variability of the indices
b <- stst_boot(fit, R = 20, seed = 1, statistic = function(f)
  classify(f, cuts = 12)$overall[c("accuracy", "consistency", "kappa")])
b
#> Bootstrap (parametric): 20 replicates requested, 20 successful, 0 failed
#>             estimate       bias std.error
#> accuracy      0.8672 -0.0009175  0.004957
#> consistency   0.8193 -0.0012930  0.006469
#> kappa         0.5385 -0.0022650  0.012270

# Livingston and Lewis: reported scores of a 0-100 scale
set.seed(2)
sc <- round(100 * rbeta(400, 6, 3))
classify_ll(sc, reliability = 0.85, cuts = 60, min = 0, max = 100)
#> Classification consistency and accuracy, Livingston and Lewis (1995)
#> Model: 4PB beta(5.421, 2.858) on [0.03706, 0.9812], binomial errors; effective test length = 53; 2 categories
#> Effective test length = 53.23487, rounded 53; reported scores 0 to 100
#> Moments fitted: 4 (4 moments)
#> Cut scores (observed score >= cut):
#>    cut  true_cut  cut_reported
#>   31.8       0.6            60
#> 
#> Accuracy (rows: true category, columns: observed category)
#>       x1      x2      marg  
#> t1    0.2885  0.0516  0.3400
#> t2    0.0612  0.5988  0.6600
#> marg  0.3497  0.6503  1.0000
#> correct = 0.8873; false positive = 0.0516; false negative = 0.0612
#> 
#> Consistency (two parallel administrations)
#>       x1      x2      marg  
#> x1    0.2708  0.0789  0.3497
#> x2    0.0789  0.5714  0.6503
#> marg  0.3497  0.6503  1.0000
#> p = 0.8422; p chance = 0.5452; kappa = 0.6530; misclassification = 0.1578
```
