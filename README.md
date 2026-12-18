# strongtrue <img src="man/figures/logo.png" align="right" height="139" alt="strongtrue logo" />

<!-- badges: start -->
[![R-CMD-check](https://github.com/rgempp/strongtrue/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/rgempp/strongtrue/actions/workflows/R-CMD-check.yaml)
[![Codecov test coverage](https://codecov.io/gh/rgempp/strongtrue/branch/main/graph/badge.svg)](https://app.codecov.io/gh/rgempp/strongtrue?branch=main)
[![CRAN status](https://www.r-pkg.org/badges/version/strongtrue)](https://CRAN.R-project.org/package=strongtrue)
[![Lifecycle: stable](https://img.shields.io/badge/lifecycle-stable-brightgreen.svg)](https://lifecycle.r-lib.org/articles/stages.html#stable)
<!-- badges: end -->

`strongtrue` fits *strong true score models* to number-correct test scores in
R: the two-parameter beta binomial (2PB), the four-parameter beta binomial
(4PB) and the four-parameter beta compound binomial with Lord's two-term
approximation (4PCB), by the method of moments (Hanson, 1991) or by maximum
likelihood. From a fitted model it derives

* goodness of fit and model comparison (`anova()`, `AIC()`, `BIC()`);
* conditional standard errors of measurement (CSEM) and reliability, on the raw
  and on transformed (scale-score) metrics;
* posterior true-score estimates with credible intervals;
* the effect of changing the test length;
* classification consistency and accuracy (Hanson and Brennan, 1990;
  Livingston and Lewis, 1995), with several cut scores;
* bootstrap standard errors and intervals for any of these.

## Installation

The package is not on CRAN yet. Install the development version from GitHub:

```r
# install.packages("remotes")
remotes::install_github("rgempp/strongtrue")
```

## Example

The package contains the score distributions of the Extraversion scale of the
Chilean EPQ-R (23 items, reliability 0.72) used by Gempp and Chesta (2007).

```r
library(strongtrue)
d <- epqr[epqr$scale == "Extraversion" & epqr$sex == "M", c("score", "freq")]
fit <- stst_fit(d, n_items = 23, model = "4PCB", reliability = 0.72)
fit
#> Parameters:
#>  alpha   beta      l      u      k
#> 1.7740 1.2150 0.2589 0.8570 1.1690

csem(fit, tau = c(0.2, 0.5, 0.8))     # conditional SEM given the true score
true_score(fit, x = c(5, 12, 20))     # posterior of the true score
classify(fit, cuts = 12)              # accuracy and consistency of a cut
```

See the vignettes: `vignette("strongtrue")` introduces the models, fitting
methods and functions; `vignette("act-math")` analyses a classic educational
test, including classification accuracy and consistency; and
`vignette("epqr-replication")` applies the models to a personality test,
replicates the 2007 EPQ-R analysis and adds bootstrap intervals and
classification indices.

## Related packages

* `betafunctions` (2.0.0) provides beta and beta-binomial distributions, moment
  fitting and classification (Hanson-Brennan, Livingston-Lewis and
  multinomial) indices, but no conditional SEMs, standard errors or fitted-model
  objects.
* `emreliability` (1.0.0) provides binomial and compound-binomial conditional
  SEMs, without true-score distributions.
* `csemTools` (0.2.1) computes conditional SEMs from item responses with
  several classical test theory methods (binomial, compound binomial,
  Thorndike, Feldt-Qualls, split-half and others), bootstrap CSEMs, CSEMs for
  scale scores and comparisons with the overall SEM; it does not fit a
  true-score distribution, so it has no posterior true-score estimates or
  classification indices.
* `strongtrue` combines these in fitted-model objects (`stst_fit`) with
  `print`, `summary`, `plot`, `vcov`, `confint`, `anova` and `simulate`
  methods, CSEM and reliability on scale scores, true-score estimates,
  classification indices and bootstrap, all derived from one fitted
  true-score model and usable with frequency tables alone.

## Validation

The test suite reproduces, to the printed precision, the parameters, moments,
chi-square statistics and conditional SEMs of the EPQ-R analysis of Gempp and
Chesta (2007) for the eight scale-by-sex cases, the scale-score SEM and
reliability (seven cases to about 1e-5; Psychoticism in men to 2e-4, where the
2007 integration is itself inexact), the Equating Recipes four-parameter beta
binomial fits, and the Hanson-Brennan and Livingston-Lewis examples of the
BB-CLASS manual (Brennan, 2004). Tests that rely on data whose redistribution
terms are unclear are kept outside the package.

## References

Brennan, R. L. (2004). *Manual for BB-CLASS: A computer program that uses the
beta-binomial model for classification consistency and accuracy, Version 1.1*
(CASMA Research Report No. 9). Center for Advanced Studies in Measurement and
Assessment, University of Iowa.

Gempp, R., & Chesta, S. (2007). Errores estándar de medida condicionales para
las normas metropolitanas de la adaptación chilena del EPQ-R: Aplicación de un
modelo binomial a un test de personalidad. *Terapia Psicológica, 25*(1), 51-62.

Hanson, B. A. (1991). *Method of moments estimates for the four-parameter beta
compound binomial model and the calculation of classification consistency
indexes* (ACT Research Report 91-5). ACT.

Hanson, B. A., & Brennan, R. L. (1990). An investigation of classification
consistency indexes estimated under alternative strong true score models.
*Journal of Educational Measurement, 27*, 345-359.

Livingston, S. A., & Lewis, C. (1995). Estimating the consistency and accuracy
of classifications based on test scores. *Journal of Educational Measurement,
32*, 179-197.

## License

GPL-3.
