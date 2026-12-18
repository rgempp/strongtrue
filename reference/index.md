# Package index

## Fitting

Fit the 2PB, 4PB and 4PCB models by the method of moments or maximum
likelihood, and compute Lord’s k.

- [`stst_fit()`](https://gempp.cl/strongtrue/reference/stst_fit.md) :
  Fit a strong true score model
- [`lord_k()`](https://gempp.cl/strongtrue/reference/lord_k.md) : Lord's
  k from the reliability

## Diagnostics of Lord’s k

Negative probabilities of Lord’s two-term approximation and the profile
likelihood of the 4PCB model over fixed values of k.

- [`lord_check()`](https://gempp.cl/strongtrue/reference/lord_check.md)
  [`print(`*`<stst_lord_check>`*`)`](https://gempp.cl/strongtrue/reference/lord_check.md)
  : Check the negative probabilities of Lord's two-term approximation
- [`profile_k()`](https://gempp.cl/strongtrue/reference/profile_k.md)
  [`plot(`*`<stst_profile_k>`*`)`](https://gempp.cl/strongtrue/reference/profile_k.md)
  : Profile likelihood of Lord's k

## S3 methods and inference

Printing, plotting, fitted values, goodness of fit, Wald intervals,
likelihood-ratio comparison and simulation.

- [`print(`*`<stst_fit>`*`)`](https://gempp.cl/strongtrue/reference/stst_fit-methods.md)
  [`summary(`*`<stst_fit>`*`)`](https://gempp.cl/strongtrue/reference/stst_fit-methods.md)
  [`print(`*`<summary.stst_fit>`*`)`](https://gempp.cl/strongtrue/reference/stst_fit-methods.md)
  [`coef(`*`<stst_fit>`*`)`](https://gempp.cl/strongtrue/reference/stst_fit-methods.md)
  [`fitted(`*`<stst_fit>`*`)`](https://gempp.cl/strongtrue/reference/stst_fit-methods.md)
  [`residuals(`*`<stst_fit>`*`)`](https://gempp.cl/strongtrue/reference/stst_fit-methods.md)
  [`nobs(`*`<stst_fit>`*`)`](https://gempp.cl/strongtrue/reference/stst_fit-methods.md)
  [`plot(`*`<stst_fit>`*`)`](https://gempp.cl/strongtrue/reference/stst_fit-methods.md)
  :

  Methods for `stst_fit` objects

- [`logLik(`*`<stst_fit>`*`)`](https://gempp.cl/strongtrue/reference/stst_fit-inference.md)
  [`vcov(`*`<stst_fit>`*`)`](https://gempp.cl/strongtrue/reference/stst_fit-inference.md)
  [`confint(`*`<stst_fit>`*`)`](https://gempp.cl/strongtrue/reference/stst_fit-inference.md)
  [`anova(`*`<stst_fit>`*`)`](https://gempp.cl/strongtrue/reference/stst_fit-inference.md)
  [`simulate(`*`<stst_fit>`*`)`](https://gempp.cl/strongtrue/reference/stst_fit-inference.md)
  :

  Inference for `stst_fit` objects

- [`predict(`*`<stst_fit>`*`)`](https://gempp.cl/strongtrue/reference/predict.stst_fit.md)
  : Predict the true score of new examinees

## Measurement error and true scores

Conditional standard errors of measurement on raw and scale scores,
reliability, posterior true scores and changes in test length.

- [`csem()`](https://gempp.cl/strongtrue/reference/csem.md) :
  Conditional standard error of measurement
- [`plot(`*`<stst_csem>`*`)`](https://gempp.cl/strongtrue/reference/plot.stst_csem.md)
  : Plot conditional standard errors of measurement
- [`reliability()`](https://gempp.cl/strongtrue/reference/reliability.md)
  : Reliability and standard error of measurement implied by the model
- [`true_score()`](https://gempp.cl/strongtrue/reference/true_score.md)
  : Posterior of the true score given the observed score
- [`lengthen()`](https://gempp.cl/strongtrue/reference/lengthen.md) :
  Predicted distribution for a test of a different length

## Classification

Classification consistency and accuracy by the Hanson and Brennan and
the Livingston and Lewis procedures.

- [`classify()`](https://gempp.cl/strongtrue/reference/classify.md)
  [`classify_ll()`](https://gempp.cl/strongtrue/reference/classify.md)
  [`print(`*`<stst_class>`*`)`](https://gempp.cl/strongtrue/reference/classify.md)
  [`summary(`*`<stst_class>`*`)`](https://gempp.cl/strongtrue/reference/classify.md)
  [`print(`*`<summary.stst_class>`*`)`](https://gempp.cl/strongtrue/reference/classify.md)
  : Classification consistency and accuracy

## Bootstrap

Parametric and nonparametric bootstrap of any quantity derived from a
fitted model.

- [`stst_boot()`](https://gempp.cl/strongtrue/reference/stst_boot.md)
  [`print(`*`<stst_boot>`*`)`](https://gempp.cl/strongtrue/reference/stst_boot.md)
  [`confint(`*`<stst_boot>`*`)`](https://gempp.cl/strongtrue/reference/stst_boot.md)
  [`vcov(`*`<stst_boot>`*`)`](https://gempp.cl/strongtrue/reference/stst_boot.md)
  [`plot(`*`<stst_boot>`*`)`](https://gempp.cl/strongtrue/reference/stst_boot.md)
  : Bootstrap for strong true score fits

## Distributions

Four-parameter beta, beta binomial and beta compound binomial
distributions.

- [`dbeta4()`](https://gempp.cl/strongtrue/reference/beta4.md)
  [`pbeta4()`](https://gempp.cl/strongtrue/reference/beta4.md)
  [`qbeta4()`](https://gempp.cl/strongtrue/reference/beta4.md)
  [`rbeta4()`](https://gempp.cl/strongtrue/reference/beta4.md) :
  Four-parameter beta distribution
- [`dbetacbinom()`](https://gempp.cl/strongtrue/reference/dbetacbinom.md)
  : Observed-score distribution under a beta true-score model
- [`dcbinom2()`](https://gempp.cl/strongtrue/reference/dcbinom2.md) :
  Lord's two-term approximation to the compound binomial

## Datasets

EPQ-R score distributions and scale-score conversion tables of Gempp and
Chesta (2007).

- [`epqr`](https://gempp.cl/strongtrue/reference/epqr.md) : EPQ-R
  frequency distributions (Chilean sample)
- [`epqr_scale`](https://gempp.cl/strongtrue/reference/epqr_scale.md) :
  Raw-to-scale conversion tables for the EPQ-R scales

## Package

- [`strongtrue`](https://gempp.cl/strongtrue/reference/strongtrue-package.md)
  [`strongtrue-package`](https://gempp.cl/strongtrue/reference/strongtrue-package.md)
  : strongtrue: Strong True Score Models for Test Scores
