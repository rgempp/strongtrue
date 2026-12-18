# Changelog

## strongtrue 0.1.0

First release (intended for CRAN). Summary of the features (details of
the development phases below):

- Distributions: four-parameter beta
  ([`dbeta4()`](https://gempp.cl/strongtrue/reference/beta4.md),
  [`pbeta4()`](https://gempp.cl/strongtrue/reference/beta4.md),
  [`qbeta4()`](https://gempp.cl/strongtrue/reference/beta4.md),
  [`rbeta4()`](https://gempp.cl/strongtrue/reference/beta4.md)), beta
  binomial and beta compound binomial with Lord’s two-term approximation
  ([`dbetacbinom()`](https://gempp.cl/strongtrue/reference/dbetacbinom.md),
  [`dcbinom2()`](https://gempp.cl/strongtrue/reference/dcbinom2.md)),
  Lord’s `k`
  ([`lord_k()`](https://gempp.cl/strongtrue/reference/lord_k.md)).
- Fitting:
  [`stst_fit()`](https://gempp.cl/strongtrue/reference/stst_fit.md) for
  the 2PB, 4PB and 4PCB models by the method of moments (Hanson, 1991)
  or maximum likelihood, from item matrices, total scores or frequency
  tables; `print`, `summary`, `coef`, `fitted`, `residuals`, `nobs`,
  `plot`, `vcov`, `confint`, `logLik`, `anova` and `simulate` methods.
- `csem(se = "boot")`: bootstrap standard errors and percentile
  intervals for raw and scale-score CSEMs (parametric or nonparametric).
- [`csem()`](https://gempp.cl/strongtrue/reference/csem.md) returns an
  object of class `"stst_csem"` with a
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) method: the
  CSEM against the true or observed score, in the raw or scale metric,
  with the bootstrap percentile band when `se = "boot"` was used.
- Functionals of a fitted model:
  [`csem()`](https://gempp.cl/strongtrue/reference/csem.md),
  [`reliability()`](https://gempp.cl/strongtrue/reference/reliability.md),
  [`true_score()`](https://gempp.cl/strongtrue/reference/true_score.md)
  and [`predict()`](https://rdrr.io/r/stats/predict.html),
  [`lengthen()`](https://gempp.cl/strongtrue/reference/lengthen.md), and
  the bootstrap
  [`stst_boot()`](https://gempp.cl/strongtrue/reference/stst_boot.md).
- Classification consistency and accuracy:
  [`classify()`](https://gempp.cl/strongtrue/reference/classify.md)
  (Hanson and Brennan,
  1990. and
        [`classify_ll()`](https://gempp.cl/strongtrue/reference/classify.md)
        (Livingston and Lewis, 1995), with multiple cuts and conditional
        indices.
- Datasets `epqr` and `epqr_scale` (EPQ-R, Gempp and Chesta, 2007).
- Diagnostics and inference added after an external methodological
  review:
  - [`lord_check()`](https://gempp.cl/strongtrue/reference/lord_check.md)
    measures the negative probabilities of Lord’s two-term approximation
    (marginal and expected conditional mass, effect of truncation on the
    conditional SD);
    [`stst_fit()`](https://gempp.cl/strongtrue/reference/stst_fit.md)
    adds a note when the expected negative mass per examinee exceeds
    .001.
  - [`profile_k()`](https://gempp.cl/strongtrue/reference/profile_k.md)
    (with a [`plot()`](https://rdrr.io/r/graphics/plot.default.html)
    method) profiles the likelihood of the 4PCB model over fixed values
    of Lord’s `k` and shows the reliability implied by each;
    documentation now describes `k` as weakly identified.
  - `anova(..., boot = B)` adds a parametric bootstrap p-value for
    nested ML fits and notes when the restriction puts `l`, `u` or `k`
    on the boundary of the parameter space (Self and Liang, 1987).
  - `stst_boot(type = "persons")` (also in `csem(boot_type =)` and
    `confint(type =)`) resamples persons of an item matrix and
    recomputes KR-20 and `k` in each replicate.
  - [`true_score()`](https://gempp.cl/strongtrue/reference/true_score.md)
    adds `raw_rmse`, the root mean squared error of the observed score
    as an estimate of the true score; its documentation and that of
    [`csem()`](https://gempp.cl/strongtrue/reference/csem.md)
    distinguish the CSEM, the posterior SD and the RMSE.
  - [`plot()`](https://rdrr.io/r/graphics/plot.default.html) method for
    [`stst_boot()`](https://gempp.cl/strongtrue/reference/stst_boot.md)
    results (histograms with the estimate and the percentile interval).
  - Data: the EPQ-R L scale is now labelled `"Lie"` (was `"Veracity"`)
    in `epqr` and `epqr_scale`; the standardisation sample is cited
    (Kaplan & Liberman, 1992).
  - Vignettes: the main vignette is now titled “Strong true score theory
    with strongtrue”; new sections on the estimands of measurement error
    and true-score uncertainty, the profile of `k`, boundary
    likelihood-ratio tests, bootstrap schemes, sensitivity to the
    reliability coefficient, and a guide to choosing a model and a
    method.
- Three vignettes: an introduction to the models and the package; an
  educational test (the classic ACT Mathematics data of Kolen and
  Brennan, from the package ‘equate’, now in Suggests), with
  classification accuracy and consistency; and a personality test
  (replication of the EPQ-R analysis of Gempp and Chesta, 2007, with
  bootstrap CSEM intervals and classification indices).

### Development history

- Phase F5: classification consistency and accuracy.

  - [`classify()`](https://gempp.cl/strongtrue/reference/classify.md):
    Hanson and Brennan (1990) indices of a fitted model for any number
    of categories defined by cut scores of the observed score
    (`X >= cut`, raw or proportion metric): joint true category x
    observed category table (accuracy, false positive and negative
    rates), joint table of two parallel administrations (consistency,
    chance consistency, kappa), indices at each cut, and tables relative
    to the actual observed category proportions. True categories use
    `tau >= true cut` with `true_cuts = cut / n` by default, as
    BB-CLASS. `conditional = TRUE` adds accuracy and consistency by
    observed score (posterior of the true score) and by true score.
    Integrals use Gauss-Jacobi rules for the beta (no grid), accurate
    for `alpha < 1` or `beta < 1`; any function of the result can be
    bootstrapped with `stst_boot(statistic = )`.
  - [`classify_ll()`](https://gempp.cl/strongtrue/reference/classify.md)
    (and `classify(method = "LL")`): Livingston and Lewis
    1995. procedure: effective test length, rescaling to
          `0, ..., n_eff`, four-parameter beta binomial fitted to the
          rescaled moments, linear interpolation of non-integer cuts.
  - [`print()`](https://rdrr.io/r/base/print.html) and
    [`summary()`](https://rdrr.io/r/base/summary.html) methods for
    `"stst_class"`.
  - Tests: identities and regression values in the package; the BB-CLASS
    manual examples (act288m, “LL data”; Brennan, 2004) in the external
    tests (reproduced to the printed 5 decimals).

- Phase F4: functionals of a fitted model.

  - [`csem()`](https://gempp.cl/strongtrue/reference/csem.md):
    conditional standard error of measurement, raw
    (`sqrt((n - 2k) tau (1 - tau))`) and for scale scores given a
    conversion table (`E[s(X) | tau]`, `sd[s(X) | tau]`,
    `P(|s - E| <= 1)`), conditional on the true score or, by posterior
    averaging, on the observed score. Reproduces the conditional s.e.m.
    files of Gempp and Chesta (2007) to 5e-6.
  - [`reliability()`](https://gempp.cl/strongtrue/reference/reliability.md):
    model-implied reliability and SEM for raw and scale scores. The
    expectation over the true-score distribution uses a Gauss-Jacobi
    rule for the beta itself (exact for the polynomial integrand),
    accurate also when `alpha < 1` or `beta < 1`. For Psychoticism (men)
    of Gempp and Chesta (2007) (`alpha = 0.43`) the exact scale SEM is
    3.224686, 2.3e-4 above the 2007 value (consistent with the
    quadrature error it reports); a midpoint rule with 20000 points is
    6e-3 too high.
  - [`true_score()`](https://gempp.cl/strongtrue/reference/true_score.md)
    and [`predict()`](https://rdrr.io/r/stats/predict.html): empirical
    Bayes posterior of the true score given the observed score (mean,
    SD, equal-tailed credible interval) on the proportion, raw and scale
    metrics.
  - [`lengthen()`](https://gempp.cl/strongtrue/reference/lengthen.md):
    predicted score distribution and reliability for a test of another
    length, with `k` proportional to the number of items.
  - [`stst_boot()`](https://gempp.cl/strongtrue/reference/stst_boot.md):
    parametric and nonparametric bootstrap of any function of the fit
    (failed refits are counted and dropped);
    [`confint()`](https://rdrr.io/r/stats/confint.html) gains
    `method = "boot"` (the default for moment fits instead of an error).
  - New dataset `epqr_scale`: conversion tables of the EPQ-R scales.

- Phase F3: `stst_fit(method = "ml")` maximises the multinomial
  log-likelihood of the observed score frequencies under the exact
  marginal distribution
  ([`dbetacbinom()`](https://gempp.cl/strongtrue/reference/dbetacbinom.md)),
  with the parameterisation `log(alpha)`, `log(beta)` and an
  unconstrained map to `0 <= l < u <= 1`, started at the moment
  solution. Lord’s `k` is fixed from the reliability as in the moment
  fit, or estimated with `k = "estimate"` (bounded by `control$k_max`;
  weakly identified). Fixed `bounds` are supported; limits that end on
  the boundary (`l = 0`, `u = 1`) are reported and the model is refitted
  with the value fixed. The result reports the optimiser, convergence
  code and iterations.

- New methods for `stst_fit` objects:
  [`vcov()`](https://rdrr.io/r/stats/vcov.html) (numerical Hessian and
  delta method; `NULL` with a message for moment fits),
  [`confint()`](https://rdrr.io/r/stats/confint.html) (Wald),
  [`logLik()`](https://rdrr.io/r/stats/logLik.html) (both methods; so
  [`AIC()`](https://rdrr.io/r/stats/AIC.html) and
  [`BIC()`](https://rdrr.io/r/stats/AIC.html) work),
  [`anova()`](https://rdrr.io/r/stats/anova.html) (LR tests for nested
  ML fits, information-criteria table otherwise) and
  [`simulate()`](https://rdrr.io/r/stats/simulate.html) (multinomial
  frequency tables or total scores, `seed` as in
  [`stats::simulate()`](https://rdrr.io/r/stats/simulate.html)).
  [`print()`](https://rdrr.io/r/base/print.html) and
  [`summary()`](https://rdrr.io/r/base/summary.html) show the ML results
  and standard errors.

- [`dbetacbinom()`](https://gempp.cl/strongtrue/reference/dbetacbinom.md)
  exact method is faster (vectorised log-gamma terms, single term when
  `l = 0` or `u = 1`); results unchanged to rounding.

- The ACT Math and act288m data (Kolen and Brennan; BB-CLASS) and the
  reference runs derived from them were removed from the package tests
  because their redistribution terms are unclear; the corresponding
  tests live outside the package and run only when
  `STRONGTRUE_EXTERNAL_FIXTURES` is set.

- Phase F2:
  [`stst_fit()`](https://gempp.cl/strongtrue/reference/stst_fit.md) fits
  the 2PB, 4PB and 4PCB models by the method of moments (Hanson, 1991),
  with the 4 -\> 3 -\> 2 moment cascade, optional fixed `bounds`, Lord’s
  k from the reliability
  ([`lord_k()`](https://gempp.cl/strongtrue/reference/lord_k.md)),
  fitted distribution, chi-square goodness of fit and the model-implied
  reliability. Methods: `print`, `summary`, `coef`, `fitted`,
  `residuals`, `nobs` and `plot`.

- Input as an item matrix (KR-20 and KR-21 computed), total scores or a
  frequency table.

- [`dbetacbinom()`](https://gempp.cl/strongtrue/reference/dbetacbinom.md)
  now computes the marginal probabilities exactly (finite sum of Lord,
  1964; Hanson, 1991, correction for k != 0) and keeps quadrature as
  `method = "quadrature"`.

- New dataset `epqr` (eight EPQ-R score distributions, Gempp, 2007).

- Tests reproduce the Gempp and Chesta (2007) New Form results and
  Equating Recipes reference runs.

- Package skeleton: four-parameter beta and Lord two-term compound
  binomial distributions.
