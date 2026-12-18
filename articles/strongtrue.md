# Strong true score theory with strongtrue

## Overview

Strong true score models are versatile psychometric models that often go
unnoticed outside educational measurement. Even there, they are best
known as a technical step in test equating, where they are used to
smooth score distributions (Kolen & Brennan, 2004), and they tend to be
overlooked because work on number-correct scores is now dominated by
item response theory (IRT). Yet they occupy a useful middle ground.
Strong true score models solve elegantly problems that classical test
theory (CTT) cannot solve directly, or can only approximate, such as the
distribution of true scores, a standard error of measurement for each
score level, or the probability of classifying a person correctly. And
they do so with fewer assumptions, and even with less data, than IRT: no
item parameters, no item-level data, and no latent-trait model for each
item. Often the frequency distribution of the total scores and a
reliability coefficient are enough.

The models are meant for scores that are sums of *dichotomous* items:
items scored right or wrong, true or false, yes or no, present or
absent, so that the total score counts the keyed responses out of a
fixed number of items.

The models were introduced by Keats and Lord (1962) and given their
general form by Lord (1965). The general principle is simple. A strong
true score model makes two assumptions:

1.  The true proportion-correct score \tau of the people in the
    population follows a parametric distribution. \tau is the proportion
    of items a person would answer correctly (or endorse) on average
    over many hypothetical replications of the test.
2.  Given \tau, the observed number-correct score X follows a parametric
    distribution as well.

In the simplest and best-known form, \tau follows a beta distribution
and, given \tau, X is binomial with n trials and probability \tau. That
is why these models are also known as *beta binomial models*.

### A didactic example

Consider a 20-item test and a person whose true score is \tau = .70:
over many replications of the test, this person would answer 70% of the
items correctly, that is, 14 items on average. On any single occasion,
however, the score fluctuates around 14. If each item is a trial with
probability .70 of success, the score is binomial, and the probabilities
of the possible scores are:

``` r

round(dbinom(10:18, size = 20, prob = 0.70), 3)
#> [1] 0.031 0.065 0.114 0.164 0.192 0.179 0.130 0.072 0.028
sqrt(20 * 0.70 * 0.30)   # standard deviation of X given tau = .70
#> [1] 2.04939
```

The person will score between 12 and 16 about 78% of the time, and the
standard deviation of those fluctuations, 2.05 points, is the standard
error of measurement *for this person*. A person with \tau = .95 would
have a standard deviation of only \sqrt{20 \times .95 \times .05} =
0.97: errors are smaller near the ends of the scale. Now let \tau vary
across people according to a beta distribution. The distribution of
observed scores in the population is the binomial distribution averaged
over the beta distribution of \tau, the beta binomial distribution.
Working backwards, the observed score distribution, which we can see,
tells us about the true-score distribution, which we cannot see, and
about the size of the errors at each score level.

### Why “strong”?

CTT is a *weak* true score theory: it defines the true score as an
expected value and assumes only that errors have mean zero and are
uncorrelated with true scores. These assumptions hold almost by
definition and can hardly be rejected, but they also say little: CTT
gives one reliability coefficient and one standard error of measurement
for everybody. A *strong* true score theory adds distributional
assumptions about the true scores and the errors (Lord, 1965; Lord &
Novick, 1968). Stronger assumptions can be wrong, so the model can be
tested against the data, and in return they deliver much more: the whole
observed-score distribution, conditional errors, true-score estimates
for each observed score, and classification indices.

## The models

For an n-item test, X is the number-correct score and \tau \in \[0, 1\]
the true proportion correct.

- **2PB** (two-parameter beta binomial; Keats & Lord, 1962): \tau \sim
  \mathrm{Beta}(\alpha, \beta) on \[0, 1\] and X \mid \tau \sim
  \mathrm{Bin}(n, \tau).
- **4PB** (four-parameter beta binomial): the true score follows a beta
  distribution on \[l, u\], 0 \le l \< u \le 1, with the binomial error
  model. The lower limit is useful, for instance, when guessing makes
  very low true scores impossible.
- **4PCB** (four-parameter beta compound binomial): as 4PB, but X \mid
  \tau follows Lord’s (1965) two-term approximation to the compound
  binomial distribution, which allows for items of unequal difficulty
  through Lord’s k.

### Lord’s k

The binomial model treats the n items as n identical trials, all with
the same probability \tau of success. Real items differ in difficulty: a
person with \tau = .70 may have a probability of .95 on an easy item and
.40 on a hard one. A sum of Bernoulli trials with unequal probabilities
varies *less* than a binomial with the same mean, so the binomial model
overstates the measurement error. Lord’s (1965) two-term approximation
corrects for this with a single parameter k \ge 0. The conditional error
variance becomes

\operatorname{Var}(X \mid \tau) = (n - 2k)\\\tau(1 - \tau),

so k shrinks the binomial error variance by the factor (n - 2k)/n at
every true score, and k = 0 gives back the binomial model. The value of
k is usually not estimated from the score distribution, because the
distribution carries very little information about it (see *Lord’s k is
weakly identified* below). Instead, k is obtained from a reliability
coefficient \rho, by equating the average error variance of the model to
(1 - \rho)\sigma^2. With \mu and \sigma^2 the mean and variance of X,

k = \frac{n\left\[(n - 1)\rho\sigma^2 - n\sigma^2 + \mu(n -
\mu)\right\]}{2\left\[\mu(n - \mu) - \rho\sigma^2\right\]}.

If \rho equals KR-21, which is itself derived from the binomial model,
the numerator is zero and k = 0. KR-20 is at least as large as KR-21,
and the difference grows with the spread of item difficulties, so using
KR-20 gives k \> 0. A negative value is truncated to zero, which reduces
4PCB to 4PB.
[`lord_k()`](https://gempp.cl/strongtrue/reference/lord_k.md) computes k
directly; for the EPQ-R Extraversion scale used below:

``` r

lord_k(mean = 14.118, variance = 3.987^2, n_items = 23, reliability = 0.72)
#> [1] 1.168612
```

## Input formats

[`stst_fit()`](https://gempp.cl/strongtrue/reference/stst_fit.md)
accepts an item-response matrix (0/1 scores; KR-20 and KR-21 are
computed), a vector of total scores, a frequency table, or a data frame
with the scores and their frequencies. With anything other than an item
matrix, the reliability needed for Lord’s k must be supplied.

A frequency distribution is often all that is available. The classic
example is the ACT Mathematics distribution of Kolen and Brennan (2004,
Table 2.5), distributed with the package ‘equate’ and analysed in full
in the vignette *An educational test: ACT Mathematics*:

``` r

act <- equate::ACTmath
x <- data.frame(score = act$scale, freq = act$xcount)
head(x, 4)
#>   score freq
#> 1     0    0
#> 2     1    1
#> 3     2    1
#> 4     3    3
```

The `epqr` data set of this package contains the frequency distributions
of four scales of the Chilean EPQ-R, by sex (Gempp & Chesta, 2007). The
rest of this vignette uses the Extraversion scale of men.

``` r

attr(epqr, "cases")[1:2, ]
#>          scale sex n_items   N reliability
#> 1 Extraversion   M      23 796        0.72
#> 2 Extraversion   F      23 868        0.74
ext <- epqr[epqr$scale == "Extraversion" & epqr$sex == "M", c("score", "freq")]
head(ext, 4)
#>   score freq
#> 1     0    0
#> 2     1    0
#> 3     2    0
#> 4     3    1
```

## Fitting by moments

The moments of a distribution summarise its shape: the first is the
mean, the second is related to the variance (spread), the third to the
skewness (asymmetry), and the fourth to the kurtosis (weight of the
tails). The method of moments chooses the parameter values whose
model-implied moments equal the observed ones. For strong true score
models the observed-score moments are first converted into true-score
moments, which have simple expressions in terms of \alpha, \beta, l, and
u (Hanson, 1991; Lord, 1965). A four-parameter beta needs four moments.
When the four-moment solution falls outside the admissible region (for
instance, l \< 0 or u \> 1), the procedure fixes the offending limit and
fits three moments, and if needed two (Hanson, 1991).

- **Pros:** closed-form and fast; always returns a solution thanks to
  the fallback rules; it is the method of the CASMA programs (BB-CLASS,
  Equating Recipes), so results can be compared with them exactly.
- **Cons:** the third and fourth sample moments are noisy, so the
  estimates are less efficient than ML in principle; there are no
  analytic standard errors or likelihood-based tests (the bootstrap
  fills this gap); and the fallback can make the result change
  discontinuously with small changes in the data.

For the 4PCB model the reliability is needed.

``` r

fit <- stst_fit(ext, n_items = 23, model = "4PCB", reliability = 0.72)
fit
#> Strong true score model: 4PCB (method of moments)
#> Call: stst_fit(x = ext, n_items = 23, model = "4PCB", reliability = 0.72)
#> N = 796, items = 23, moments fitted = 4 (4 moments)
#> 
#> Parameters:
#>  alpha   beta      l      u      k 
#> 1.7740 1.2150 0.2589 0.8570 1.1690 
#> 
#> Implied reliability: 0.72
#> Chi-square: Pearson = 28.44 (df = 19), LR = 29.7 (df = 19)
coef(fit)
#>     alpha      beta         l         u         k 
#> 1.7739904 1.2151876 0.2588756 0.8569746 1.1689744
```

[`summary()`](https://rdrr.io/r/base/summary.html),
[`fitted()`](https://rdrr.io/r/stats/fitted.values.html),
[`residuals()`](https://rdrr.io/r/stats/residuals.html) and
[`nobs()`](https://rdrr.io/r/stats/nobs.html) are available, and
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) shows the
observed and fitted distributions and the fitted true-score density.

``` r

plot(fit)
```

![Two panels: bars of observed frequencies closely followed by a fitted
line, and a unimodal beta density between two dotted vertical
limits.](strongtrue_files/figure-html/plot-fit-1.png)

Figure 1. Left: observed (grey bars) and fitted (line) frequencies of
the Extraversion scores of men. Right: fitted four-parameter beta
density of the true proportion-correct score, with its lower and upper
limits (dotted lines).

## Fitting by maximum likelihood

With `method = "ml"` the parameters are chosen to make the observed
score frequencies as probable as possible: the multinomial
log-likelihood of the frequencies is maximised under the exact marginal
distribution
([`dbetacbinom()`](https://gempp.cl/strongtrue/reference/dbetacbinom.md)),
starting from the moment solution. Lord’s k is kept fixed at its value
from the reliability.

- **Pros:** uses the whole score distribution rather than four summaries
  of it, and is asymptotically efficient; gives standard errors
  ([`vcov()`](https://rdrr.io/r/stats/vcov.html)), confidence intervals
  ([`confint()`](https://rdrr.io/r/stats/confint.html)), the
  log-likelihood ([`logLik()`](https://rdrr.io/r/stats/logLik.html)),
  and hence [`AIC()`](https://rdrr.io/r/stats/AIC.html),
  [`BIC()`](https://rdrr.io/r/stats/AIC.html) and likelihood-ratio tests
  between nested models
  ([`anova()`](https://rdrr.io/r/stats/anova.html)).
- **Cons:** iterative and slower; estimates of l and u can end on the
  boundary of the parameter space, where the usual asymptotic theory
  does not hold; with short tests the shape parameters are weakly
  identified, so Wald intervals can be too narrow in samples of a few
  hundred (`confint(fit, log_shapes = TRUE)` helps); and k is weakly
  identified, so it is fixed from a reliability coefficient rather than
  estimated.

In practice both methods usually give very similar fitted distributions
and derived quantities.

``` r

f2 <- stst_fit(ext, n_items = 23, model = "2PB", method = "ml")
f4 <- stst_fit(ext, n_items = 23, model = "4PB", method = "ml")
summary(f4)
#> Strong true score model: 4PB
#> Call: stst_fit(x = ext, n_items = 23, model = "4PB", method = "ml")
#> N = 796, items = 23
#> Maximum likelihood (L-BFGS-B): converged after 20 iterations
#> logLik = -2205 (df = 4), AIC = 4418, BIC = 4437
#> 
#> Parameters:
#> (std.error is NA for parameters held fixed or if the Hessian is not positive definite)
#>       estimate std.error      z   Pr(>|z|)
#> alpha    1.860   0.70740  2.629  8.571e-03
#> beta     1.277   0.44400  2.876  4.025e-03
#> l        0.261   0.05973  4.369  1.248e-05
#> u        0.856   0.03256 26.290 2.765e-152
#> k        0.000        NA     NA         NA
#> 
#> Moments (true mean and sd on the raw-score scale):
#>          raw  fitted    true
#> mean 14.1200 14.1200 14.1200
#> sd    3.9870  3.9880  3.3060
#> skew -0.2855 -0.2808 -0.2993
#> kurt  2.4160  2.4480  2.1350
#> 
#> Reliability:
#> model-implied 
#>        0.6871 
#> (Lord's k: none (binomial errors))
#> 
#> Goodness of fit:
#>         chisq df       p
#> Pearson 28.11 19 0.08138
#> LR      29.88 19 0.05330
confint(f4)
#>           2.5 %    97.5 %
#> alpha 0.4730604 3.2459734
#> beta  0.4068378 2.1474058
#> l     0.1439004 0.3780504
#> u     0.7921607 0.9198099
```

### Lord’s k is weakly identified

Could k be estimated by ML together with the beta parameters? In
principle the score distribution depends on k, so the model is not
structurally unidentified. In practice, however, a larger k (less error)
and a wider true-score distribution produce almost the same score
distribution as a smaller k and a narrower one. The likelihood is then
nearly flat in k: k is *weakly identified*. In a simulation based on the
EPQ-R scales (21 to 32 items, samples of 200 and 800), 77% of the ML
estimates of k ended on a boundary of the parameter space, so
[`stst_fit()`](https://gempp.cl/strongtrue/reference/stst_fit.md) keeps
k fixed by default (`k = "estimate"` is available but not recommended).

[`profile_k()`](https://gempp.cl/strongtrue/reference/profile_k.md)
makes the problem visible. It refits the 4PCB model by ML at a grid of
fixed values of k and records the log-likelihood and the reliability
implied by each fit (Figure 2).

``` r

fml <- stst_fit(ext, n_items = 23, model = "4PCB", reliability = 0.72,
                method = "ml")
pk <- profile_k(fml)
plot(pk)
```

![Left panel: a deviance curve that declines slowly from about 3.9 at k
= 0 to 0 at k = 4.7, almost entirely below the 3.84 line. Right panel:
implied reliability rising steadily from about .69 to .82 as k
increases.](strongtrue_files/figure-html/profile-k-1.png)

Figure 2. Profile of Lord’s k for the Extraversion scale of men. Left:
deviance relative to the best value on the grid; the horizontal line is
the 95% chi-square cut-off (3.84). Right: reliability implied by each
fit. The dashed line marks the k obtained from the reliability of .72.

Every value of k between 0 and about 4.7 fits the frequencies about
equally well (the deviance stays near or below 3.84), yet the implied
reliability goes from about .69 to .82. The likelihood is highest at the
edge of the grid, so an ML estimate of k would drift toward implausibly
high reliabilities. The score distribution alone cannot tell these
situations apart; the reliability coefficient supplies the missing
information. This is why the choice of reliability coefficient matters
(see *Sensitivity to the reliability coefficient* below).

### Negative probabilities in Lord’s approximation

Lord’s two-term approximation is not a proper probability distribution:
for some true scores, especially near 0 or 1 and with large k/n, a few
conditional probabilities P(X = x \mid \tau) can be slightly negative.
[`stst_fit()`](https://gempp.cl/strongtrue/reference/stst_fit.md) checks
this and adds a note when the expected negative mass per examinee
exceeds .001;
[`lord_check()`](https://gempp.cl/strongtrue/reference/lord_check.md)
gives the details.

``` r

lord_check(fit)
#> Negative probabilities of Lord's two-term approximation
#> k = 1.169, k/n = 0.051
#> Marginal: smallest probability 5.16e-06; negative mass 0
#> Conditional: expected negative mass per examinee -1.28e-06 (worst tau: -7.48e-06)
#> Effect of truncation on the conditional SD: 0.00% on average, at most 0.00018 raw points
```

For the EPQ-R scales and the other examples in the package (k/n \le .10)
the negative mass is below .001 and replacing the negative probabilities
by zero changes the conditional standard deviation by less than 1%. The
documentation of
[`lord_check()`](https://gempp.cl/strongtrue/reference/lord_check.md)
describes how each function handles them.

## Model comparison

[`anova()`](https://rdrr.io/r/stats/anova.html) performs
likelihood-ratio tests for nested ML fits (2PB within 4PB) and otherwise
tabulates information criteria. The 2PB is the 4PB with l = 0 and u = 1,
which are values on the *boundary* of the parameter space. The usual
chi-square reference distribution of the likelihood-ratio statistic then
does not hold (Self & Liang, 1987). When a single parameter is on the
boundary, the correct null distribution is a mixture of chi-squares and
the chi-square p value is conservative. With two limits on the boundary
and shape parameters that adapt to them, the error can go either way.
[`anova()`](https://rdrr.io/r/stats/anova.html) notes this in its
heading. With `boot = B` it adds a parametric bootstrap p value: it
simulates B samples from the restricted fit, refits both models to each,
and compares the observed statistic with the simulated ones. The example
uses B = 49 to keep the vignette fast; use several hundred in practice.

``` r

anova(f2, f4, boot = 49, seed = 1)
#> Analysis of deviance / information criteria for strong true score models
#> 
#> Fitted to N = 796 examinees, 23 items. LR tests compare each model with the previous one when they are nested (ML fits).
#> 
#> Models 1 and 2: the restriction puts l = 0, u = 1 on the boundary of the parameter space; the chi-square p-value is only approximate; see the parametric bootstrap p-value.
#> 
#> Models 1 and 2: parametric bootstrap from the restricted model, 48 of 49 replicates successful.
#> 
#>    npar  logLik    AIC    BIC  Chisq Df Pr(>Chisq) Pr(boot)  
#> f2    2 -2209.1 4422.1 4431.5                                
#> f4    4 -2205.0 4418.0 4436.7 8.0783  2   0.017612  0.04082 *
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```

Here the bootstrap p value (about .04) is larger than the chi-square one
(.018). Both favour the 4PB, but less clearly than the chi-square test
suggests.

The overall goodness-of-fit test printed by
[`summary()`](https://rdrr.io/r/base/summary.html) compares observed and
fitted frequencies. It needs care too. Cells with small fitted
frequencies, common in the tails, are not pooled, so the chi-square
approximation can be poor there. The degrees of freedom subtract the
number of moments actually fitted, not k, which comes from the
reliability, nor a limit fixed on the boundary. And the reference
distribution is only approximate when parameters are on the boundary. It
is best read as a descriptive index of fit, together with the plot of
observed and fitted frequencies.

## True-score estimates

[`true_score()`](https://gempp.cl/strongtrue/reference/true_score.md)
(and [`predict()`](https://rdrr.io/r/stats/predict.html)) returns the
empirical Bayes posterior of the true score given each observed score:
mean, standard deviation and an equal-tailed credible interval, on the
proportion, raw and, optionally, scale metric. It also gives `raw_rmse`,
the root mean squared error of the observed score as an estimate of the
true score. Scale scores need a conversion table with columns `raw` and
`scale_score`, as in `epqr_scale`. How these columns differ from the
CSEM is explained in *Measurement error and true-score uncertainty*
below.

``` r

tab <- epqr_scale[epqr_scale$scale == "Extraversion" &
                  epqr_scale$sex == "M" & epqr_scale$form == "new", ]
round(true_score(fit, x = c(5, 12, 20), scale = tab), 3)
#>    x tau_mean tau_sd tau_lower tau_upper raw_mean raw_sd raw_lower raw_upper
#> 1  5    0.353  0.056     0.271     0.484    8.119  1.296     6.239    11.124
#> 2 12    0.541  0.087     0.372     0.709   12.445  1.999     8.557    16.305
#> 3 20    0.787  0.052     0.661     0.853   18.105  1.188    15.201    19.614
#>   raw_rmse scale_mean scale_sd scale_lower scale_upper
#> 1    3.378     41.726    2.242      38.474      46.925
#> 2    2.047     49.209    3.457      42.484      55.889
#> 3    2.236     59.005    2.057      53.977      61.624
```

## Conditional standard errors of measurement

A common misunderstanding is that conditional standard errors of
measurement (CSEM) can only be obtained with item response theory (IRT).
There are other ways. Classical test theory has its own procedures, such
as Mollenkopf’s (1949) method, Thorndike’s difference method, or methods
based on the analysis of variance of the item scores (Emons, 2023; Pfadt
et al., 2026), among others; Feldt et al. (1985) compared several of
them, and Lee and Harris (2025) review them. Generalizability theory
provides CSEMs as well (Brennan, 1998), which can be estimated in R with
the package [csemGT](https://gempp.cl/csemGT/).

In strong true score models, the CSEM follows directly from the error
model. Under the binomial model it is \sqrt{n\\\tau(1-\tau)}. Under
Lord’s two-term approximation it is \sqrt{(n - 2k)\\\tau(1-\tau)}. Only
a score distribution and a reliability coefficient are needed, also for
scale scores (Kolen et al., 1992). This has been one of the attractions
of beta binomial models.

Users of IRT are used to a U-shaped CSEM curve. The standard error of
the ability estimate is smallest in the middle of the distribution and
grows toward the extremes. That curve, however, refers to the metric of
the latent variable \theta. On the metric of the true score (the
expected number-correct score), the CSEM has the opposite shape: an
inverted U, largest in the middle and smallest at the extremes. The two
curves are consistent. The test characteristic curve links \theta to the
true score. It is steep in the middle and flat at the extremes. A large
error in \theta at the extremes therefore becomes a small error in the
true score. The inverted U does not depend on the method: IRT,
generalizability theory and beta binomial models all show it on the
true-score metric. Still, it often surprises people who meet CSEMs
outside IRT for the first time.

[`csem()`](https://gempp.cl/strongtrue/reference/csem.md) gives the CSEM
given the true score or, by posterior averaging, given the observed
score. It works on the raw scale or on a scale score defined by a
conversion table (Kolen et al., 1992). The first example uses ACT
Mathematics Form X with the 4PB model (see the vignette *An educational
test: ACT Mathematics*).

``` r

fx4 <- stst_fit(x, n_items = 40, model = "4PB")
cs <- csem(fx4, at = "observed")
cs[cs$x %in% c(0, 10, 20, 30, 40), ]
#>     x         prob csem_raw
#> 1   0 2.224631e-06 2.688294
#> 11 10 3.812790e-02 2.847369
#> 21 20 3.917107e-02 3.125392
#> 31 30 2.312014e-02 2.794080
#> 41 40 3.170046e-03 1.256543
```

The result has a
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) method. With
`se = "boot"`, [`csem()`](https://gempp.cl/strongtrue/reference/csem.md)
refits the model to bootstrap samples of the score distribution. It adds
standard errors and percentile intervals, which
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws as a band
(Figure 3).

``` r

cb <- csem(fx4, at = "observed", se = "boot", R = 100, seed = 1)
plot(cb)
```

![A curve of conditional standard errors that is nearly flat at about
2.7 to 3.1 up to a raw score of 25 and then falls to about 1.3 at 40,
with a narrow shaded band visible only at the highest
scores.](strongtrue_files/figure-html/csem-plot-1.png)

Figure 3. Raw-score CSEM given the observed score, ACT Mathematics Form
X, 4PB model, with 95% parametric bootstrap percentile intervals (shaded
band, 100 replicates).

The curve falls toward the top of the scale, as expected. It does not
fall at the bottom, because the fitted true-score distribution has a
lower limit of about .22, close to the chance level of these five-option
items: nobody’s true score is near 0, so a low observed score comes from
a true score near 9 points, where the error is still large. With N =
4{,}329 the bootstrap band is very narrow; it is only visible at the
highest scores, where few examinees are observed.

The same function gives scale-score CSEMs. For the EPQ-R Extraversion
scale, with the T-score conversion table `tab`:

``` r

cs_t <- csem(fit, scale = tab, at = "observed")
head(cs_t[, c("x", "csem_raw", "expected_scale", "csem_scale")], 4)
#>   x csem_raw expected_scale csem_scale
#> 1 0 2.083013       39.70508   3.603613
#> 2 1 2.095251       39.98968   3.624784
#> 3 2 2.108359       40.31221   3.647462
#> 4 3 2.122931       40.69536   3.672671
```

The plots use the Okabe-Ito colours, which remain distinguishable under
the common forms of colour-vision deficiency. Other colours can be given
with `col` (and `band_col` for the band), for instance for printing in
black and white:

``` r

plot(fit, col = c("grey60", "firebrick", "darkgreen"))  # observed, fitted, density
plot(cb, col = "black", band_col = "grey85")
```

## Measurement error and true-score uncertainty: distinguishing the estimands

Several quantities computed by the package look alike, since all are on
the raw-score metric and all are called “error” in everyday language.
They answer different questions, however, and are not interchangeable.
Let T = n\tau be the true number-correct score.

1.  **CSEM given the true score**, \sqrt{\operatorname{Var}(X \mid
    \tau)}: how much the observed scores of one person with true score
    \tau would vary over hypothetical repeated administrations. It is a
    property of the error model and depends only on \tau (and k).
    `csem(fit, at = "true")`.
2.  **Posterior-averaged CSEM**, \sqrt{E\[\operatorname{Var}(X \mid
    \tau) \mid X = x\]}: the CSEM of item 1, averaged over the true
    scores of the persons who obtained the observed score x. It still
    describes the variability of *observed* scores, but is indexed by x,
    which is what a score report shows. Unlike the common plug-in \tau =
    x/n, it is not zero at x = 0 and x = n.
    `csem(fit, at = "observed")`.
3.  **Posterior standard deviation of the true score**,
    \operatorname{SD}(T \mid X = x): the uncertainty about the true
    score of a person whose observed score is x, under the fitted model.
    It is the spread of the empirical Bayes posterior, whose mean E(T
    \mid X = x) is the regressed true-score estimate.
    [`true_score()`](https://gempp.cl/strongtrue/reference/true_score.md),
    column `raw_sd`.
4.  **Root mean squared error of the observed score**,
    \operatorname{RMSE}(x) = \sqrt{E\[(x - T)^2 \mid X = x\]}: how far,
    on average, the true scores of the persons who scored x are from x
    itself. It is the error made when the observed score is used as the
    estimate of the true score. Since E\[(x - T)^2 \mid x\] =
    \operatorname{Var}(T \mid x) + \[x - E(T \mid x)\]^2, it adds to
    item 3 the squared distance between x and the posterior mean.
    [`true_score()`](https://gempp.cl/strongtrue/reference/true_score.md),
    column `raw_rmse`.

The table compares them for the Extraversion scale; `plugin` is item 1
evaluated at \tau = x/n.

``` r

x_obs <- 0:23
est <- data.frame(
  x        = x_obs,
  plugin   = csem(fit, at = "true", tau = x_obs / 23)$csem_raw,
  observed = csem(fit, at = "observed")$csem_raw,
  post_sd  = true_score(fit)$raw_sd,
  rmse     = true_score(fit)$raw_rmse
)
round(est[est$x %in% c(0, 4, 8, 12, 16, 20, 23), ], 2)
#>     x plugin observed post_sd rmse
#> 1   0   0.00     2.08    0.68 6.98
#> 5   4   1.72     2.14    1.16 3.96
#> 9   8   2.16     2.21    1.72 2.32
#> 13 12   2.27     2.23    2.00 2.05
#> 17 16   2.09     2.08    1.85 1.87
#> 21 20   1.53     1.85    1.19 2.24
#> 24 23   0.00     1.74    0.72 4.19
```

``` r

okabe <- c("#000000", "#E69F00", "#0072B2", "#D55E00")
matplot(est$x, est[, -1], type = "l", lty = c(3, 1, 1, 2), lwd = 2,
        col = okabe, xlab = "Observed raw score", ylab = "Raw-score points",
        las = 1)
legend("top", c("CSEM at x/n (plug-in)", "CSEM averaged over posterior",
                "Posterior SD of true score", "RMSE of observed score"),
       col = okabe, lty = c(3, 1, 1, 2), lwd = 2, bty = "n", cex = 0.8)
```

![Four curves over raw scores 0 to 23. The plug-in CSEM is an inverted U
that drops to 0 at both ends. The posterior-averaged CSEM is almost
flat, between about 1.7 and 2.2. The posterior SD is lower, from about
0.7 at the ends to 2.0 in the middle. The RMSE is close to the posterior
SD in the middle but rises steeply to about 7 at score 0 and 4 at score
23.](strongtrue_files/figure-html/estimands-plot-1.png)

Figure 4. Four measures of error for the Extraversion scale of men (4PCB
model): CSEM given the true score evaluated at x/n (plug-in), CSEM
averaged over the posterior of the true score (csem at = observed),
posterior standard deviation of the true score, and root mean squared
error of the observed score as an estimate of the true score.

In the middle of the distribution the four quantities are similar,
around 2 raw-score points. They separate in the tails. The plug-in CSEM
falls to 0 at both ends, which would wrongly suggest that extreme scores
are free of error. The posterior-averaged CSEM stays near 1.7 to 2.1.
The posterior SD is smaller, because the population distribution adds
information: few men have a true score near the bottom of this scale.
The RMSE is much larger at the bottom, because a score of 0 is far from
the true scores of the persons who obtain it (their posterior mean is
about 7).

Which one to use depends on the question.

- To describe the *precision of the test* at different levels, as in a
  test manual or when comparing forms, use the CSEM given the true
  score, or its posterior average to index it by observed score.
- To build an *interval for a person’s true score*, use the posterior:
  its mean and SD, or the credible interval `raw_lower`–`raw_upper`.
  This interval is centred on the regressed estimate, not on x, and
  depends on the population in which the model was fitted.
- If the *observed score itself* is reported as the estimate of the true
  score, the RMSE gives the typical size of that error, including the
  bias due to regression toward the mean.

The posterior quantities assume that the fitted true-score distribution
is the right prior for the person; for someone from a different
population the CSEM is the safer description.

## Reliability and SEM

[`reliability()`](https://gempp.cl/strongtrue/reference/reliability.md)
returns the reliability and the standard error of measurement implied by
the model, for raw scores and, with a conversion table, for scale
scores. The expectation over the true-score distribution is computed
with a Gauss-Jacobi rule, a Gaussian quadrature built for integrals with
a beta weight. It stays accurate when a shape parameter is below 1 and
the density is unbounded at a limit, where equally spaced grids lose
accuracy. The differences from older programs are small in practice (for
the EPQ-R Psychoticism scale of men, where \alpha = 0.43, the program of
2007 gives a scale-score SEM 2.3 \times 10^{-4} below the exact value).

``` r

reliability(fit, scale = tab)
#> Raw scores:
#>   SEM = 2.11; reliability = 0.72 (model variance) / 0.72 (observed variance)
#> Scale scores:
#>   SEM = 3.651; reliability = 0.7198 (observed variance) / 0.7199 (model variance)
```

## Changing the test length

[`lengthen()`](https://gempp.cl/strongtrue/reference/lengthen.md)
predicts the score distribution and the reliability of a test with a
different number of items, with k proportional to the number of items.

``` r

lengthen(fit, n_new = 46)
#> Predicted test of 46 items (original: 23), Lord's k = 2.338
#> Observed scores: mean = 28.24, sd = 7.395
#> Reliability = 0.8372 (original 0.72; Spearman-Brown 0.8372), SEM = 2.984
```

## Bootstrap

[`stst_boot()`](https://gempp.cl/strongtrue/reference/stst_boot.md)
bootstraps any function of the fitted model; failed refits are counted
and dropped. The default statistic is
[`coef()`](https://rdrr.io/r/stats/coef.html). Moment fits have no
analytic standard errors, so `confint(fit, method = "boot")` is used for
them. Three resampling schemes are available.

- `type = "parametric"` (default) draws samples from the fitted score
  distribution.
- `type = "nonparametric"` resamples the observed scores.
- `type = "persons"` resamples persons (rows) of the item-response
  matrix. It needs a fit to item responses. Each replicate recomputes
  KR-20 (unless a reliability was supplied), hence Lord’s k.

In the first two schemes the reliability is held fixed, and k is
recomputed from it and from the mean and variance of each replicate.
That is appropriate when the reliability comes from another source, for
instance a test manual, as with the EPQ-R frequencies used here. When
the reliability is estimated from the same data, the persons bootstrap
is the one that carries its sampling error into the results.

``` r

b <- stst_boot(fit, R = 200, seed = 1)
b
#> Bootstrap (parametric): 200 replicates requested, 200 successful, 0 failed
#>       estimate       bias std.error
#> alpha   1.7740  0.0493600   0.76610
#> beta    1.2150  0.0120900   0.43800
#> l       0.2589 -0.0009012   0.06159
#> u       0.8570 -0.0014500   0.03056
#> k       1.1690  0.0103400   0.47580
confint(b)
#>           2.5 %    97.5 %
#> alpha 0.7595993 3.8858278
#> beta  0.5445484 2.2114502
#> l     0.1031709 0.3565011
#> u     0.7982517 0.9193849
#> k     0.1983960 2.1491010
```

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) shows the
bootstrap distribution of each statistic that varies across replicates,
with the estimate (solid line) and the 95% percentile interval (dashed
lines; Figure 5). Lord’s k also varies: the reliability is held fixed,
but k is recomputed from it and from the mean and variance of each
replicate (see the comparison of bootstrap schemes below).

``` r

plot(b)
```

![Histograms of the bootstrap replicates of the model parameters, each
with a solid vertical line at the estimate and two dashed lines at the
limits of the percentile
interval.](strongtrue_files/figure-html/boot-plot-1.png)

Figure 5. Parametric bootstrap distributions (200 replicates) of the
parameters of the 4PCB model for the Extraversion scale of men. Solid
lines: estimates; dashed lines: 95% percentile intervals.

The next example uses simulated responses of 500 persons to 20 items of
varied difficulty. The statistic collects the reliability implied by the
fit (here equal to KR-20), k and the SEM.

``` r

set.seed(2)
theta <- rnorm(500)
diff <- seq(-1.5, 1.5, length.out = 20)
p <- plogis(outer(theta, diff, "-"))
resp <- matrix(rbinom(length(p), 1, p), nrow = 500)
fi <- stst_fit(resp, model = "4PCB")
stat <- function(f) c(rho = f$reliability$implied, coef(f)["k"],
                      SEM = reliability(f)$raw$sem)
bp <- stst_boot(fi, R = 100, type = "persons", statistic = stat, seed = 1)
bm <- stst_boot(fi, R = 100, type = "parametric", statistic = stat, seed = 1)
round(rbind(persons    = apply(bp$replicates, 2, sd),
            parametric = apply(bm$replicates, 2, sd)), 4)
#>               rho      k    SEM
#> persons    0.0122 0.0704 0.0115
#> parametric 0.0000 0.5557 0.0540
```

The persons bootstrap lets KR-20 vary across replicates; the parametric
bootstrap keeps it at its sample value, so its standard deviation is
zero. Perhaps surprisingly, the parametric bootstrap gives the *larger*
standard errors for k and the SEM. In real samples, KR-20 and the score
variance rise and fall together, and k changes little. When the
reliability is held fixed while the variance changes from replicate to
replicate, k must absorb every change. The two schemes answer different
questions: how much the results would vary over new samples of persons,
or over new score distributions with the reliability taken as known.
With item responses at hand, the persons bootstrap describes the
sampling error of an analysis that estimates everything from the same
data.

### Sensitivity to the reliability coefficient

When the reliability comes from outside, it is good practice to check
how much the results depend on it. A simple way is to refit the model
over a range of plausible values, for instance the published coefficient
plus or minus its likely error, or KR-20 and an alternative coefficient.

``` r

rel <- c(0.66, 0.69, 0.72, 0.75, 0.78)
sens <- t(sapply(rel, function(r) {
  f <- stst_fit(ext, n_items = 23, model = "4PCB", reliability = r)
  cs <- csem(f, at = "observed")$csem_raw
  c(rho = r, k = unname(coef(f)["k"]),
    SEM = reliability(f)$raw$sem,
    `CSEM x=4` = cs[5], `CSEM x=14` = cs[15], `CSEM x=21` = cs[22])
}))
round(sens, 3)
#>       rho     k   SEM CSEM x=4 CSEM x=14 CSEM x=21
#> [1,] 0.66 0.000 2.231    2.287     2.295     1.946
#> [2,] 0.69 0.110 2.220    2.274     2.284     1.932
#> [3,] 0.72 1.169 2.110    2.139     2.180     1.802
#> [4,] 0.75 2.237 1.993    1.996     2.068     1.666
#> [5,] 0.78 3.314 1.870    1.844     1.946     1.526
```

For the Extraversion scale, above .69 each increase of .03 in the
reliability raises k by about 1 and lowers the SEM and the CSEMs by
about 0.1 to 0.15 raw-score points. The lowest value, .66, is below
KR-21 for these data, so k is truncated to 0 and the model becomes the
4PB.

## Choosing a model and a method

The following steps summarise the advice given in this vignette. They
are guidelines, not rules: the final choice should rest on the
assumptions of each model and on how well it fits the data.

1.  **Is the score a sum of dichotomous items?** The 2PB, 4PB and 4PCB
    models assume it is. For polytomous items or weighted composites,
    use the Livingston and Lewis procedure
    ([`classify_ll()`](https://gempp.cl/strongtrue/reference/classify.md))
    for classification indices, which replaces the number of items by an
    effective test length computed from the reliability.
2.  **Is there a suitable reliability coefficient?** With an item
    matrix, KR-20 is computed. With aggregated data, use a coefficient
    from the same population and form, ideally KR-20 or coefficient
    alpha. Then fit the 4PCB model: Lord’s k corrects the binomial error
    for unequal item difficulties. Without a reliability coefficient,
    use the 2PB or 4PB, which assume binomial errors and so slightly
    overstate the measurement error.
3.  **Two or four parameters?** Start with the 4PB (or 4PCB) when there
    are reasons to expect limits inside \[0, 1\], such as guessing on
    multiple-choice items, or a ceiling. Compare it with the 2PB by
    [`anova()`](https://rdrr.io/r/stats/anova.html), preferably with
    `boot =`, and by the plot of observed and fitted frequencies.
4.  **Moments or ML?** Moments are fast, always give a solution, and
    match the CASMA programs. ML gives standard errors and
    likelihood-ratio tests. Both usually give very similar derived
    quantities; if they differ noticeably, inspect the fit and the
    boundaries.
5.  **Check the fit and its stability.** Look at `plot(fit)`, at the
    notes about boundaries and negative probabilities
    ([`lord_check()`](https://gempp.cl/strongtrue/reference/lord_check.md)),
    at the sensitivity of the results to the reliability, and at their
    bootstrap variability
    ([`stst_boot()`](https://gempp.cl/strongtrue/reference/stst_boot.md),
    `csem(se = "boot")`).
6.  **Report the right error.** Use the CSEM to describe the precision
    of the test, and the posterior of the true score for statements
    about a person (see *Measurement error and true-score uncertainty*).

## References

Brennan, R. L. (1998). Raw-score conditional standard errors of
measurement in generalizability theory. *Applied Psychological
Measurement, 22*(4), 307-331.

Emons, W. H. M. (2023). Methods for estimating conditional standard
errors of measurement and some critical reflections. In L. A. van der
Ark, W. H. M. Emons, & R. R. Meijer (Eds.), *Essays on contemporary
psychometrics* (pp. 195-216). Springer.
<https://doi.org/10.1007/978-3-031-10370-4_11>

Feldt, L. S., Steffen, M., & Gupta, N. C. (1985). A comparison of five
methods for estimating the standard error of measurement at specific
score levels. *Applied Psychological Measurement, 9*(4), 351-361.
<https://doi.org/10.1177/014662168500900402>

Gempp, R., & Chesta, S. (2007). Errores estándar de medida condicionales
para las normas metropolitanas de la adaptación chilena del EPQ-R:
Aplicación de un modelo binomial a un test de personalidad. *Terapia
Psicológica, 25*(1), 51-62.

Hanson, B. A. (1991). *Method of moments estimates for the
four-parameter beta compound binomial model and the calculation of
classification consistency indexes* (ACT Research Report 91-5). ACT.

Keats, J. A., & Lord, F. M. (1962). A theoretical distribution for
mental test scores. *Psychometrika, 27*(1), 59-72.

Kolen, M. J., & Brennan, R. L. (2004). *Test equating, scaling, and
linking: Methods and practices* (2nd ed.). Springer.

Kolen, M. J., Hanson, B. A., & Brennan, R. L. (1992). Conditional
standard errors of measurement for scale scores. *Journal of Educational
Measurement, 29*, 285-307.

Lee, W., & Harris, D. J. (2025). Reliability in educational measurement.
In L. L. Cook & M. J. Pitoniak (Eds.), *Educational measurement* (5th
ed., pp. 277-381). Oxford University Press.
<https://doi.org/10.1093/oso/9780197654965.003.0005>

Lord, F. M. (1965). A strong true-score theory, with applications.
*Psychometrika, 30*, 239-270.

Lord, F. M., & Novick, M. R. (1968). *Statistical theories of mental
test scores*. Addison-Wesley.

Mollenkopf, W. G. (1949). Variation of the standard error of
measurement. *Psychometrika, 14*(3), 189-229.

Pfadt, J. M., Molenaar, D., Hurks, P., & Sijtsma, K. (2026). A tutorial
on estimating the precision of individual test scores for anyone
constructing and using psychological tests. *Psychometrika*. Advance
online publication. <https://doi.org/10.1017/psy.2026.10081>

Self, S. G., & Liang, K.-Y. (1987). Asymptotic properties of maximum
likelihood estimators and likelihood ratio tests under nonstandard
conditions. *Journal of the American Statistical Association, 82*(398),
605-610. <https://doi.org/10.1080/01621459.1987.10478472>
