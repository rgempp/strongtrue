# Applying a beta binomial model to a personality test

## Purpose

Strong true score models were developed for tests of *maximum
performance*: tests in which each item has a right answer and the
examinee is asked to do their best, such as achievement tests in
education or ability tests. Personality questionnaires, in contrast, are
tests of *typical performance*: they ask how a person usually feels or
behaves, and their items have no correct answer (Cronbach, 1990). Yet
when each item has a keyed response, the scale score is the number of
keyed responses and has the same structure as a number-correct score: a
count of dichotomous events out of a fixed number of items. The models
can then be applied without change, although this use is much less
common than with ability and achievement tests.

As an example, Gempp and Chesta (2007) fitted Lord’s four-parameter beta
compound binomial model to the scores of four scales of the Chilean
adaptation of the EPQ-R (Extraversion, Neuroticism, Psychoticism and
Lie), separately for men and women, and computed conditional standard
errors of measurement (CSEM) on the scale-score metric. An interesting
feature of that study is that it did not use the original item
responses: the analysis was based on the score frequency distributions
and the reliability coefficients reported in the Chilean standardization
(Kaplan & Liberman, 1992). This is one of the main practical advantages
of beta binomial models. They do not require the original data, and they
can be applied to the frequency distributions published in test manuals,
norm tables and research reports.

This vignette repeats the analysis with `strongtrue` for the eight
scale-by-sex cases, compares the results with the values of the 2007
analysis (the author’s own output files), and then goes beyond it with
bootstrap intervals for the CSEM and classification indices. The inputs
are the data sets `epqr` (score frequencies, number of items and
reliability coefficient of each case) and `epqr_scale` (raw-to-scale
conversion of the new form).

## Fitting the eight cases

Lord’s k is obtained from the (two-decimal) reliability coefficient used
in the original analysis. The scale-score SEM and reliability use the
conversion table of the new form.

``` r

cases <- attr(epqr, "cases")
fits <- list()
res <- do.call(rbind, lapply(seq_len(nrow(cases)), function(i) {
  s <- cases$scale[i]; g <- cases$sex[i]
  d <- epqr[epqr$scale == s & epqr$sex == g, c("score", "freq")]
  fit <- stst_fit(d, n_items = cases$n_items[i],
                  reliability = cases$reliability[i])
  tab <- epqr_scale[epqr_scale$scale == s & epqr_scale$sex == g &
                    epqr_scale$form == "new", ]
  rel <- reliability(fit, scale = tab)
  fits[[paste(s, g)]] <<- list(fit = fit, tab = tab)
  p <- fit$params
  data.frame(scale = s, sex = g, n_items = cases$n_items[i],
             k = p[["k"]], alpha = p[["alpha"]], beta = p[["beta"]],
             lower = p[["l"]], upper = p[["u"]],
             chisq = fit$gof$pearson[["chisq"]], df = fit$gof$pearson[["df"]],
             sem = rel$scale$sem, rel = rel$scale$reliability)
}))
rownames(res) <- NULL
```

``` r

knitr::kable(res, digits = c(0, 0, 0, 3, 3, 3, 3, 3, 2, 0, 3, 3),
             caption = "Parameters, Pearson chi-square and scale-score SEM and reliability (strongtrue).")
```

| scale        | sex | n_items |     k | alpha |  beta | lower | upper | chisq |  df |   sem |  rel |
|:-------------|:----|--------:|------:|------:|------:|------:|------:|------:|----:|------:|-----:|
| Extraversion | M   |      23 | 1.169 | 1.774 | 1.215 | 0.259 | 0.857 | 28.44 |  19 | 3.651 | 0.72 |
| Extraversion | F   |      23 | 1.169 | 4.512 | 2.511 | 0.000 | 0.919 | 25.92 |  20 | 3.202 | 0.74 |
| Neuroticism  | M   |      24 | 1.004 | 1.202 | 1.556 | 0.033 | 0.901 | 27.69 |  20 | 2.882 | 0.87 |
| Neuroticism  | F   |      24 | 1.176 | 1.992 | 1.326 | 0.000 | 0.943 | 15.88 |  21 | 2.865 | 0.87 |
| Psychoticism | M   |      32 | 0.940 | 0.427 | 1.309 | 0.064 | 0.605 | 36.37 |  28 | 3.225 | 0.83 |
| Psychoticism | F   |      32 | 0.853 | 0.809 | 3.745 | 0.073 | 0.796 | 43.39 |  28 | 3.180 | 0.76 |
| Lie          | M   |      21 | 0.995 | 3.244 | 2.211 | 0.000 | 0.936 | 21.61 |  18 | 3.187 | 0.78 |
| Lie          | F   |      21 | 3.055 | 4.413 | 3.610 | 0.000 | 0.984 | 10.85 |  18 | 2.870 | 0.78 |

Parameters, Pearson chi-square and scale-score SEM and reliability
(strongtrue). {.table style="width:100%;"}

The number of moments fitted was four in the cases in which both limits
are estimated and three when a limit falls on the boundary (lower limit
0).

``` r

sapply(fits, function(z) z$fit$fit_rule[[1]])
#> Extraversion M Extraversion F  Neuroticism M  Neuroticism F Psychoticism M 
#>              4              3              4              3              4 
#> Psychoticism F          Lie M          Lie F 
#>              4              3              3
```

## Agreement with the 2007 values

The reference values below were copied from the output files of the 2007
analysis, as archived by the author (parameters and Pearson chi-square
from the “New Form” output; SEM and reliability of the scale scores from
the scale-score analysis).

``` r

ref <- data.frame(
  scale = c("Extraversion", "Extraversion", "Neuroticism", "Neuroticism", "Psychoticism", "Psychoticism", "Lie", "Lie"),
  sex = c("M", "F", "M", "F", "M", "F", "M", "F"),
  k = c(1.16897, 1.16884, 1.00398, 1.17579, 0.93954, 0.85279, 0.99537, 3.05467),
  alpha = c(1.77399, 4.511907, 1.201906, 1.991615, 0.42734, 0.808765, 3.244292, 4.41256),
  beta = c(1.215188, 2.511488, 1.556232, 1.326226, 1.30936, 3.744635, 2.210821, 3.61014),
  lower = c(0.258876, 0.0, 0.032999, 0.0, 0.063746, 0.07274, 0.0, 0.0),
  upper = c(0.856975, 0.919213, 0.900828, 0.942589, 0.60502, 0.796278, 0.936045, 0.983784),
  chisq = c(28.4357, 25.9215, 27.6947, 15.8824, 36.3654, 43.3891, 21.61, 10.8487),
  sem = c(3.651254, 3.201836, 2.882282, 2.865388, 3.22446, 3.18022, 3.187265, 2.869913),
  rel = c(0.71977, 0.740015, 0.870071, 0.87, 0.830024, 0.760045, 0.78, 0.779783)
)
```

``` r

vars <- c("k", "alpha", "beta", "lower", "upper", "chisq", "sem", "rel")
stopifnot(all(res$scale == ref$scale), all(res$sex == ref$sex))
diffs <- abs(res[vars] - ref[vars])
out <- cbind(res[c("scale", "sex")], signif(diffs, 2))
knitr::kable(out, caption = "Absolute differences, strongtrue minus 2007 values.")
```

| scale        | sex |       k | alpha |  beta | lower | upper |   chisq |     sem |     rel |
|:-------------|:----|--------:|------:|------:|------:|------:|--------:|--------:|--------:|
| Extraversion | M   | 4.4e-06 | 4e-07 | 4e-07 | 4e-07 | 4e-07 | 3.6e-05 | 9.0e-06 | 1.2e-06 |
| Extraversion | F   | 1.3e-06 | 3e-07 | 4e-07 | 0e+00 | 4e-07 | 4.0e-05 | 1.0e-07 | 3.0e-07 |
| Neuroticism  | M   | 6.0e-07 | 4e-07 | 2e-07 | 3e-07 | 1e-07 | 2.6e-05 | 1.6e-06 | 3.0e-07 |
| Neuroticism  | F   | 4.3e-06 | 0e+00 | 2e-07 | 0e+00 | 3e-07 | 2.9e-06 | 1.7e-06 | 0.0e+00 |
| Psychoticism | M   | 3.4e-06 | 2e-07 | 2e-07 | 2e-07 | 3e-07 | 3.5e-05 | 2.3e-04 | 2.4e-05 |
| Psychoticism | F   | 2.1e-06 | 2e-07 | 1e-07 | 4e-07 | 1e-07 | 1.6e-05 | 1.0e-07 | 2.0e-07 |
| Lie          | M   | 2.4e-06 | 1e-07 | 0e+00 | 0e+00 | 0e+00 | 7.3e-06 | 3.0e-07 | 0.0e+00 |
| Lie          | F   | 5.0e-07 | 4e-07 | 3e-07 | 0e+00 | 4e-07 | 1.0e-06 | 3.0e-07 | 1.0e-07 |

Absolute differences, strongtrue minus 2007 values. {.table}

Parameters agree to the printing precision of the 2007 files, and so do
the chi-square statistics. The scale-score SEM and reliability agree to
about 10^{-5} or better in seven cases. The exception is Psychoticism
(men), where \alpha = 0.43 \< 1 makes the true-score density unbounded
at its lower limit and numerical integration is hard: the 2007 output
itself reports a total density of 0.99967 (an integration error of 3
\times 10^{-4}) for this case.
[`reliability()`](https://gempp.cl/strongtrue/reference/reliability.md)
integrates with a Gauss-Jacobi rule for the beta distribution, which is
accurate for \alpha \< 1, and its SEM differs from the 2007 value by 2
\times 10^{-4}.

``` r

signif(apply(diffs[res$scale != "Psychoticism" | res$sex != "M", ], 2, max), 2)
#>       k   alpha    beta   lower   upper   chisq     sem     rel 
#> 4.4e-06 4.3e-07 4.4e-07 4.3e-07 4.2e-07 4.0e-05 9.0e-06 1.2e-06
```

## Fit of the model

Before using a fitted model to compute measurement errors, it is worth
checking that it reproduces the observed scores. For Extraversion (men)
the fitted frequencies follow the observed ones closely, and the Pearson
statistic does not reject the model.

``` r

z <- fits[["Extraversion M"]]
z$fit
#> Strong true score model: 4PCB (method of moments)
#> Call: stst_fit(x = d, n_items = cases$n_items[i], reliability = cases$reliability[i])
#> N = 796, items = 23, moments fitted = 4 (4 moments)
#> 
#> Parameters:
#>  alpha   beta      l      u      k 
#> 1.7740 1.2150 0.2589 0.8570 1.1690 
#> 
#> Implied reliability: 0.72
#> Chi-square: Pearson = 28.44 (df = 19), LR = 29.7 (df = 19)
```

``` r

plot(z$fit)
```

![Two panels: bars of observed frequencies closely followed by a fitted
line, and a unimodal beta density between two dotted vertical
limits.](epqr-replication_files/figure-html/plot-fit-1.png)

Figure 1. Left: observed (grey bars) and fitted (line) frequencies,
Extraversion (men). Right: fitted four-parameter beta density of the
true proportion-correct score.

## Conditional SEM of one scale

[`csem()`](https://gempp.cl/strongtrue/reference/csem.md) computes the
CSEM given the true score (or given the observed score) on the raw-score
metric and, with a conversion table, on the scale-score metric. Here it
is evaluated on a grid of true scores, on the T-score scale of the
Chilean norms.

``` r

tau <- seq(0, 1, length.out = 201)
cs <- csem(z$fit, scale = z$tab, tau = tau)
cs[cs$tau %in% c(0.3, 0.5, 0.7), c("tau", "csem_raw", "csem_scale")]
#>     tau csem_raw csem_scale
#> 61  0.3 2.083034   3.603649
#> 101 0.5 2.272776   3.931903
```

The overall SEM of the scale scores is the square root of the average
conditional error variance over the true-score distribution, which
[`reliability()`](https://gempp.cl/strongtrue/reference/reliability.md)
returns together with the reliability of the scale scores:

``` r

rel_ext <- reliability(z$fit, scale = z$tab)
rel_ext
#> Raw scores:
#>   SEM = 2.11; reliability = 0.72 (model variance) / 0.72 (observed variance)
#> Scale scores:
#>   SEM = 3.651; reliability = 0.7198 (observed variance) / 0.7199 (model variance)
sem_ext <- rel_ext$scale$sem
```

The CSEM object has a
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) method. Figure
2 adds the overall SEM as a horizontal line. The figure is drawn this
way to reproduce one of the results of Gempp and Chesta (2007), the
comparison of the conditional errors with the single SEM of classical
test theory.

``` r

plot(cs)
abline(h = sem_ext, lty = 2, col = "#D55E00")
legend("bottom", legend = c("Conditional SEM", "Overall SEM"),
       col = c("#0072B2", "#D55E00"), lty = c(1, 2), lwd = c(2, 1),
       bty = "n")
```

![An inverted-U curve of conditional standard errors that is zero at
both ends of the true-score range, with a horizontal dashed line at the
overall SEM of about
3.65.](epqr-replication_files/figure-html/csem-plot-1.png)

Figure 2. Scale-score CSEM given the true proportion-correct score,
Extraversion (men), and the overall scale-score SEM (dashed line).

## Confidence intervals for the CSEM

The 2007 analysis reported the CSEM as fixed numbers. But a CSEM is
itself an estimate: it depends on parameters fitted to a sample, and
another sample would give a somewhat different curve. Unlike the 2007
analysis, `strongtrue` can quantify this uncertainty. With
`se = "boot"`, [`csem()`](https://gempp.cl/strongtrue/reference/csem.md)
refits the model to bootstrap samples of the score distribution and
returns standard errors and percentile intervals, which
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws as a
band. Here the CSEM is evaluated at each observed score (100 replicates
to keep the vignette fast; use 1,000 or more in practice).

``` r

cb <- csem(z$fit, scale = z$tab, at = "observed", se = "boot", R = 100,
           seed = 1)
round(cb[cb$x %in% c(5, 10, 15, 20),
         c("x", "csem_scale", "se_csem_scale", "lower_csem_scale",
           "upper_csem_scale")], 2)
#>     x csem_scale se_csem_scale lower_csem_scale upper_csem_scale
#> 6   5       3.73          0.10             3.53             3.90
#> 11 10       3.87          0.08             3.72             4.00
#> 16 15       3.70          0.07             3.55             3.80
#> 21 20       3.20          0.09             3.05             3.39
plot(cb)
```

![A curve of conditional standard errors across the raw scores,
surrounded by a shaded band that is narrow in the middle and widens at
the extreme scores.](epqr-replication_files/figure-html/csem-boot-1.png)

Figure 3. Scale-score CSEM given the observed score, Extraversion (men),
with 95% parametric bootstrap percentile intervals (shaded band, 100
replicates).

The intervals are narrow in the middle of the scale, where most men
score, and wider at the extremes, where few observations inform the fit.

These intervals describe the sampling error of the fitted model with the
reliability taken as known. The 2007 analysis used published
reliabilities rounded to two decimals, and the bootstrap holds them
fixed. A simple sensitivity analysis refits the model with nearby
values:

``` r

d_ext <- epqr[epqr$scale == "Extraversion" & epqr$sex == "M",
              c("score", "freq")]
sapply(c(0.69, 0.72, 0.75), function(r) {
  f <- stst_fit(d_ext, n_items = 23, reliability = r)
  cs_r <- csem(f, scale = z$tab, at = "observed")
  c(rho = r, k = unname(coef(f)["k"]),
    SEM_T = reliability(f, scale = z$tab)$scale$sem,
    CSEM_T_x14 = cs_r$csem_scale[cs_r$x == 14])
})
#>                 [,1]     [,2]     [,3]
#> rho        0.6900000 0.720000 0.750000
#> k          0.1097454 1.168974 2.237106
#> SEM_T      3.8419356 3.651245 3.449964
#> CSEM_T_x14 3.9518727 3.771024 3.576901
```

A difference of .03 in the reliability moves the scale-score SEM by
about 0.2 T points, more than the bootstrap standard errors of the CSEM
in the middle of the scale. With aggregated data, the choice of the
reliability coefficient can matter more than the sampling error of the
fit.

## The CSEM and a person’s true score

The CSEM given the observed score describes how much the scores of men
with that score would vary over repeated administrations. It is not, by
itself, an interval for a person’s true score. That question is answered
by the posterior distribution of the true score given the observed
score, which
[`true_score()`](https://gempp.cl/strongtrue/reference/true_score.md)
returns, here on the T-score scale (see *Measurement error and
true-score uncertainty* in the vignette *Strong true score theory with
strongtrue*).

``` r

xs <- c(3, 8, 14, 20, 23)
ts <- true_score(z$fit, x = xs, scale = z$tab)
round(data.frame(x = xs,
                 T_reported = z$tab$scale_score[match(xs, z$tab$raw)],
                 CSEM_T = cb$csem_scale[match(xs, cb$x)],
                 T_true_mean = ts$scale_mean, T_true_sd = ts$scale_sd,
                 lower = ts$scale_lower, upper = ts$scale_upper), 1)
#>    x T_reported CSEM_T T_true_mean T_true_sd lower upper
#> 1  3       32.9    3.7        40.7       1.8  38.3  45.0
#> 2  8       41.5    3.8        44.2       3.0  39.2  50.5
#> 3 14       51.9    3.8        52.1       3.4  45.1  58.4
#> 4 20       62.3    3.2        59.0       2.1  54.0  61.6
#> 5 23       68.0    3.0        60.3       1.3  57.1  61.7
```

In the middle of the scale the reported T score and the posterior mean
agree, and the posterior SD is close to the CSEM. At the extremes they
part. The posterior mean is pulled toward the mean of the group, and the
posterior SD is smaller than the CSEM, because few men have true scores
that extreme. A band of \pm 1.96 CSEM around the reported score answers
the question “how much could this score change on retesting?”. The
posterior interval answers “where is this man’s true score likely to
be?”, under the assumption that he comes from the normative population.

## Classification with a personality scale

Personality scales are often interpreted with cut scores, for instance
to flag high scorers for further assessment. The concepts of
classification accuracy and consistency, and the Hanson-Brennan and
Livingston-Lewis procedures, are explained in the vignette *An
educational test: ACT Mathematics*. This section applies them to a
personality scale.

### One cut score

Suppose a user flags men with a Neuroticism score of T \ge 60, one
standard deviation above the normative mean. In the conversion table
this corresponds to a raw score of 18 or more out of 24.

``` r

zn <- fits[["Neuroticism M"]]
cut60 <- min(zn$tab$raw[zn$tab$scale_score >= 60])
cut60
#> [1] 18
cl <- classify(zn$fit, cuts = cut60)
cl
#> Classification consistency and accuracy, Hanson and Brennan (1990)
#> Model: 4PCB beta(1.202, 1.556) on [0.033, 0.9008], Lord's k = 1.004; items = 24; 2 categories
#> Cut scores (observed score >= cut):
#>   cut  cut_int  true_cut
#>    18       18      0.75
#> 
#> Accuracy (rows: true category, columns: observed category)
#>       x1      x2      marg  
#> t1    0.8693  0.0488  0.9182
#> t2    0.0143  0.0675  0.0818
#> marg  0.8837  0.1163  1.0000
#> correct = 0.9369; false positive = 0.0488; false negative = 0.0143
#> 
#> Consistency (two parallel administrations)
#>       x1      x2      marg  
#> x1    0.8407  0.0430  0.8837
#> x2    0.0430  0.0734  0.1163
#> marg  0.8837  0.1163  1.0000
#> p = 0.9141; p chance = 0.7944; kappa = 0.5822; misclassification = 0.0859
```

`cl$overall` collects the indices: accuracy, false positive and false
negative rates, consistency, chance consistency and Cohen’s kappa.

``` r

round(cl$overall, 3)
#>       accuracy false_positive false_negative    consistency         chance 
#>          0.937          0.049          0.014          0.914          0.794 
#>          kappa 
#>          0.582
```

Accuracy is high (.94), but kappa is modest (.58): with a cut in the
upper tail, about 88% of the men are in the lower category, so chance
agreement is already high. Most errors are false positives, men flagged
whose true score is below the cut.

### Two cut scores

With several cuts the categories are ordered. Here the scale is divided
into low (T \< 40), average and high (T \ge 60) scores; `by_cut` gives
the indices of each cut taken singly.

``` r

cut40 <- min(zn$tab$raw[zn$tab$scale_score >= 40])
cl3 <- classify(zn$fit, cuts = c(cut40, cut60))
round(cl3$overall, 3)
#>       accuracy false_positive false_negative    consistency         chance 
#>          0.859          0.092          0.049          0.807          0.566 
#>          kappa 
#>          0.555
cl3$by_cut
#>   cut  accuracy false_positive false_negative consistency    chance     kappa
#> 1   1 0.9216513     0.04337977     0.03496888   0.8928332 0.7346040 0.5962004
#> 2   2 0.9368657     0.04882451     0.01430975   0.9140847 0.7943861 0.5821524
```

### Conditional indices

With `conditional = TRUE` the accuracy and consistency are also given by
observed score (using the posterior of the true score) and by true
score.

``` r

clc <- classify(zn$fit, cuts = cut60, conditional = TRUE)
op <- par(mfrow = c(1, 2))
with(clc$conditional$by_score, {
  plot(x, accuracy, type = "b", pch = 16, ylim = c(0, 1), col = "#0072B2",
       xlab = "Observed score", ylab = "Index")
  lines(x, consistency, type = "b", pch = 1, col = "#D55E00")
  abline(v = cut60 - 0.5, lty = 3)
  legend("bottomleft", c("Accuracy", "Consistency"), pch = c(16, 1),
         col = c("#0072B2", "#D55E00"), lty = 1, bty = "n")
})
with(clc$conditional$by_tau, {
  plot(tau, accuracy, type = "l", lwd = 2, ylim = c(0, 1), col = "#0072B2",
       xlab = expression(tau), ylab = "Index")
  lines(tau, consistency, lty = 2, lwd = 2, col = "#D55E00")
  abline(v = cut60 / 24, lty = 3)
})
```

![Two panels in which accuracy and consistency are close to one far from
the cut score and drop to a minimum near
it.](epqr-replication_files/figure-html/conditional-1.png)

Figure 4. Conditional accuracy and consistency for Neuroticism (men),
cut at T = 60 (raw score 18). Left: by observed score. Right: by true
proportion-correct score. Dotted lines mark the cut.

``` r

par(op)
```

Men who score exactly at or just above the cut are the ones most likely
to be misclassified: many of them have a true score below it.

### Livingston and Lewis procedure

[`classify_ll()`](https://gempp.cl/strongtrue/reference/classify.md)
takes the reported scores and their reliability. Here the raw scores are
used as reported scores, so `min = 0` and `max = 24`.

``` r

neu <- epqr[epqr$scale == "Neuroticism" & epqr$sex == "M", c("score", "freq")]
ll <- classify_ll(rep(neu$score, neu$freq), reliability = 0.87, cuts = cut60,
                  min = 0, max = 24)
round(ll$overall, 3)
#>       accuracy false_positive false_negative    consistency         chance 
#>          0.944          0.037          0.019          0.921          0.822 
#>          kappa 
#>          0.556
```

### Sampling variability

As with the CSEM, the classification indices are estimates. Any function
of the fit can be bootstrapped with
[`stst_boot()`](https://gempp.cl/strongtrue/reference/stst_boot.md); a
small example with 100 parametric replicates follows.

``` r

b <- stst_boot(zn$fit, R = 100, seed = 1,
               statistic = function(f)
                 classify(f, cuts = cut60)$overall[c("accuracy", "consistency",
                                                      "kappa")])
confint(b)
#>                 2.5 %    97.5 %
#> accuracy    0.9261858 0.9472328
#> consistency 0.9003373 0.9278441
#> kappa       0.5270354 0.6179286
```

The bootstrap holds the reliability (.87) fixed. The indices also depend
on it, through Lord’s k:

``` r

sapply(c(0.84, 0.87, 0.90), function(r) {
  f <- stst_fit(neu, n_items = 24, reliability = r)
  c(rho = r, k = unname(coef(f)["k"]),
    classify(f, cuts = cut60)$overall[c("accuracy", "consistency", "kappa")])
})
#>                  [,1]      [,2]      [,3]
#> rho         0.8400000 0.8700000 0.9000000
#> k           0.0000000 1.0039806 3.4663342
#> accuracy    0.9337158 0.9368657 0.9444020
#> consistency 0.9097181 0.9140847 0.9249837
#> kappa       0.5605273 0.5821524 0.6358524
```

Over this range kappa moves by about as much as the width of its
bootstrap interval: with a reliability rounded to two decimals, this
source of uncertainty is comparable to the sampling error of the fit.

## References

Cronbach, L. J. (1990). *Essentials of psychological testing* (5th ed.).
Harper & Row.

Gempp, R., & Chesta, S. (2007). Errores estándar de medida condicionales
para las normas metropolitanas de la adaptación chilena del EPQ-R:
Aplicación de un modelo binomial a un test de personalidad. *Terapia
Psicológica, 25*(1), 51-62.

Hanson, B. A., & Brennan, R. L. (1990). An investigation of
classification consistency indexes estimated under alternative strong
true score models. *Journal of Educational Measurement, 27*, 345-359.

Kaplan, M., & Liberman, L. (1992). *Estandarización del Test EPQ-R
(Eysenck Personality Questionnaire, Revised version) adaptación
Bustos-Meneses 1991, a la población urbana adulta del área metropolitana
de Chile* \[Unpublished licentiate thesis\]. Escuela de Psicología,
Universidad Diego Portales.

Livingston, S. A., & Lewis, C. (1995). Estimating the consistency and
accuracy of classifications based on test scores. *Journal of
Educational Measurement, 32*, 179-197.
