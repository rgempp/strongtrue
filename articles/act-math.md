# An educational test: ACT Mathematics

## The data

Strong true score models were introduced by Keats and Lord (1962) and
given their general form by Lord (1965), who proposed them as an
alternative to classical test theory for number-correct scores on
achievement tests. Their best-known later use is in the equating,
scaling and classification work of the University of Iowa (e.g., Hanson,
1991; Hanson & Brennan, 1990; Kolen & Brennan, 2004). This vignette uses
one of the classic data sets of that literature: the number-correct
score distributions of two forms (X and Y) of a 40-item ACT Mathematics
test, as reported by Kolen and Brennan (2004, Table 2.5) and distributed
with the R package ‘equate’ as `ACTmath`.

``` r

act <- equate::ACTmath
x <- data.frame(score = act$scale, freq = act$xcount)
y <- data.frame(score = act$scale, freq = act$ycount)
c(N_X = sum(x$freq), N_Y = sum(y$freq))
#>  N_X  N_Y 
#> 4329 4152
```

Only the frequency distributions are needed: no item responses are
available, which is the usual situation with published or archived data.

## Fitting the models

The two-parameter beta binomial model (2PB; Keats & Lord, 1962) assumes
that the true proportion-correct score \tau follows a beta distribution
on \[0, 1\] and that, given \tau, the number-correct score is binomial
with n trials and probability \tau. The four-parameter beta binomial
model (4PB) adds a lower limit l and an upper limit u to the beta
distribution. Both are fitted here by the method of moments (Hanson,
1991).

``` r

fx2 <- stst_fit(x, n_items = 40, model = "2PB")
fx2
#> Strong true score model: 2PB (method of moments)
#> Call: stst_fit(x = x, n_items = 40, model = "2PB")
#> N = 4329, items = 40, moments fitted = 2 (2 moments (both limits fixed))
#> 
#> Parameters:
#> alpha  beta     l     u     k 
#> 2.874 2.917 0.000 1.000 0.000 
#> 
#> Implied reliability: 0.8735
#> Chi-square: Pearson = 372.3 (df = 38), LR = 390.6 (df = 38)
fx4 <- stst_fit(x, n_items = 40, model = "4PB")
fx4
#> Strong true score model: 4PB (method of moments)
#> Call: stst_fit(x = x, n_items = 40, model = "4PB")
#> N = 4329, items = 40, moments fitted = 3 (3 moments, u = 1)
#> 
#> Parameters:
#>  alpha   beta      l      u      k 
#> 0.9905 1.8000 0.2192 1.0000 0.0000 
#> 
#> Implied reliability: 0.8735
#> Chi-square: Pearson = 39.07 (df = 37), LR = 33.97 (df = 37)
#> 
#> Notes:
#>   - 4-moment solution not admissible (upper limit > 1)
#>   - Fitted with 3 moments: 3 moments, u = 1.
print(coef(fx4), digits = 7)
#>     alpha      beta         l         u         k 
#> 0.9904647 1.8004930 0.2192260 1.0000000 0.0000000
```

The 2PB model has only two parameters, so it reproduces the mean and the
variance of the scores. The 4PB model tries to reproduce the first four
moments; for Form X the four-moment solution has u \> 1, which is not
admissible, so the fit falls back to three moments with u = 1, as in
Hanson’s (1991) procedure. The estimates coincide, to at least seven
digits, with those of the `BetaBinomial` routines of the CASMA Equating
Recipes library for the same data.

**Implied reliability.** A fitted model splits the observed-score
variance into a true-score part, n^2\\\mathrm{Var}(\tau), and an error
part, the average binomial error variance E\[n\\\tau(1-\tau)\]. Their
ratio is the reliability implied by the model. Under binomial errors it
equals the Kuder-Richardson formula 21 coefficient (Lord, 1965), here
.8735. It is worth noting that this reliability comes from the frequency
distribution alone: no item responses, no second form and no retest were
needed.

**Goodness of fit.** Because a strong true score model predicts the
whole score distribution, its assumptions can be tested against the
data, which is not possible in classical test theory. The output
compares the observed frequencies O_x with the fitted ones E_x through
Pearson’s statistic, \sum_x (O_x - E_x)^2 / E_x, and the
likelihood-ratio statistic, 2 \sum_x O_x \log(O_x / E_x). With n + 1 =
41 score categories and p estimated parameters, both are referred to a
chi-square distribution with n - p degrees of freedom: 38 for the 2PB
model and 37 for the 4PB model (three parameters, since u is fixed).
Both statistics are rough guides: many expected frequencies are small in
the tails of the distribution, and a limit fixed on the boundary by the
fallback rule is not counted as a parameter, which makes the reference
distribution approximate.

The likelihood-ratio statistic of the 2PB fit is 390.6 on 38 degrees of
freedom, against 34.0 on 37 for the 4PB fit: the beta distribution on
\[0, 1\] does not describe these data, and the lower limit (l = .22,
close to the chance level of five-option items) is needed. Maximum
likelihood gives the same verdict, now with a formal test of the nested
models:

``` r

mx2 <- stst_fit(x, n_items = 40, model = "2PB", method = "ml")
mx2
#> Strong true score model: 2PB (maximum likelihood)
#> Call: stst_fit(x = x, n_items = 40, model = "2PB", method = "ml")
#> N = 4329, items = 40, free parameters = 2
#> logLik = -15162, AIC = 30328, BIC = 30341; converged (L-BFGS-B, 11 iterations)
#> 
#> Parameters:
#> alpha  beta     l     u     k 
#> 2.902 2.883 0.000 1.000 0.000 
#> 
#> Implied reliability: 0.8736
#> Chi-square: Pearson = 369.3 (df = 38), LR = 387.6 (df = 38)
mx4 <- stst_fit(x, n_items = 40, model = "4PB", method = "ml")
mx4
#> Strong true score model: 4PB (maximum likelihood)
#> Call: stst_fit(x = x, n_items = 40, model = "4PB", method = "ml")
#> N = 4329, items = 40, free parameters = 3
#> logLik = -14985, AIC = 29976, BIC = 29995; converged (L-BFGS-B, 10 iterations)
#> 
#> Parameters:
#>  alpha   beta      l      u      k 
#> 1.0210 1.8260 0.2153 1.0000 0.0000 
#> 
#> Implied reliability: 0.8736
#> Chi-square: Pearson = 37.73 (df = 37), LR = 33.55 (df = 37)
#> 
#> Notes:
#>   - Boundary solution: upper limit u = 1; the model was refitted with this value fixed.
anova(mx2, mx4)
#> Analysis of deviance / information criteria for strong true score models
#> 
#> Fitted to N = 4329 examinees, 40 items. LR tests compare each model with the previous one when they are nested (ML fits).
#> 
#> Models 1 and 2: the restriction puts l = 0 on the boundary of the parameter space; the chi-square p-value is conservative (use `boot` for a parametric bootstrap p-value).
#> 
#>     npar logLik   AIC   BIC  Chisq Df Pr(>Chisq)    
#> mx2    2 -15162 30328 30341                         
#> mx4    3 -14985 29976 29995 354.07  1  < 2.2e-16 ***
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```

The heading of the table warns that the 2PB fixes l = 0, a value on the
boundary of the parameter space of the 4PB (here u = 1 in both fits).
The usual chi-square reference distribution then does not hold. With a
single parameter on the boundary, the null distribution is an equal
mixture of a point mass at zero and a chi-square with one degree of
freedom (Self & Liang, 1987), so the chi-square p value is conservative:
it is twice the correct one. `anova(mx2, mx4, boot = 199)` would add a
parametric bootstrap p value (see *Model comparison* in the main
vignette). Here the statistic is so large that the conclusion does not
depend on the reference distribution.

## Smoothing the score distributions

In equipercentile equating, the observed distributions are often
smoothed before the equating function is computed, and the beta binomial
models are one of the two standard choices (Kolen & Brennan, 2004,
chap. 3). The fitted frequencies are returned by
[`fitted()`](https://rdrr.io/r/stats/fitted.values.html).

``` r

fy4 <- stst_fit(y, n_items = 40, model = "4PB")
smooth <- data.frame(score = 0:40, x_obs = x$freq, x_4PB = fitted(fx4),
                     y_obs = y$freq, y_4PB = fitted(fy4))
round(smooth[18:23, ], 1)
#>    score x_obs x_4PB y_obs y_4PB
#> 17    17   181 189.1   132 153.0
#> 18    18   184 182.7   158 148.1
#> 19    19   170 176.2   151 143.5
#> 20    20   201 169.6   134 138.9
#> 21    21   147 162.9   137 134.4
#> 22    22   163 156.2   122 129.9
op <- par(mfrow = c(1, 2), mar = c(4.2, 4.2, 2, 0.8))
for (f in list(list(fx4, "Form X"), list(fy4, "Form Y"))) {
  plot(f[[1]], which = 1, main = f[[2]])
}
```

![Two panels of bar charts with a smooth line through the bars; the
observed frequencies fluctuate around the fitted
line.](act-math_files/figure-html/smooth-1.png)

Figure 1. Observed (bars) and 4PB-smoothed (lines) score distributions
of ACT Mathematics, Forms X and Y.

``` r

par(op)
```

The smoothed frequencies (`smooth$x_4PB`, `smooth$y_4PB`) can be passed
to any equating routine, for instance as the frequency tables of
[`equate::freqtab()`](https://rdrr.io/pkg/equate/man/freqtab.html).

## Measurement error

### The overall standard error of measurement

[`reliability()`](https://gempp.cl/strongtrue/reference/reliability.md)
summarizes the measurement error implied by a fit:

``` r

reliability(fx4)
#> Raw scores:
#>   SEM = 2.92; reliability = 0.8735 (model variance) / 0.8735 (observed variance)
```

The SEM, 2.92 points, is the square root of the average error variance
over the fitted true-score distribution, \sqrt{E\[n\\\tau(1-\tau)\]}.
The reliability is reported in two ways: as the ratio of the true-score
variance to the variance of the *model* (true plus error), and as 1 -
\mathrm{SEM}^2 / s_X^2, with the variance s_X^2 of the *observed*
scores. When the model reproduces the observed variance, as the method
of moments does by construction, the two coincide.

### Binomial or compound binomial errors?

The binomial error model treats the items of a test as if they were
equally difficult for a given examinee. When item difficulties differ,
the error variance is smaller. Lord’s (1965) compound binomial model
accounts for this with a two-term approximation governed by a parameter
k (the 4PCB model), which is obtained from the mean \mu, the variance
\sigma^2 and a reliability coefficient \rho of the scores:

k = \frac{n\left\[(n - 1)\rho\\\sigma^2 - n\sigma^2 + \mu(n -
\mu)\right\]} {2\left\[\mu(n - \mu) - \rho\\\sigma^2\right\]}.

The coefficient \rho should take into account the differences in item
difficulty, as KR-20 or coefficient alpha do. If \rho is KR-21, which
assumes equal difficulties, k = 0 and the model reduces to binomial
errors. Here lies a practical limitation of these data: KR-20 needs the
item responses, and only the score distribution is available. KR-21
(.8735) is a lower bound to KR-20, so the true value is somewhat higher.
In practice the KR-20 or alpha of a test is usually reported in its
technical manual and can be entered directly. To show what the choice
implies, the model is refitted below with two plausible values, .90 and
.92:

``` r

fx90 <- stst_fit(x, n_items = 40, model = "4PCB", reliability = 0.90)
fx92 <- stst_fit(x, n_items = 40, model = "4PCB", reliability = 0.92)
sapply(list(binomial = fx4, rel_90 = fx90, rel_92 = fx92),
       function(f) c(k = f$params[["k"]],
                     SEM = reliability(f)$raw$sem))
#>     binomial   rel_90   rel_92
#> k   0.000000 4.100703 7.229803
#> SEM 2.920077 2.596747 2.322602
```

A reliability of .90 gives k = 4.1 and reduces the SEM from 2.92 to 2.60
points; with .92, k = 7.2 and the SEM is 2.32 points. The higher the
reliability that the items support, the larger k and the smaller the
error attributed to each examinee. Refitting the model over a range of
plausible reliabilities in this way is a simple sensitivity analysis,
and it is advisable whenever the reliability comes from outside the
data: the bootstrap of
[`stst_boot()`](https://gempp.cl/strongtrue/reference/stst_boot.md) and
`csem(se = "boot")` holds it fixed, so it does not reflect this source
of uncertainty.

A large k relative to n also strains Lord’s two-term approximation,
which can then give small negative probabilities.
[`lord_check()`](https://gempp.cl/strongtrue/reference/lord_check.md)
measures them:

``` r

lord_check(fx92)
#> Negative probabilities of Lord's two-term approximation
#> k = 7.23, k/n = 0.181
#> Marginal: smallest probability -7.04e-05; negative mass -0.000107
#> Conditional: expected negative mass per examinee -0.00345 (worst tau: -0.0106)
#> Effect of truncation on the conditional SD: 2.54% on average, at most 0.0734 raw points
```

With k/n = .18 the expected negative mass is .003 per examinee, and
truncating it would change the conditional standard deviations by 2.5%
on average (at most 0.07 raw-score points). For the usual values of k/n,
below .10, the effect is negligible.

### Conditional standard errors

A single SEM hides an important feature of number-correct scores: the
error depends on the examinee’s level. Under binomial errors the
conditional standard error of measurement (CSEM) given \tau is
\sqrt{n\\\tau(1-\tau)}, largest in the middle of the scale and zero at
its ends; with compound binomial errors it is \sqrt{(n -
2k)\\\tau(1-\tau)}. Score reports are indexed by the observed score, so
`csem(at = "observed")` averages the error variance over the plausible
true scores of the examinees with each observed score (their posterior
distribution). It describes how precisely the test measures examinees
who obtain that score. The bootstrap (`se = "boot"`) adds the sampling
uncertainty of the fitted model.

``` r

cs <- csem(fx4, at = "observed", se = "boot", R = 100, seed = 1)
round(cs[cs$x %in% c(5, 10, 20, 30, 38), c("x", "csem_raw", "se_csem_raw",
                                         "lower_csem_raw", "upper_csem_raw")], 3)
#>     x csem_raw se_csem_raw lower_csem_raw upper_csem_raw
#> 6   5    2.736       0.015          2.710          2.769
#> 11 10    2.847       0.006          2.838          2.860
#> 21 20    3.125       0.000          3.125          3.126
#> 31 30    2.794       0.002          2.788          2.798
#> 39 38    1.779       0.020          1.761          1.838
plot(cs, ylim = c(0, 3.4))
plot(csem(fx90, at = "observed"), add = TRUE, col = "#D55E00", lty = 2)
#> Warning: The likelihood is zero for some scores under the fitted model;
#> posterior summaries are NA for them.
legend("bottomleft", c("Binomial (4PB)", "Compound binomial (4PCB, .90)"),
       col = c("#0072B2", "#D55E00"), lty = 1:2, lwd = 2, bty = "n")
```

![Two curves of conditional standard errors across the raw scores; the
binomial curve, with a narrow shaded band, lies above the compound
binomial curve, and both fall at the highest
scores.](act-math_files/figure-html/csem-1.png)

Figure 2. Raw-score CSEM given the observed score, ACT Mathematics Form
X, under binomial errors (4PB, with 95% parametric bootstrap percentile
intervals, 100 replicates) and compound binomial errors (4PCB,
reliability .90).

Under binomial errors, an examinee with 20 points has a CSEM of 3.1
points, and one with 38 points a CSEM of 1.8 points: the same test
measures high scorers more precisely. The compound binomial model lowers
the whole curve. The bootstrap standard errors are small (0.02 points or
less for the scores shown) because the sample is large; with a few
hundred examinees they would matter more. The warning comes from the
same property of Lord’s two-term approximation: under the 4PCB model
with reliability .90 a score of 0, which no examinee obtained, has a
marginal probability that is zero or slightly negative, and the CSEM
given that score is left undefined.

The CSEM given the observed score describes the precision of the test
for examinees with that score. It is not an interval for an examinee’s
true score. That question is answered by the posterior distribution of
the true score, which
[`true_score()`](https://gempp.cl/strongtrue/reference/true_score.md)
summarizes (see *Measurement error and true-score uncertainty* in the
main vignette):

``` r

ts <- true_score(fx4, x = c(5, 10, 20, 30, 38))
ts$csem_obs <- cs$csem_raw[match(ts$x, cs$x)]
round(ts[, c("x", "csem_obs", "raw_mean", "raw_sd", "raw_lower",
             "raw_upper", "raw_rmse")], 2)
#>    x csem_obs raw_mean raw_sd raw_lower raw_upper raw_rmse
#> 1  5     2.74    10.03   1.15      8.80     13.05     5.16
#> 2 10     2.85    11.53   2.01      8.89     16.29     2.53
#> 3 20     3.13    19.62   3.02     13.74     25.53     3.05
#> 4 30     2.79    28.97   2.70     23.31     33.83     2.89
#> 5 38     1.78    36.45   1.72     32.43     39.03     2.32
```

The posterior SD (`raw_sd`) is smaller than the CSEM, slightly in the
middle of the scale and markedly at the bottom, because the distribution
of true scores in the population adds information. The posterior mean is
pulled toward the mean of the group, very strongly at the bottom: a
score of 5 is below the chance level, and the examinees who obtain it
have true scores of about 10 points. The RMSE of the observed score as
an estimate of the true score (`raw_rmse`) includes this bias, which is
why it is so large at x = 5. The posterior interval (`raw_lower`,
`raw_upper`) is the appropriate interval for a person’s true score under
the model.

## Classification

### Accuracy and consistency

Suppose that a score of 25 or more (62.5% correct) is required to pass.
Two questions can be asked about this decision. *Accuracy* is the
probability that the decision based on the observed score agrees with
the decision that the examinee’s true score would produce. *Consistency*
is the probability that two parallel administrations of the test lead to
the same decision. Accuracy refers to a true classification that can
never be observed, and consistency to a replication that is rarely
carried out; the model allows both to be estimated from a single
administration.

### Two procedures

The Hanson and Brennan (1990) procedure uses the fitted strong true
score model directly: the true-score distribution gives the true
categories and the binomial or compound binomial error model gives the
observed ones. It requires number-correct scores. The Livingston and
Lewis (1995) procedure is designed for any score, including weighted
composites, scale scores and tests with polytomous items. It replaces
the actual test by an “effective test length” computed from the score
range and the reliability, and then fits a four-parameter beta binomial
model to the rescaled scores. For number-correct scores on dichotomous
items whose distribution the model fits, the Hanson and Brennan
procedure is preferable, because it uses the actual test length and
error model; the Livingston and Lewis procedure is the option when the
scores are not number-correct. Here both are computed, the second with
the reliability implied by the 4PB fit.

``` r

hb <- classify(fx4, cuts = 25)
hb
#> Classification consistency and accuracy, Hanson and Brennan (1990)
#> Model: 4PB beta(0.9905, 1.8) on [0.2192, 1], binomial errors; items = 40; 2 categories
#> Cut scores (observed score >= cut):
#>   cut  cut_int  true_cut
#>    25       25     0.625
#> 
#> Accuracy (rows: true category, columns: observed category)
#>       x1      x2      marg  
#> t1    0.6815  0.0541  0.7356
#> t2    0.0266  0.2378  0.2644
#> marg  0.7082  0.2918  1.0000
#> correct = 0.9193; false positive = 0.0541; false negative = 0.0266
#> 
#> Consistency (two parallel administrations)
#>       x1      x2      marg  
#> x1    0.6520  0.0561  0.7082
#> x2    0.0561  0.2357  0.2918
#> marg  0.7082  0.2918  1.0000
#> p = 0.8877; p chance = 0.5867; kappa = 0.7284; misclassification = 0.1123
ll <- classify_ll(rep(x$score, x$freq),
                  reliability = reliability(fx4)$raw$reliability,
                  cuts = 25, min = 0, max = 40)
round(rbind(HB = hb$overall[names(ll$overall)], LL = ll$overall), 3)
#>    accuracy false_positive false_negative consistency chance kappa
#> HB    0.919          0.054          0.027       0.888  0.587 0.728
#> LL    0.922          0.045          0.033       0.890  0.600 0.724
```

About 92% of the examinees are classified in the category of their true
score, and a parallel form would place about 89% in the same category.
The overall indices of the two procedures agree within .004 on accuracy,
consistency and kappa, but split the errors differently: the Hanson and
Brennan procedure attributes more of them to false positives.

The indices can also be computed conditionally, by observed score and by
true score (`conditional = TRUE`). Figure 3 shows them around the cut
score: the risk of misclassification is concentrated in a band of a few
points on each side of it.

``` r

hbc <- classify(fx4, cuts = 25, conditional = TRUE)
op <- par(mfrow = c(1, 2), mar = c(4.2, 4.2, 1, 0.8))
with(hbc$conditional$by_score, {
  plot(x, accuracy, type = "b", pch = 16, cex = 0.7, ylim = c(0, 1),
       col = "#0072B2", xlab = "Observed score", ylab = "Conditional index")
  lines(x, consistency, type = "b", pch = 1, cex = 0.7, lty = 2,
        col = "#D55E00")
})
abline(v = 24.5, lty = 3, col = "grey40")
legend("bottomleft", c("Accuracy", "Consistency"), pch = c(16, 1),
       lty = 1:2, col = c("#0072B2", "#D55E00"), bty = "n")
with(hbc$conditional$by_tau, {
  plot(tau, accuracy, type = "l", lwd = 2, ylim = c(0, 1), col = "#0072B2",
       xlab = expression(tau), ylab = "Conditional index")
  lines(tau, consistency, lty = 2, lwd = 2, col = "#D55E00")
})
abline(v = 25 / 40, lty = 3, col = "grey40")
```

![Two panels in which accuracy and consistency are close to one far from
the cut score and fall to a minimum near 25 points, or a true proportion
of .625.](act-math_files/figure-html/classify-curves-1.png)

Figure 3. Conditional classification accuracy and consistency for the
cut score 25, ACT Mathematics Form X, 4PB model. Left: by observed
score. Right: by true proportion-correct score; the dotted line marks
the cut.

``` r

par(op)
```

### Several cut scores

Standards-based tests usually report several performance levels, set by
a standard-setting procedure, rather than a single pass/fail decision.
Both procedures handle several cut scores: the Livingston and Lewis
procedure from the start, and the Hanson and Brennan procedure through
the extension of Lee, Hanson and Brennan (2002). With cuts at 15 and 25
points, for instance, the examinees are placed in three levels (say,
*below basic*, *basic* and *proficient*):

``` r

hb2 <- classify(fx4, cuts = c(15, 25), conditional = TRUE)
hb2
#> Classification consistency and accuracy, Hanson and Brennan (1990)
#> Model: 4PB beta(0.9905, 1.8) on [0.2192, 1], binomial errors; items = 40; 3 categories
#> Cut scores (observed score >= cut):
#>   cut  cut_int  true_cut
#>    15       15     0.375
#>    25       25     0.625
#> 
#> Accuracy (rows: true category, columns: observed category)
#>       x1      x2      x3      marg  
#> t1    0.2636  0.0704  0.0000  0.3340
#> t2    0.0463  0.3012  0.0540  0.4016
#> t3    0.0000  0.0266  0.2378  0.2644
#> marg  0.3099  0.3982  0.2918  1.0000
#> correct = 0.8026; false positive = 0.1245; false negative = 0.0729
#> 
#> Consistency (two parallel administrations)
#>       x1      x2      x3      marg  
#> x1    0.2289  0.0803  0.0008  0.3099
#> x2    0.0803  0.2626  0.0554  0.3982
#> x3    0.0008  0.0554  0.2357  0.2918
#> marg  0.3099  0.3982  0.2918  1.0000
#> p = 0.7272; p chance = 0.3398; kappa = 0.5868; misclassification = 0.2728
#> 
#> By cut score:
#>   cut  accuracy  false_positive  false_negative  consistency  chance   kappa
#>     1    0.8832         0.07043         0.04632       0.8380  0.5723  0.6212
#>     2    0.9193         0.05409         0.02663       0.8877  0.5867  0.7284
#> 
#> Conditional indices are in `$conditional` (by observed score and by true score).
ll2 <- classify_ll(rep(x$score, x$freq),
                   reliability = reliability(fx4)$raw$reliability,
                   cuts = c(15, 25), min = 0, max = 40)
round(rbind(HB = hb2$overall[names(ll2$overall)], LL = ll2$overall), 3)
#>    accuracy false_positive false_negative consistency chance kappa
#> HB    0.803          0.124          0.073       0.727   0.34 0.587
#> LL    0.806          0.103          0.091       0.728   0.34 0.588
```

With three levels the overall accuracy falls to about .80 and the
consistency to about .73: each additional cut adds a region where errors
are likely. The table *by cut score* shows that the lower cut (15) is
classified less consistently than the upper one, because more examinees
have true scores near it. Figure 4 shows the conditional indices, which
now dip at both cuts.

``` r

op <- par(mfrow = c(1, 2), mar = c(4.2, 4.2, 1, 0.8))
with(hb2$conditional$by_score, {
  plot(x, accuracy, type = "b", pch = 16, cex = 0.7, ylim = c(0, 1),
       col = "#0072B2", xlab = "Observed score", ylab = "Conditional index")
  lines(x, consistency, type = "b", pch = 1, cex = 0.7, lty = 2,
        col = "#D55E00")
})
abline(v = c(14.5, 24.5), lty = 3, col = "grey40")
legend("bottomleft", c("Accuracy", "Consistency"), pch = c(16, 1),
       lty = 1:2, col = c("#0072B2", "#D55E00"), bty = "n")
with(hb2$conditional$by_tau, {
  plot(tau, accuracy, type = "l", lwd = 2, ylim = c(0, 1), col = "#0072B2",
       xlab = expression(tau), ylab = "Conditional index")
  lines(tau, consistency, lty = 2, lwd = 2, col = "#D55E00")
})
abline(v = c(15, 25) / 40, lty = 3, col = "grey40")
```

![Two panels in which accuracy and consistency are close to one away
from the cut scores and dip to a minimum near each of the two
cuts.](act-math_files/figure-html/classify-multi-curves-1.png)

Figure 4. Conditional classification accuracy and consistency with two
cut scores (15 and 25), ACT Mathematics Form X, 4PB model. Left: by
observed score. Right: by true proportion-correct score; the dotted
lines mark the cuts.

``` r

par(op)
```

## Test length

How would a 60-item test behave?
[`lengthen()`](https://gempp.cl/strongtrue/reference/lengthen.md)
predicts the score distribution and the reliability of a test with the
same kind of items:

``` r

lengthen(fx4, n_new = 60)
#> Predicted test of 60 items (original: 40), Lord's k = 0
#> Observed scores: mean = 29.78, sd = 12.06
#> Reliability = 0.912 (original 0.8735; Spearman-Brown 0.912), SEM = 3.576
```

The predicted reliability, .912, is the Spearman-Brown value, and the
SEM of the longer test is 3.58 raw-score points (on a 60-point scale).

## References

Hanson, B. A. (1991). *Method of moments estimates for the
four-parameter beta compound binomial model and the calculation of
classification consistency indexes* (ACT Research Report 91-5). American
College Testing.

Hanson, B. A., & Brennan, R. L. (1990). An investigation of
classification consistency indexes estimated under alternative strong
true score models. *Journal of Educational Measurement, 27*, 345-359.

Keats, J. A., & Lord, F. M. (1962). A theoretical distribution for
mental test scores. *Psychometrika, 27*, 59-72.

Kolen, M. J., & Brennan, R. L. (2004). *Test equating, scaling, and
linking: Methods and practices* (2nd ed.). Springer.

Lee, W., Hanson, B. A., & Brennan, R. L. (2002). Estimating consistency
and accuracy indices for multiple classifications. *Applied
Psychological Measurement, 26*(4), 412-432.

Livingston, S. A., & Lewis, C. (1995). Estimating the consistency and
accuracy of classifications based on test scores. *Journal of
Educational Measurement, 32*, 179-197.

Lord, F. M. (1965). A strong true-score theory, with applications.
*Psychometrika, 30*, 239-270.

Self, S. G., & Liang, K.-Y. (1987). Asymptotic properties of maximum
likelihood estimators and likelihood ratio tests under nonstandard
conditions. *Journal of the American Statistical Association, 82*(398),
605-610. <https://doi.org/10.1080/01621459.1987.10478472>
