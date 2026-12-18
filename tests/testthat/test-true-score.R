# Posterior of the true score, lengthening and bootstrap.

test_that("true_score: posterior summaries match independent numerical results", {
  fit <- gp_fit_case(1)
  n <- fit$n_items
  p <- fit$params
  k <- p[["k"]]
  # exact moments: Gauss-Jacobi for the prior (the integrand is polynomial)
  ru <- strongtrue:::.tau_rule(fit, 60L)
  ts <- true_score(fit, x = c(0, 7, 12, 23))
  for (j in seq_len(nrow(ts))) {
    x <- ts$x[j]
    # likelihood floored at 0, as documented
    w <- ru$w * pmax(vapply(ru$tau, function(t) dcbinom2(x, n, t, k), 1), 0)
    w <- w / sum(w)
    m <- sum(w * ru$tau)
    expect_abs(ts$tau_mean[j], m, 1e-4)
    expect_abs(ts$tau_sd[j], sqrt(sum(w * (ru$tau - m)^2)), 1e-4)
    # credible interval: posterior probability below the limits, by integration
    g <- function(t) vapply(t, function(tt) dcbinom2(x, n, tt, k), 1) *
      dbeta4(t, p[["alpha"]], p[["beta"]], p[["l"]], p[["u"]])
    den <- stats::integrate(g, p[["l"]], p[["u"]], rel.tol = 1e-11,
                            subdivisions = 5000L)$value
    pq <- function(q) stats::integrate(g, p[["l"]], q, rel.tol = 1e-11,
                                       subdivisions = 5000L)$value / den
    expect_abs(pq(ts$tau_lower[j]), 0.025, 1e-3)
    expect_abs(pq(ts$tau_upper[j]), 0.975, 1e-3)
  }
  expect_equal(ts$raw_mean, n * ts$tau_mean)
  expect_equal(ts$raw_sd, n * ts$tau_sd)
  expect_equal(attr(ts, "level"), 0.95)
  # a finer grid changes the results by little
  tf <- true_score(fit, x = c(0, 12), grid = 20000)
  expect_abs(tf$tau_mean, ts$tau_mean[c(1, 3)], 2e-4)
  expect_abs(tf$tau_lower, ts$tau_lower[c(1, 3)], 2e-4)
})

test_that("true_score: EAP is consistent with the prior and monotone", {
  for (i in c(1, 5)) {   # the second has alpha < 1 (singular density at l)
    fit <- gp_fit_case(i)
    ts <- true_score(fit)
    pr <- fit$fitted$prob
    # E[ E(tau | X) ] = E(tau) (law of total expectation)
    tm <- strongtrue:::.tau_moments(fit$params)
    expect_equal(sum(pr * ts$tau_mean), tm$mean, tolerance = 1e-4)
    # E[Var(tau|X)] + Var(E(tau|X)) = Var(tau)
    mu <- sum(pr * ts$tau_mean)
    tv <- sum(pr * ts$tau_sd^2) + sum(pr * (ts$tau_mean - mu)^2)
    expect_equal(tv, tm$var, tolerance = 5e-4)
    expect_true(all(diff(ts$tau_mean) > 0))
    expect_true(all(ts$tau_lower < ts$tau_mean & ts$tau_mean < ts$tau_upper))
    expect_true(all(ts$tau_lower >= fit$params[["l"]] - 1e-12 &
                      ts$tau_upper <= fit$params[["u"]] + 1e-12))
  }
})

test_that("true_score: levels, scale metric and predict()", {
  fit <- gp_fit_case(3)
  tb <- gp_table_case(3)
  a <- true_score(fit, x = c(4, 12), level = 0.8)
  b <- true_score(fit, x = c(4, 12), level = 0.95)
  expect_true(all(a$tau_upper - a$tau_lower < b$tau_upper - b$tau_lower))
  expect_equal(a$tau_mean, b$tau_mean)
  z <- true_score(fit, x = c(4, 12), scale = tb)
  expect_true(all(c("scale_mean", "scale_sd", "scale_lower", "scale_upper")
                  %in% names(z)))
  # the scale conversion is increasing here: the interval is the transform
  # of the true-score interval, E[s(X) | tau]
  s <- tb$scale_score
  tr <- function(t) csem(fit, scale = tb, tau = t)$expected_scale
  expect_equal(z$scale_lower, tr(z$tau_lower), tolerance = 5e-3)
  expect_equal(z$scale_upper, tr(z$tau_upper), tolerance = 5e-3)
  expect_true(all(z$scale_lower < z$scale_mean & z$scale_mean < z$scale_upper))
  # a linear scale gives the linear transform of the EAP and of the SD
  zl <- true_score(fit, x = 0:fit$n_items, scale = 100 + 20 * (0:fit$n_items))
  expect_equal(zl$scale_mean, 100 + 20 * fit$n_items * zl$tau_mean,
               tolerance = 1e-8)
  expect_equal(zl$scale_sd, 20 * zl$raw_sd, tolerance = 1e-8)
  # predict()
  expect_equal(predict(fit, newdata = c(4, 12)), true_score(fit, x = c(4, 12)))
  expect_equal(predict(fit, newdata = data.frame(score = c(4, 12))),
               true_score(fit, x = c(4, 12)))
  expect_equal(nrow(predict(fit)), fit$n_items + 1L)
  expect_error(true_score(fit, x = 99), "integer scores")
  expect_error(true_score(fit, x = 1.5), "integer scores")
  expect_error(true_score(fit, level = 1.2), "level")
})

test_that("true_score: negative two-term probabilities are floored", {
  fit <- gp_fit_case(8)   # Lie (women), k = 3.05
  pr <- dcbinom2(0:fit$n_items, fit$n_items, 0.02, fit$params[["k"]])
  # (no failure whatever the sign of the likelihood)
  ts <- true_score(fit)
  expect_true(all(is.finite(as.matrix(ts))))
})

test_that("lengthen: Spearman-Brown for the default k and a binomial error model", {
  for (i in c(1, 3, 8)) {
    fit <- gp_fit_case(i)
    n <- fit$n_items
    L <- lengthen(fit, n_new = 2 * n)
    expect_equal(L$k_new, 2 * fit$params[["k"]])
    expect_equal(L$reliability, L$reliability_sb, tolerance = 1e-12)
    expect_gt(L$reliability, L$reliability_original)
    expect_equal(sum(L$prob), 1, tolerance = 1e-10)
    expect_equal(length(L$prob), 2 * n + 1)
    expect_equal(L$mean, 2 * fit$moments["mean", "fitted"], tolerance = 1e-8)
    # model reliability of the new test from its own distribution
    tm <- strongtrue:::.tau_moments(fit$params)
    expect_equal(L$reliability, (2 * n)^2 * tm$var / L$sd^2, tolerance = 1e-8)
    # fixing k instead lowers the error variance reduction: not Spearman-Brown
    L2 <- lengthen(fit, n_new = 2 * n, k_new = fit$params[["k"]])
    if (fit$params[["k"]] > 0) expect_gt(abs(L2$reliability - L$reliability), 1e-4)
  }
  # k = 0 (4PB): Spearman-Brown exactly, for any length (also shortening)
  d <- strongtrue::epqr
  d <- d[d$scale == "Extraversion" & d$sex == "M", c("score", "freq")]
  fit <- stst_fit(d, n_items = 23, model = "4PB")
  for (m in c(10, 23, 46, 69)) {
    L <- lengthen(fit, m)
    expect_equal(L$k_new, 0)
    expect_equal(L$reliability, L$reliability_sb, tolerance = 1e-12)
  }
  # same length reproduces the fitted distribution
  L <- lengthen(fit, 23)
  expect_equal(unname(L$prob), unname(fit$fitted$prob), tolerance = 1e-12)
  expect_equal(L$reliability, reliability(fit)$raw$reliability_model,
               tolerance = 1e-12)
  expect_error(lengthen(fit, 1), "n_new")
  expect_error(lengthen(fit, 30, k_new = -1), "k_new")
  expect_output(print(L), "Predicted test")
})

test_that("stst_boot: parametric and nonparametric, reproducible, failures counted", {
  fit <- gp_fit_case(3)
  b1 <- stst_boot(fit, R = 12, seed = 1)
  b2 <- stst_boot(fit, R = 12, seed = 1)
  expect_s3_class(b1, "stst_boot")
  expect_equal(b1$replicates, b2$replicates)
  expect_equal(b1$n_ok + b1$n_failed, 12L)
  expect_equal(ncol(b1$replicates), 5L)
  expect_equal(b1$t0, coef(fit))
  expect_equal(b1$se, apply(b1$replicates, 2, sd))
  # seed does not disturb the global RNG
  set.seed(10); u1 <- runif(1)
  set.seed(10); invisible(stst_boot(fit, R = 3, seed = 5)); u2 <- runif(1)
  expect_equal(u1, u2)
  bn <- stst_boot(fit, R = 12, type = "nonparametric", seed = 2)
  expect_equal(bn$type, "nonparametric")
  expect_true(bn$n_ok > 0)
  ci <- confint(b1)
  expect_equal(colnames(ci), c("2.5 %", "97.5 %"))
  expect_true(all(ci[, 1] <= ci[, 2]))
  expect_equal(dim(vcov(b1)), c(5L, 5L))
  expect_output(print(b1), "Bootstrap")
  # custom statistic; failed refits are counted and dropped
  cnt <- 0
  st <- function(f) { cnt <<- cnt + 1; if (cnt %% 3 == 0) stop("fail"); coef(f)[["alpha"]] }
  bf <- stst_boot(fit, R = 9, seed = 3, statistic = st)
  expect_equal(bf$n_failed, 3L)
  expect_equal(nrow(bf$replicates), 6L)
  # the bootstrap distribution of a functional of the fit
  br <- stst_boot(fit, R = 8, seed = 4, statistic = function(f)
    c(rel = reliability(f)$raw$reliability_model))
  expect_equal(colnames(br$replicates), "rel")
  expect_equal(unname(br$t0), 0.87, tolerance = 1e-6)
})

test_that("stst_boot: replicates use the specification of the fit", {
  d <- strongtrue::epqr
  d <- d[d$scale == "Extraversion" & d$sex == "M", c("score", "freq")]
  f <- stst_fit(d, n_items = 23, model = "4PCB", reliability = 0.72,
                bounds = c(0.1, NA))
  b <- stst_boot(f, R = 6, seed = 1)
  expect_equal(unname(b$replicates[, "l"]), rep(0.1, b$n_ok))
  f0 <- stst_fit(d, n_items = 23, model = "4PCB", k = 0.5)
  b0 <- stst_boot(f0, R = 4, seed = 1)
  expect_equal(unname(b0$replicates[, "k"]), rep(0.5, b0$n_ok))
  f2 <- stst_fit(d, n_items = 23, model = "2PB")
  b2 <- stst_boot(f2, R = 4, seed = 1)
  expect_equal(unname(b2$replicates[, "l"]), rep(0, b2$n_ok))
  expect_equal(unname(b2$replicates[, "u"]), rep(1, b2$n_ok))
})

test_that("stst_boot: ML fits and confint(method = 'boot')", {
  d <- strongtrue::epqr
  d <- d[d$scale == "Extraversion" & d$sex == "M", c("score", "freq")]
  fm <- stst_fit(d, n_items = 23, model = "2PB", method = "ml")
  b <- stst_boot(fm, R = 6, seed = 7)
  expect_gt(b$n_ok, 3)
  # the bootstrap SE of alpha is of the order of the Wald SE
  expect_lt(abs(log(b$se[["alpha"]] / sqrt(vcov(fm)["alpha", "alpha"]))), log(3))
  ci <- confint(fm, method = "boot", boot = b, parm = "alpha")
  expect_equal(rownames(ci), "alpha")
  expect_equal(confint(fm, method = "wald"), confint(fm))
})

test_that("confint for moment fits uses the bootstrap", {
  fm <- gp_fit_case(3)
  expect_message(ci <- confint(fm, R = 8, seed = 1), "bootstrap")
  expect_equal(colnames(ci), c("2.5 %", "97.5 %"))
  expect_true("alpha" %in% rownames(ci))
  expect_error(confint(fm, method = "wald"), "boot")
  ci2 <- confint(fm, method = "boot", R = 8, seed = 1, parm = c("alpha", "beta"))
  expect_equal(ci2, ci[c("alpha", "beta"), , drop = FALSE])
  expect_equal(unname(ci2[, 1]) <= unname(ci2[, 2]), c(TRUE, TRUE))
  expect_message(v <- vcov(fm), "stst_boot")
  expect_null(v)
})
