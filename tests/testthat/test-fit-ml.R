# Maximum likelihood estimation ---------------------------------------------

epqr_case <- function(i) {
  cs <- attr(epqr, "cases")
  r <- cs[i, ]
  list(d = epqr[epqr$scale == r$scale & epqr$sex == r$sex, c("score", "freq")],
       n = r$n_items, rel = r$reliability)
}

test_that("ML converges on the eight EPQ-R cases and beats the moments", {
  skip_on_cran()  # slow (several ML fits); run locally and in CI
  for (i in 1:8) {
    cs <- epqr_case(i)
    fm <- stst_fit(cs$d, cs$n, reliability = cs$rel)
    fl <- stst_fit(cs$d, cs$n, method = "ml", reliability = cs$rel)
    expect_s3_class(fl, "stst_fit")
    expect_equal(fl$method, "ml")
    expect_identical(fl$ml$convergence, 0L)
    expect_gte(as.numeric(logLik(fl)), as.numeric(logLik(fm)) - 1e-6)
    # k is held at Lord's value, as for the moments
    expect_equal(fl$params[["k"]], fm$params[["k"]])
    expect_equal(sum(fl$fitted$prob), 1, tolerance = 1e-8)
    expect_true(fl$params[["l"]] >= 0 && fl$params[["l"]] < fl$params[["u"]] &&
                  fl$params[["u"]] <= 1)
  }
  # same model class, 4PB and 2PB, on one case
  cs <- epqr_case(5)
  for (mod in c("4PB", "2PB")) {
    fm <- stst_fit(cs$d, cs$n, model = mod)
    fl <- stst_fit(cs$d, cs$n, model = mod, method = "ml")
    expect_gte(as.numeric(logLik(fl)), as.numeric(logLik(fm)) - 1e-6)
  }
})

test_that("2PB ML equals an independent beta-binomial maximiser", {
  # closed-form beta-binomial likelihood, Nelder-Mead on (log a, log b)
  bb_ml <- function(freq, n) {
    x <- 0:n
    nll <- function(th) {
      a <- exp(th[1]); b <- exp(th[2])
      -sum(freq * (log(choose(n, x)) + log(beta(a + x, b + n - x)) -
                     log(beta(a, b))))
    }
    o <- optim(c(0, 0), nll, method = "Nelder-Mead",
               control = list(reltol = 1e-14, maxit = 5000))
    o <- optim(o$par, nll, method = "Nelder-Mead",
               control = list(reltol = 1e-14, maxit = 5000))
    list(par = exp(o$par), ll = -o$value, nll = nll, th = o$par)
  }
  for (i in c(1, 4, 7)) {
    cs <- epqr_case(i)
    f <- stst_fit(cs$d, cs$n, model = "2PB", method = "ml")
    ref <- bb_ml(f$freq, cs$n)
    expect_equal(unname(f$params[c("alpha", "beta")]), unname(ref$par),
                 tolerance = 1e-4)
    # log-likelihood differs from the independent one by the multinomial
    # constant only: both omit it here
    expect_equal(as.numeric(logLik(f)), ref$ll, tolerance = 1e-8)
    # standard errors against the Hessian of the independent likelihood,
    # delta method to alpha, beta
    H <- optimHess(ref$th, ref$nll, control = list(ndeps = c(1e-4, 1e-4)))
    se_ref <- sqrt(diag(diag(ref$par) %*% solve(H) %*% diag(ref$par)))
    expect_equal(unname(sqrt(diag(vcov(f)))), se_ref, tolerance = 1e-3)
  }
})

test_that("vcov is symmetric positive definite and confint is consistent", {
  cs <- epqr_case(1)  # interior solution
  f <- stst_fit(cs$d, cs$n, model = "4PB", method = "ml")
  expect_length(f$ml$boundary, 0L)
  V <- vcov(f)
  expect_equal(dim(V), c(4L, 4L))
  expect_equal(V, t(V), tolerance = 1e-10)
  expect_true(all(eigen(V, symmetric = TRUE)$values > 0))
  se <- sqrt(diag(V))
  ci <- confint(f)
  expect_equal(unname(ci[, 1]), unname(coef(f)[rownames(ci)] - qnorm(0.975) * se))
  expect_equal(unname(ci[, 2]), unname(coef(f)[rownames(ci)] + qnorm(0.975) * se))
  ci90 <- confint(f, level = 0.9, parm = "alpha")
  expect_lt(ci90[1, 2] - ci90[1, 1], ci[1, 2] - ci[1, 1])
  cl <- confint(f, log_shapes = TRUE)
  expect_true(all(cl[c("alpha", "beta"), 1] > 0))
  s <- summary(f)
  expect_equal(unname(s$coefficients$std.error[1:4]), unname(se))
  expect_output(print(s), "logLik")
  # also with fixed Lord's k: variance of the four free parameters only
  f2 <- stst_fit(cs$d, cs$n, method = "ml", reliability = cs$rel)
  expect_equal(rownames(vcov(f2)), c("alpha", "beta", "l", "u"))
  expect_equal(dim(vcov(f2, free_only = FALSE)), c(5L, 5L))
})

test_that("moment fits: vcov is NULL with a message, confint errors", {
  cs <- epqr_case(1)
  fm <- stst_fit(cs$d, cs$n, reliability = cs$rel)
  expect_message(v <- vcov(fm), "bootstrap")
  expect_null(v)
  expect_message(confint(fm, R = 5, seed = 1), "bootstrap")
})

test_that("boundary solutions are reported and refitted with the bound fixed", {
  skip_on_cran()  # slow (several ML fits); run locally and in CI
  cs <- epqr_case(2)  # lower limit at 0
  f <- stst_fit(cs$d, cs$n, model = "4PB", method = "ml")
  expect_identical(f$ml$boundary, "l")
  expect_equal(f$params[["l"]], 0)
  expect_equal(f$npar, 3L)
  expect_true(any(grepl("Boundary solution", f$warnings)))
  expect_false("l" %in% f$ml$free)
  expect_equal(rownames(vcov(f)), c("alpha", "beta", "u"))
  expect_true(is.na(summary(f)$coefficients["l", "std.error"]))
  # likelihood is that of the free-l optimum up to a tiny difference
  free <- stst_fit(cs$d, cs$n, model = "4PB", method = "ml",
                   control = list(boundary_tol = 1e-12))
  expect_lt(abs(as.numeric(logLik(free)) - as.numeric(logLik(f))), 0.01)
  # user-fixed bounds are respected
  g <- stst_fit(cs$d, cs$n, model = "4PB", method = "ml",
                bounds = c(0.05, NA))
  expect_equal(g$params[["l"]], 0.05)
  expect_equal(g$npar, 3L)
  g2 <- stst_fit(cs$d, cs$n, model = "4PB", method = "ml",
                 bounds = c(0.05, 0.95))
  expect_equal(unname(g2$params[c("l", "u")]), c(0.05, 0.95))
  expect_equal(g2$npar, 2L)
})

test_that("k = 'estimate' is estimated within bounds and counts as a parameter", {
  skip_on_cran()  # slow (several ML fits); run locally and in CI
  cs <- epqr_case(5)
  f <- stst_fit(cs$d, cs$n, method = "ml", k = "estimate",
                reliability = cs$rel, control = list(k_max = 8))
  expect_identical(f$ml$convergence, 0L)
  expect_true(f$params[["k"]] >= 0 && f$params[["k"]] <= f$ml$k_max)
  expect_true(f$npar == 5L || length(f$ml$boundary) > 0L)
  fl <- stst_fit(cs$d, cs$n, method = "ml", reliability = cs$rel)
  # a model with k free fits at least as well as the one with Lord's k
  expect_gte(as.numeric(logLik(f)), as.numeric(logLik(fl)) - 1e-6)
  # without a reliability a start is chosen anyway
  f0 <- stst_fit(cs$d, cs$n, method = "ml", k = "estimate")
  expect_identical(f0$ml$convergence, 0L)
  expect_error(stst_fit(cs$d, cs$n, k = "estimate", reliability = 0.7),
               "requires")
})

test_that("ML recovers known parameters with a large sample", {
  set.seed(101)
  pr <- dbetacbinom(30, 3, 2, 0.1, 0.9)
  freq <- as.vector(rmultinom(1, 50000, pr))
  d <- data.frame(score = 0:30, freq = freq)
  f <- stst_fit(d, 30, model = "4PB", method = "ml")
  expect_equal(unname(f$params[c("alpha", "beta", "l", "u")]),
               c(3, 2, 0.1, 0.9), tolerance = 0.12)
  # standard errors small and in the right range
  expect_true(all(sqrt(diag(vcov(f))) < c(1, 1, 0.1, 0.1)))
})

test_that("logLik, AIC, BIC, nobs work for both methods", {
  cs <- epqr_case(7)
  fm <- stst_fit(cs$d, cs$n, reliability = cs$rel)
  fl <- stst_fit(cs$d, cs$n, method = "ml", reliability = cs$rel)
  for (f in list(fm, fl)) {
    ll <- logLik(f)
    expect_s3_class(ll, "logLik")
    expect_equal(attr(ll, "nobs"), nobs(f))
    expect_equal(attr(ll, "df"), f$npar)
    expect_equal(AIC(f), -2 * as.numeric(ll) + 2 * f$npar)
    expect_equal(BIC(f), -2 * as.numeric(ll) + log(nobs(f)) * f$npar)
  }
  expect_equal(logLik(fm), logLik(fm), ignore_attr = TRUE)
  # logLik of the moment fit is the multinomial log-likelihood at its probs
  ok <- fm$freq > 0
  expect_equal(as.numeric(logLik(fm)),
               sum(fm$freq[ok] * log(fm$fitted$prob[ok])))
  expect_output(print(fl), "maximum likelihood")
  expect_equal(fl$gof$lr[["df"]], length(fl$freq) - 1 - fl$npar)
})

test_that("anova: LR tests for nested ML fits, information criteria otherwise", {
  skip_on_cran()  # slow (several ML fits); run locally and in CI
  cs <- epqr_case(1)
  f2 <- stst_fit(cs$d, cs$n, model = "2PB", method = "ml")
  f4 <- stst_fit(cs$d, cs$n, model = "4PB", method = "ml")
  a <- anova(f2, f4)
  expect_s3_class(a, "anova")
  expect_equal(a$Df[2], 2)
  expect_equal(a$Chisq[2], 2 * (as.numeric(logLik(f4)) - as.numeric(logLik(f2))))
  expect_equal(a$`Pr(>Chisq)`[2], pchisq(a$Chisq[2], 2, lower.tail = FALSE))
  expect_equal(a$AIC, c(AIC(f2), AIC(f4)))
  expect_equal(a$npar, c(2, 4))
  expect_output(print(a), "Chisq")
  # reversed order gives the same test
  b <- anova(f4, f2)
  expect_equal(b$Chisq[2], a$Chisq[2])
  # one limit fixed: 3 vs 4 parameters
  f3 <- stst_fit(cs$d, cs$n, model = "4PB", method = "ml", bounds = c(0, NA))
  a3 <- anova(f3, f4)
  expect_equal(a3$Df[2], f4$npar - f3$npar)
  # 4PB (k = 0) in 4PCB with k estimated: one degree of freedom (when k is
  # an interior estimate)
  fk <- suppressWarnings(
    stst_fit(cs$d, cs$n, model = "4PCB", method = "ml", k = "estimate",
             reliability = cs$rel, control = list(k_max = 50)))
  if (fk$npar == 5L) {
    expect_equal(anova(f4, fk)$Df[2], 1)
  }
  # not nested: Lord's k fixed vs k = 0 are both restrictions of the same
  # larger model but not of each other
  fl <- stst_fit(cs$d, cs$n, method = "ml", reliability = cs$rel)
  al <- suppressMessages(anova(f4, fl))
  expect_true(is.na(al$Chisq[2]))
  expect_match(attr(al, "heading")[3], "not nested")
  # moment fits: table only
  fm <- stst_fit(cs$d, cs$n, model = "4PB")
  am <- anova(fm, f4)
  expect_true(is.na(am$Chisq[2]))
  # different data are refused
  cs2 <- epqr_case(3)
  g <- stst_fit(cs2$d, cs2$n, model = "2PB", method = "ml")
  expect_error(anova(f2, g), "same data")
  expect_error(anova(f2), "at least two")
})

test_that("simulate: reproducible with a seed, state restored, right shape", {
  cs <- epqr_case(1)
  f <- stst_fit(cs$d, cs$n, model = "4PB", method = "ml")
  s1 <- simulate(f, nsim = 3, seed = 42)
  s2 <- simulate(f, nsim = 3, seed = 42)
  expect_identical(s1, s2)
  expect_equal(as.numeric(attr(s1, "seed")), 42)
  expect_equal(dim(s1), c(24L, 3L))
  expect_equal(unname(colSums(s1)), rep(nobs(f), 3))
  expect_equal(rownames(s1), as.character(0:23))
  expect_false(identical(s1, simulate(f, nsim = 3, seed = 43)))
  # seeds restore the global random-number state
  set.seed(7)
  a <- runif(1)
  set.seed(7)
  invisible(simulate(f, seed = 1))
  expect_equal(runif(1), a)
  # without a seed the stream advances
  set.seed(8)
  x1 <- simulate(f)
  x2 <- simulate(f)
  expect_false(identical(x1, x2))
  # scores and a different N; the simulated table can be refitted
  sc <- simulate(f, nsim = 2, seed = 5, N = 300, type = "scores")
  expect_equal(dim(sc), c(300L, 2L))
  expect_true(all(sc$sim_1 %in% 0:23))
  refit <- stst_fit(data.frame(score = 0:23, freq = s1$sim_1), 23,
                    model = "4PB", method = "ml")
  expect_s3_class(refit, "stst_fit")
  # moment fits can be simulated too; frequencies average to the model
  fm <- stst_fit(cs$d, cs$n, model = "2PB")
  big <- simulate(fm, nsim = 1, seed = 2, N = 1e6)
  expect_lt(max(abs(big$sim_1 / 1e6 - unname(fm$fitted$prob))), 0.002)
})

test_that("ml control and input checks", {
  cs <- epqr_case(1)
  expect_error(stst_fit(cs$d, cs$n, method = "ml", model = "2PB",
                        control = 3), "list")
  expect_warning(stst_fit(cs$d, cs$n, method = "ml", model = "2PB",
                          bounds = c(0, 1)), "ignored")
})
