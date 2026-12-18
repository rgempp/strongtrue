# Conditional SEM and reliability: oracles are the RG Equate "Conditional
# s.e.m." and "Scale Score Moments" outputs of Gempp (2007), printed with 5-6
# decimals (fixtures/gempp2007_csem.csv, gempp2007_params.csv).

gp <- read.csv(fx("gempp2007_params.csv"), stringsAsFactors = FALSE)
gc <- read.csv(fx("gempp2007_csem.csv"), stringsAsFactors = FALSE)

test_that("conditional scale CSEM reproduces the RG Equate output (8 cases)", {
  mx <- c(E = 0, sd = 0, p = 0)
  for (i in seq_len(nrow(gp))) {
    r <- gp[i, ]
    fit <- gp_fit_case(i)
    o <- gc[gc$subscale == r$subscale & gc$sex == r$sex, ]
    z <- csem(fit, scale = gp_table_case(i), tau = o$true_prop_correct)
    expect_equal(nrow(z), nrow(o))
    d <- c(E = max(abs(z$expected_scale - o$expected_scale_score)),
           sd = max(abs(z$csem_scale - o$csem_scale)))
    # the 4th column is garbage where the CSEM is 0 (see README_validacion)
    pos <- o$csem_scale > 0
    d["p"] <- max(abs(z$prob_within[pos] - o$prob_pm1_interval[pos]))
    mx <- pmax(mx, d)
    expect_lt(max(d), 1e-5, label = paste(r$subscale, r$sex))
  }
  expect_lt(max(mx), 1e-5)
})

test_that("raw CSEM is Lord's two-term standard deviation", {
  fit <- gp_fit_case(1)
  n <- fit$n_items
  k <- fit$params[["k"]]
  tau <- c(0, 0.1, 0.37, 0.5, 0.9, 1)
  z <- csem(fit, tau = tau)
  expect_equal(z$csem_raw, sqrt((n - 2 * k) * tau * (1 - tau)))
  # against the moments of dcbinom2()
  for (t in c(0.1, 0.37, 0.9)) {
    p <- dcbinom2(0:n, n, t, k)
    expect_equal(sqrt(sum(p * (0:n - sum(p * 0:n))^2)),
                 csem(fit, tau = t)$csem_raw, tolerance = 1e-10)
  }
  # CSEM is 0 at tau = 0 and tau = 1
  expect_equal(z$csem_raw[c(1, 6)], c(0, 0))
  # default grid spans the limits of the true-score distribution
  g <- csem(fit)
  expect_equal(range(g$tau), unname(fit$params[c("l", "u")]))
})

test_that("with k = 0 CSEM is binomial and scale CSEM of a linear scale is linear", {
  d <- strongtrue::epqr
  d <- d[d$scale == "Extraversion" & d$sex == "M", c("score", "freq")]
  fit <- stst_fit(d, n_items = 23, model = "4PB")
  expect_equal(unname(fit$params["k"]), 0)
  tau <- c(0.05, 0.3, 0.6, 0.95)
  z <- csem(fit, scale = 10 + 2 * (0:23), tau = tau)
  expect_equal(z$csem_raw, sqrt(23 * tau * (1 - tau)))
  expect_equal(z$csem_scale, 2 * z$csem_raw, tolerance = 1e-10)
  expect_equal(z$expected_scale, 10 + 2 * 23 * tau, tolerance = 1e-10)
  # CSEM(0) = CSEM(n) = 0 for scale scores too
  e <- csem(fit, scale = (0:23)^1.5, tau = c(0, 1))
  expect_equal(e$csem_scale, c(0, 0))
})

test_that("CSEM conditional on the observed score is the posterior expectation", {
  fit <- gp_fit_case(1)
  n <- fit$n_items
  z <- csem(fit, at = "observed")
  expect_equal(z$x, 0:n)
  expect_equal(z$prob, unname(fit$fitted$prob))
  expect_true(all(z$csem_raw > 0))
  # the extreme scores have small, the middle scores large CSEM
  expect_gt(z$csem_raw[12], z$csem_raw[1])
  expect_gt(z$csem_raw[12], z$csem_raw[n + 1])
  # check x = 12 against direct numerical integration
  p <- fit$params
  k <- p[["k"]]
  lik <- function(t) dcbinom2(12, n, t, k)
  integ <- function(f) stats::integrate(
    function(t) vapply(t, f, 1) * dbeta4(t, p[["alpha"]], p[["beta"]],
                                         p[["l"]], p[["u"]]),
    p[["l"]], p[["u"]], rel.tol = 1e-10)$value
  den <- integ(lik)
  num <- integ(function(t) lik(t) * (n - 2 * k) * t * (1 - t))
  expect_equal(z$csem_raw[13], sqrt(num / den), tolerance = 1e-4)
  # scale version: linear scale gives the linear transform
  zs <- csem(fit, scale = 5 + 3 * (0:n), at = "observed")
  expect_equal(zs$csem_scale, 3 * z$csem_raw, tolerance = 1e-7)
})

test_that("conversion tables are validated", {
  fit <- gp_fit_case(1)
  expect_error(csem(fit, scale = data.frame(raw = 0:5, scale = 0:5)), "cover")
  expect_error(csem(fit, scale = 1:5), "scale")
  expect_error(csem(fit, scale = data.frame(x = 0:23, y = 0:23)), "raw")
  expect_error(csem(fit, tau = 1.5), "tau")
  expect_error(csem("a"), "stst_fit")
  tb <- gp_table_case(1)
  expect_equal(csem(fit, scale = tb, tau = 0.4),
               csem(fit, scale = tb$scale_score, tau = 0.4))
})

test_that("reliability: raw implied reliability is the ratio of variances", {
  for (i in c(1, 4, 7)) {
    fit <- gp_fit_case(i)
    rl <- reliability(fit)
    # identity Var(X) = E Var(X | tau) + Var(E(X | tau))
    expect_equal(rl$raw$var_model, fit$moments["sd", "fitted"]^2,
                 tolerance = 1e-8)
    expect_equal(rl$raw$reliability_model, rl$raw$var_true / rl$raw$var_model)
    # the reliability used for Lord's k (moment fit with the variance matched)
    expect_equal(rl$raw$reliability_model, gp$reliability_input[i],
                 tolerance = 1e-6)
    expect_equal(rl$raw$reliability_model, fit$reliability$implied,
                 tolerance = 1e-8)
    # raw SEM equals the mean conditional variance
    ru <- strongtrue:::.tau_rule(fit)
    cv <- (fit$n_items - 2 * fit$params[["k"]]) * ru$tau * (1 - ru$tau)
    expect_equal(rl$raw$sem, sqrt(sum(ru$w * cv)), tolerance = 1e-10)
  }
  out <- capture.output(print(reliability(gp_fit_case(1),
                                          scale = gp_table_case(1))))
  expect_true(any(grepl("Scale scores", out)))
})

test_that("scale SEM and reliability reproduce Gempp (2007) New Form", {
  d_sem <- d_rel <- numeric(nrow(gp))
  for (i in seq_len(nrow(gp))) {
    r <- gp[i, ]
    rl <- reliability(gp_fit_case(i), scale = gp_table_case(i))
    d_sem[i] <- abs(rl$scale$sem - r$scale_new_sem)
    d_rel[i] <- abs(rl$scale$reliability - r$scale_new_rel)
  }
  names(d_sem) <- names(d_rel) <- paste(gp$subscale, gp$sex)
  # printed with 6 decimals: 7 of 8 cases agree to ~1e-5
  other <- gp$subscale != "Psicoticismo" | gp$sex != "M"
  expect_lt(max(d_sem[other]), 1e-5)
  expect_lt(max(d_rel[other]), 1e-5)
  # Psychoticism (men): see the next test
  expect_lt(d_sem["Psicoticismo M"], 3e-4)
  expect_lt(d_rel["Psicoticismo M"], 3e-5)
  # the check file produced with a 20000-point midpoint rule (reference
  # values of the validation folder) agrees except where alpha < 1 is small
  ck <- read.csv(fx("scale_sem_check_gempp2007.csv"), stringsAsFactors = FALSE)
  for (i in seq_len(nrow(gp))) {
    rl <- reliability(gp_fit_case(i), scale = gp_table_case(i))
    j <- ck$subscale == gp$subscale[i] & ck$sex == gp$sex[i]
    tol <- if (other[i]) 1e-4 else 7e-3
    expect_lt(abs(rl$scale$sem - ck$recomputed_scale_sem[j]), tol)
  }
})

test_that("Psychoticism (men): the exact integral is not the 2007 value nor the midpoint rule", {
  # alpha = 0.427 < 1: the true-score density is unbounded at l. The scale
  # SEM^2 = integral of Var[s(X) | tau] g(tau) is computed (a) by the package
  # (Gauss-Jacobi for the beta itself: exact for the polynomial integrand),
  # (b) by stats::integrate after the substitution v = t^alpha, which removes
  # the singularity, and (c) by an equally spaced midpoint rule (the check
  # of the validation folder). (a) and (b) agree to ~1e-8: that is the
  # accurate value. The 2007 program (total density 0.999672 for the density
  # integral, a quadrature error of 3.3e-4) is 2.3e-4 below it, in line with
  # its own reported error; the midpoint rule with 20000 points converges
  # slowly (error ~ N^-alpha) and is 6e-3 ABOVE the exact value, so it,
  # and not the 2007 file, is the less accurate one.
  i <- which(gp$subscale == "Psicoticismo" & gp$sex == "M")
  fit <- gp_fit_case(i)
  tb <- gp_table_case(i)
  s <- tb$scale_score
  p <- fit$params
  n <- fit$n_items
  sem_pkg <- reliability(fit, scale = tb)$scale$sem
  f <- function(v) {
    t <- v^(1 / p[["alpha"]])
    tau <- p[["l"]] + (p[["u"]] - p[["l"]]) * t
    strongtrue:::.cond_scale(tau, n, p[["k"]], s)$V *
      (1 - t)^(p[["beta"]] - 1) / p[["alpha"]]
  }
  num <- stats::integrate(f, 0, 1, rel.tol = 1e-12, subdivisions = 2000L)$value
  sem_int <- sqrt(num / beta(p[["alpha"]], p[["beta"]]))
  expect_equal(sem_pkg, sem_int, tolerance = 1e-8)
  expect_abs(sem_pkg, gp$scale_new_sem[i], 3e-4)
  expect_lt(gp$scale_new_sem[i], sem_pkg)
  ck <- read.csv(fx("scale_sem_check_gempp2007.csv"), stringsAsFactors = FALSE)
  mid <- ck$recomputed_scale_sem[ck$subscale == "Psicoticismo" & ck$sex == "M"]
  expect_gt(mid - sem_pkg, 5e-3)
  expect_gt(abs(mid - sem_pkg), 10 * abs(gp$scale_new_sem[i] - sem_pkg))
})

test_that("reliability(var = 'model') and scale reliability identities", {
  fit <- gp_fit_case(2)
  tb <- gp_table_case(2)
  a <- reliability(fit, scale = tb)
  b <- reliability(fit, scale = tb, var = "model")
  expect_equal(a$scale$reliability, a$scale$reliability_observed)
  expect_equal(b$scale$reliability, b$scale$reliability_model)
  expect_equal(a$scale$sem, b$scale$sem)
  # Var(s) under the fitted marginal = error + true variance
  pr <- fit$fitted$prob
  s <- tb$scale_score
  vm <- sum(pr * s^2) - sum(pr * s)^2
  expect_equal(a$scale$var_model, vm, tolerance = 1e-8)
  # an identity conversion gives the raw SEM
  r2 <- reliability(fit, scale = 0:fit$n_items)
  expect_equal(r2$scale$sem, r2$raw$sem, tolerance = 1e-10)
  expect_equal(r2$scale$reliability_model, r2$raw$reliability_model,
               tolerance = 1e-10)
})

test_that("reliability and csem work for ML fits and the 2PB model", {
  d <- strongtrue::epqr
  d <- d[d$scale == "Neuroticism" & d$sex == "M", c("score", "freq")]
  f <- stst_fit(d, n_items = 24, model = "2PB", method = "ml")
  rl <- reliability(f)
  expect_equal(rl$raw$reliability_model, f$reliability$implied,
               tolerance = 1e-8)
  expect_equal(rl$raw$var_model, f$moments["sd", "fitted"]^2, tolerance = 1e-8)
  expect_true(all(is.finite(csem(f, at = "observed")$csem_raw)))
})

test_that("csem(se = 'boot') adds standard errors and percentile intervals", {
  d <- epqr[epqr$scale == "Extraversion" & epqr$sex == "M", c("score", "freq")]
  fit <- stst_fit(d, n_items = 23, reliability = 0.72)
  tab <- epqr_scale[epqr_scale$scale == "Extraversion" &
                    epqr_scale$sex == "M" & epqr_scale$form == "new", ]
  c0 <- csem(fit, scale = tab, at = "observed")
  cb <- csem(fit, scale = tab, at = "observed", se = "boot", R = 30, seed = 11)
  expect_equal(cb$csem_scale, c0$csem_scale)
  for (v in c("raw", "scale")) {
    se <- cb[[paste0("se_csem_", v)]]
    lo <- cb[[paste0("lower_csem_", v)]]
    up <- cb[[paste0("upper_csem_", v)]]
    expect_true(all(se >= 0))
    expect_true(all(lo <= up + 1e-12))
  }
  # interior scores have positive sampling variability
  expect_true(all(cb$se_csem_scale[5:18] > 0))
  expect_identical(attr(cb, "boot")$R, 30)
  # reproducible with a seed; at = "true" keeps the tau grid
  cb2 <- csem(fit, scale = tab, at = "observed", se = "boot", R = 30, seed = 11)
  expect_equal(cb$se_csem_scale, cb2$se_csem_scale)
  ct <- csem(fit, tau = c(0.3, 0.5, 0.7), se = "boot", R = 20, seed = 2)
  expect_equal(ct$tau, c(0.3, 0.5, 0.7))
  expect_true(all(c("se_csem_raw", "lower_csem_raw") %in% names(ct)))
  expect_error(csem(fit, se = "boot", R = 5, level = 2), "level")
})

test_that("csem() returns a stst_csem object with a plot method", {
  d <- epqr[epqr$scale == "Extraversion" & epqr$sex == "M", c("score", "freq")]
  fit <- stst_fit(d, n_items = 23, reliability = 0.72)
  tab <- epqr_scale[epqr_scale$scale == "Extraversion" &
                    epqr_scale$sex == "M" & epqr_scale$form == "new", ]
  z <- csem(fit, scale = tab)
  expect_s3_class(z, "stst_csem")
  expect_s3_class(z, "data.frame")
  expect_identical(attr(z, "at"), "true")
  pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_invisible(plot(z))
  expect_invisible(plot(z, metric = "raw"))
  zo <- csem(fit, scale = tab, at = "observed")
  expect_identical(attr(zo, "at"), "observed")
  expect_invisible(plot(zo, add = TRUE, col = "red"))
  expect_error(plot(csem(fit), metric = "scale"), "scale")
  cb <- csem(fit, at = "observed", se = "boot", R = 10, seed = 3)
  expect_s3_class(cb, "stst_csem")
  expect_invisible(plot(cb))
})
