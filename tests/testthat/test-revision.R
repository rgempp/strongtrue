ext_m <- function() epqr[epqr$scale == "Extraversion" & epqr$sex == "M",
                         c("score", "freq")]

test_that("lord_check() quantifies negative probabilities", {
  f4 <- stst_fit(ext_m(), n_items = 23, model = "4PB")
  ch0 <- lord_check(f4)
  expect_s3_class(ch0, "stst_lord_check")
  expect_equal(ch0$neg_conditional, 0)
  expect_output(print(ch0), "binomial errors")
  d <- epqr[epqr$scale == "Lie" & epqr$sex == "F", c("score", "freq")]
  f <- stst_fit(d, n_items = 21, reliability = 0.78)
  ch <- lord_check(f)
  expect_lt(ch$neg_conditional, 0)
  expect_lt(ch$csem_change, 0.05)
  expect_true(any(grepl("lord_check", f$warnings)))
  # Extraversion (men): negligible, no note
  fe <- stst_fit(ext_m(), n_items = 23, reliability = 0.72)
  expect_false(any(grepl("lord_check", fe$warnings)))
  expect_gt(fe$lord_check$neg_conditional, -1e-3)
})

test_that("anova() flags boundary restrictions and gives a bootstrap p", {
  f2 <- stst_fit(ext_m(), n_items = 23, model = "2PB", method = "ml")
  f4 <- stst_fit(ext_m(), n_items = 23, model = "4PB", method = "ml")
  a <- anova(f2, f4)
  expect_true(any(grepl("boundary", attr(a, "heading"))))
  expect_null(a$`Pr(boot)`)
  skip_on_cran()
  ab <- anova(f2, f4, boot = 9, seed = 1)
  p <- ab$`Pr(boot)`[2]
  expect_true(p > 0 && p <= 1)
  expect_equal(ab$Chisq, a$Chisq)
})

test_that("profile_k() returns a profile with zero deviance at its maximum", {
  fm <- stst_fit(ext_m(), n_items = 23, reliability = 0.72, method = "ml")
  pk <- profile_k(fm, k = c(0, 1, 2))
  expect_s3_class(pk, "stst_profile_k")
  expect_equal(min(pk$deviance), 0)
  expect_equal(attr(pk, "k_fit"), fm$params[["k"]])
  # k = 0 is the 4PB ML fit
  f4 <- stst_fit(ext_m(), n_items = 23, model = "4PB", method = "ml")
  expect_equal(pk$logLik[1], f4$ml$loglik, tolerance = 1e-4)
  expect_error(profile_k(fm, k = -1))
})

test_that("true_score() raw_rmse combines posterior sd and bias", {
  fit <- stst_fit(ext_m(), n_items = 23, reliability = 0.72)
  ts <- true_score(fit, x = c(0, 12, 23))
  expect_equal(ts$raw_rmse, sqrt(ts$raw_sd^2 + (ts$x - ts$raw_mean)^2))
  expect_true(all(ts$raw_rmse >= ts$raw_sd))
})

test_that("persons bootstrap resamples the item matrix and KR-20", {
  set.seed(10)
  th <- rnorm(300)
  b <- seq(-1.5, 1.5, length.out = 12)
  m <- 1 * (outer(th, b, "-") > matrix(rlogis(300 * 12), 300))
  fit <- stst_fit(m)
  expect_false(is.null(fit$items))
  bt <- stst_boot(fit, R = 5, type = "persons", seed = 1,
                  statistic = function(f) c(kr20 = f$reliability$kr20,
                                            k = f$params[["k"]]))
  expect_equal(bt$n_ok, 5L)
  expect_gt(stats::sd(bt$replicates[, "kr20"]), 0)
  fq <- stst_fit(data.frame(score = 0:12, freq = fit$freq), n_items = 12,
                 reliability = 0.8)
  expect_error(stst_boot(fq, R = 2, type = "persons"), "item matrix")
})
