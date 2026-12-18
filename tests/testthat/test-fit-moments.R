# Oracles: Gempp (2007) "New Form" output and Equating Recipes runs (see
# fixtures/); the oracle values are printed with 5-6 decimals, hence the
# tolerances below.


# Absolute-difference comparison (the oracle files print a fixed number of
# decimals, so absolute tolerances are the natural scale).
expect_abs <- function(object, expected, tolerance = 1e-8, info = NULL) {
  testthat::expect_lt(max(abs(as.numeric(object) - as.numeric(expected))),
                      tolerance, label = info)
}

fx <- function(f) testthat::test_path("fixtures", f)
gp <- read.csv(fx("gempp2007_params.csv"), stringsAsFactors = FALSE)
gd <- read.csv(fx("gempp2007_dist.csv"), stringsAsFactors = FALSE)
ep <- read.csv(fx("er_params.csv"), stringsAsFactors = FALSE)

epqr_scale <- c(Extraversion = "Extraversion", Neuroticismo = "Neuroticism",
                Psicoticismo = "Psychoticism", Veracidad = "Lie")

fit_case <- function(i, model = "4PCB") {
  r <- gp[i, ]
  d <- strongtrue::epqr
  d <- d[d$scale == epqr_scale[[r$subscale]] & d$sex == r$sex, ]
  stst_fit(d[, c("score", "freq")], n_items = r$n_items, model = model,
           reliability = r$reliability_input)
}

test_that("Gempp (2007) New Form parameters, k and rule are reproduced", {
  mx <- 0
  for (i in seq_len(nrow(gp))) {
    r <- gp[i, ]
    fit <- fit_case(i)
    exp_p <- unlist(r[c("alpha", "beta", "lower", "upper", "lord_k")])
    got <- fit$params[c("alpha", "beta", "l", "u", "k")]
    mx <- max(mx, abs(got - exp_p))
    expect_equal(unname(got), unname(exp_p), tolerance = 1e-4,
                 info = paste(r$subscale, r$sex))
    expect_abs(unname(fit$params["k"]), r$lord_k, tolerance = 1e-5)
    expect_identical(fit$fit_rule$moments_fit, as.integer(r$moments_fit))
    expect_equal(fit$N, r$N)
  }
  expect_lt(mx, 1e-5)
})

test_that("Gempp (2007) raw, fitted and true moments are reproduced", {
  for (i in seq_len(nrow(gp))) {
    r <- gp[i, ]
    fit <- fit_case(i)
    for (col in c("raw", "fitted", "true")) {
      exp_m <- unlist(r[paste0(col, c("_mean", "_sd", "_skew", "_kurt"))])
      expect_abs(unname(fit$moments[, col]), unname(exp_m),
                   tolerance = 1e-5,
                   info = paste(r$subscale, r$sex, col))
    }
  }
})

test_that("Gempp (2007) fitted distributions and chi-squares are reproduced", {
  for (i in seq_len(nrow(gp))) {
    r <- gp[i, ]
    fit <- fit_case(i)
    o <- gd[gd$subscale == r$subscale & gd$sex == r$sex, ]
    expect_abs(unname(fitted(fit)), o$fitted, tolerance = 1e-5)
    expect_equal(unname(fit$freq), o$obs)
    expect_abs(unname(fit$gof$lr["chisq"]), r$chisq_lr, tolerance = 1e-4)
    expect_abs(unname(fit$gof$pearson["chisq"]), r$chisq_pearson,
                 tolerance = 1e-4)
    expect_equal(unname(fit$gof$lr["df"]), r$chisq_lr_df)
    expect_equal(unname(fit$gof$pearson["df"]), r$chisq_pearson_df)
  }
})

test_that("lord_k matches the oracle k", {
  for (i in seq_len(nrow(gp))) {
    r <- gp[i, ]
    k <- lord_k(r$raw_mean, r$raw_sd^2, r$n_items, r$reliability_input)
    expect_abs(k, r$lord_k, tolerance = 1e-5)
  }
  expect_equal(lord_k(10, 20, 30, 0.1), 0)           # negative -> 0
  expect_lt(lord_k(10, 20, 30, 0.1, truncate = FALSE), 0)
})

test_that("Equating Recipes 2PB/4PB runs on the EPQ-R data are reproduced", {
  for (i in seq_len(nrow(gp))) {
    for (mod in c("4PB", "2PB")) {
      r <- gp[i, ]
      lab <- sprintf("G2007_%s_%s_%s", r$subscale, r$sex, mod)
      e <- ep[ep$label == lab, ]
      fit <- fit_case(i, mod)
      expect_equal(unname(fit$params[c("alpha", "beta", "l", "u")]),
                   unname(unlist(e[c("alpha", "beta", "lower", "upper")])),
                   tolerance = 1e-6, info = lab)
      expect_equal(fit$fit_rule$moments_fit, e$moments_fit, info = lab)
    }
  }
})

test_that("identities: k = 0 is binomial; bounds (0, 1) in 4PB equal 2PB", {
  d <- epqr[epqr$scale == "Extraversion" & epqr$sex == "M", c("score", "freq")]
  expect_equal(unname(dbetacbinom(10, 2, 3, 0.1, 0.9, k = 0)),
               unname(dbetacbinom(10, 2, 3, 0.1, 0.9, k = 0,
                                  method = "quadrature")), tolerance = 1e-8)
  f2 <- stst_fit(d, 23, model = "2PB")
  f4 <- suppressWarnings(stst_fit(d, 23, model = "4PB", bounds = c(0, 1)))
  expect_equal(f4$params, f2$params)
  expect_equal(f4$fitted$prob, f2$fitted$prob)
  expect_equal(unname(f2$params[c("l", "u", "k")]), c(0, 1, 0))
  # 4PCB with k = 0 is 4PB
  fa <- stst_fit(d, 23, model = "4PCB", k = 0)
  fb <- stst_fit(d, 23, model = "4PB")
  expect_equal(fa$params, fb$params)
  # fitted probabilities of the 4PB model are binomial mixtures
  p <- fb$params
  integrand <- function(t, i) dbinom(i, 23, t) * dbeta4(t, p[["alpha"]],
                                 p[["beta"]], p[["l"]], p[["u"]])
  pi5 <- integrate(integrand, p[["l"]], p[["u"]], i = 5,
                   rel.tol = 1e-10)$value
  expect_equal(unname(fb$fitted$prob[6]), pi5, tolerance = 1e-6)
})

test_that("exact and quadrature marginals agree for smooth densities", {
  for (k in c(0, 1.3)) {
    e <- dbetacbinom(25, 3, 2.5, 0.1, 0.95, k)
    q <- dbetacbinom(25, 3, 2.5, 0.1, 0.95, k, method = "quadrature",
                     nodes = 300)
    expect_equal(e, q, tolerance = 1e-9)
    expect_equal(sum(e), 1)
  }
})

test_that("true-score moments are recovered from model moments", {
  # Moments of X implied by a known (alpha, beta, l, u, k) must give back
  # the true-score moments through the recursion.
  K <- 30; k <- 1.1
  p <- dbetacbinom(K, 4, 3, 0.1, 0.9, k)
  fact <- vapply(1:4, function(i) sum(p * vapply(0:K, function(v)
    prod(v - seq_len(i) + 1), 1)), 1)
  tm <- strongtrue:::.true_moments(fact, K, k)
  a <- 4; b <- 3; l <- 0.1; u <- 0.9
  mu <- l + (u - l) * a / (a + b)
  v <- (u - l)^2 * a * b / ((a + b)^2 * (a + b + 1))
  expect_equal(tm$mean, mu, tolerance = 1e-10)
  expect_equal(tm$var, v, tolerance = 1e-10)
  fit <- strongtrue:::.fit_true_dist(tm)
  expect_equal(c(fit$alpha, fit$beta, fit$l, fit$u), c(a, b, l, u),
               tolerance = 1e-6)
  expect_equal(fit$moments_fit, 4L)
})

test_that("fallback to 3 moments with a fixed limit is reported", {
  d <- epqr[epqr$scale == "Extraversion" & epqr$sex == "F", c("score", "freq")]
  f <- suppressWarnings(stst_fit(d, 23, reliability = 0.74))
  expect_equal(f$fit_rule$moments_fit, 3L)
  expect_match(f$fit_rule$rule, "l = 0")
  expect_true(any(grepl("not admissible", f$warnings)))
  fb <- stst_fit(d, 23, reliability = 0.74, bounds = c(0.05, NA))
  expect_equal(fb$params[["l"]], 0.05)
  expect_equal(fb$fit_rule$moments_fit, 3L)
})

test_that("input validation", {
  d <- epqr[epqr$scale == "Extraversion" & epqr$sex == "M", c("score", "freq")]
  expect_error(stst_fit(d, 23), "reliability")
  expect_error(stst_fit(d, 23, k = "estimate", reliability = 0.7),
               "requires `method = \"ml\"`")
  expect_error(stst_fit(d, 23, reliability = 1.2), "in \\(0, 1\\)")
  expect_error(stst_fit(d, 23, k = -1), "non-negative")
  # item matrix: KR-20 is used by default
  set.seed(3)
  th <- rnorm(400)
  m <- matrix(rbinom(400 * 15, 1, plogis(outer(th, seq(-1, 1, length.out = 15), "-"))), 400, 15)
  f <- stst_fit(m)
  expect_equal(f$reliability$input, f$reliability$kr20)
  expect_equal(f$n_items, 15L)
})

test_that("S3 methods work", {
  d <- epqr[epqr$scale == "Lie" & epqr$sex == "M", c("score", "freq")]
  fit <- stst_fit(d, 21, reliability = 0.78)
  expect_s3_class(fit, "stst_fit")
  expect_output(print(fit), "4PCB")
  s <- summary(fit)
  expect_s3_class(s, "summary.stst_fit")
  expect_output(print(s), "Goodness of fit")
  expect_named(coef(fit), c("alpha", "beta", "l", "u", "k"))
  expect_length(fitted(fit), 22)
  expect_equal(nobs(fit), 798)
  expect_equal(sum(residuals(fit, "response")), 0, tolerance = 1e-8)
  expect_length(residuals(fit, "deviance"), 22)
  pdf(NULL)
  on.exit(dev.off())
  expect_silent(plot(fit))
  expect_silent(plot(fit, which = 2))
})
