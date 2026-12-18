test_that("beta4 reduces to beta on [0, 1]", {
  x <- seq(0.05, 0.95, by = 0.1)
  expect_equal(dbeta4(x, 2, 3), dbeta(x, 2, 3))
  expect_equal(pbeta4(x, 2, 3), pbeta(x, 2, 3))
})

test_that("qbeta4 inverts pbeta4", {
  p <- c(0.1, 0.5, 0.9)
  expect_equal(pbeta4(qbeta4(p, 2, 5, 0.2, 0.9), 2, 5, 0.2, 0.9), p)
})

test_that("Lord two-term approximation keeps the binomial mean", {
  n <- 20; tau <- 0.6; k <- 1.5
  p <- dcbinom2(0:n, n, tau, k)
  expect_equal(sum(p), 1)
  expect_equal(sum((0:n) * p), n * tau)
  expect_equal(sum((0:n)^2 * p) - (n * tau)^2, (n - 2 * k) * tau * (1 - tau))
})

test_that("k = 0 gives the binomial", {
  expect_equal(dcbinom2(0:10, 10, 0.3, 0), dbinom(0:10, 10, 0.3))
})

test_that("beta binomial with l = 0, u = 1 matches the closed form", {
  n <- 15; a <- 2.5; b <- 4
  x <- 0:n
  closed <- choose(n, x) * beta(x + a, n - x + b) / beta(a, b)
  expect_equal(unname(dbetacbinom(n, a, b)), closed, tolerance = 1e-8)
})

test_that("marginal distribution sums to one", {
  expect_equal(sum(dbetacbinom(30, 3, 2, 0.15, 0.95, k = 2)), 1,
               tolerance = 1e-10)
})
