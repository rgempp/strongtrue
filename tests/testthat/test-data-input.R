test_that("item matrix, total scores and frequency table agree", {
  set.seed(10)
  K <- 12
  b <- seq(-1.5, 1.5, length.out = K)
  th <- rnorm(200)
  m <- matrix(rbinom(200 * K, 1, plogis(outer(th, b, "-"))), 200, K)
  tot <- rowSums(m)
  d1 <- strongtrue:::.stst_data(m)
  d2 <- strongtrue:::.stst_data(tot, n_items = K)
  d3 <- strongtrue:::.stst_data(table(tot), n_items = K)
  d4 <- strongtrue:::.stst_data(data.frame(score = 0:K, freq = d2$freq), K)
  expect_equal(d1$freq, d2$freq)
  expect_equal(d1$freq, d3$freq)
  expect_equal(d1$freq, d4$freq)
  expect_equal(d1$N, 200)
  expect_equal(d1$moments$mean, mean(tot))
  expect_equal(d1$moments$var, mean((tot - mean(tot))^2))
  expect_equal(d1$moments$skew, mean((tot - mean(tot))^3) / d1$moments$var^1.5)
  expect_equal(d1$moments$kurt, mean((tot - mean(tot))^4) / d1$moments$var^2)
})

test_that("KR-20 and KR-21 match the textbook formulas", {
  set.seed(11)
  K <- 10
  m <- matrix(rbinom(300 * K, 1, rep(seq(0.3, 0.8, length.out = K), each = 300)),
              300, K)
  m[, 2:K] <- ifelse(runif(300 * (K - 1)) < 0.5, m[, 1], m[, 2:K])
  d <- strongtrue:::.stst_data(as.data.frame(m))
  tot <- rowSums(m)
  v <- var(tot)
  kr20 <- K / (K - 1) * (1 - sum(apply(m, 2, var)) / v)
  kr21 <- K / (K - 1) * (1 - mean(tot) * (K - mean(tot)) / (K * v * (299 / 300)))
  expect_equal(d$kr20, kr20)
  expect_equal(d$kr21, kr21)
  expect_gte(d$kr20, d$kr21)
})

test_that("invalid input is rejected", {
  expect_error(strongtrue:::.stst_data(c(1, 2, 3)), "n_items")
  expect_error(strongtrue:::.stst_data(c(1, 2, 30), n_items = 10), "0:n_items")
  expect_error(strongtrue:::.stst_data(matrix(c(0, 1, 2, 1), 2)), "0/1")
  expect_error(strongtrue:::.stst_data("a"), "must be")
})
