# Classification consistency and accuracy.

cuts_of <- function(fit) c(round(fit$n_items * 0.4), round(fit$n_items * 0.7))

test_that("classify: tables are proper probability distributions", {
  for (i in c(1, 5)) {   # k > 0; the second has alpha < 1
    fit <- gp_fit_case(i)
    p <- fit$params
    cl <- classify(fit, cuts_of(fit))
    A <- cl$accuracy$table
    S <- cl$consistency$table
    expect_equal(sum(A), 1, tolerance = 1e-12)
    expect_equal(sum(S), 1, tolerance = 1e-12)
    expect_equal(S, t(S), tolerance = 1e-14)                 # symmetry
    expect_equal(unname(colSums(A)), unname(cl$accuracy$observed_marginal),
                 tolerance = 1e-12)
    expect_equal(unname(rowSums(S)), unname(cl$accuracy$observed_marginal),
                 tolerance = 1e-12)
    # true marginal: beta distribution function at the true cuts
    tc <- cl$cuts$true_cut
    expect_equal(unname(cl$accuracy$true_marginal),
                 diff(c(0, pbeta4(tc, p[["alpha"]], p[["beta"]], p[["l"]],
                                  p[["u"]]), 1)), tolerance = 1e-10)
    # observed marginals from the exact marginal distribution of the scores
    pr <- dbetacbinom(fit$n_items, p[["alpha"]], p[["beta"]], p[["l"]],
                      p[["u"]], p[["k"]])
    ci <- cl$cuts$cut_int
    expect_equal(unname(cl$accuracy$observed_marginal),
                 as.vector(tapply(pr, findInterval(0:fit$n_items, ci) + 1L,
                                  sum)), tolerance = 1e-7)
    # kappa and the indices from the tables
    expect_equal(cl$consistency$p, sum(diag(S)))
    expect_equal(cl$consistency$chance, sum(cl$accuracy$observed_marginal^2))
    expect_equal(cl$consistency$kappa,
                 (cl$consistency$p - cl$consistency$chance) /
                   (1 - cl$consistency$chance))
    expect_equal(cl$accuracy$correct + cl$accuracy$false_positive +
                   cl$accuracy$false_negative, 1, tolerance = 1e-12)
    expect_equal(cl$accuracy$false_positive, sum(A[upper.tri(A)]))
    expect_lt(cl$consistency$p, cl$accuracy$correct + 1e-12)
    expect_equal(cl$overall[["consistency"]], cl$consistency$p)
  }
})

test_that("classify: cells agree with direct numerical integration", {
  for (i in c(1, 5)) {
    fit <- gp_fit_case(i)
    n <- fit$n_items
    p <- fit$params
    cuts <- cuts_of(fit)
    cl <- classify(fit, cuts)
    dens <- function(t) dbeta4(t, p[["alpha"]], p[["beta"]], p[["l"]], p[["u"]])
    for (cell in list(c(2, 3), c(1, 2), c(3, 1))) {
      xs <- list(0:(cuts[1] - 1), cuts[1]:(cuts[2] - 1), cuts[2]:n)[[cell[2]]]
      tb <- c(0, cuts / n, 1)
      lo <- max(tb[cell[1]], p[["l"]])
      hi <- min(tb[cell[1] + 1], p[["u"]])
      f <- function(t) rowSums(strongtrue:::.cb2_mat(n, t, p[["k"]])[, xs + 1L,
                                                                      drop = FALSE]) * dens(t)
      v <- if (hi > lo) stats::integrate(f, lo, hi, rel.tol = 1e-12,
                                         subdivisions = 10000L)$value else 0
      expect_equal(cl$accuracy$table[cell[1], cell[2]], v, tolerance = 1e-9,
                   info = paste(i, cell[1], cell[2]))
    }
    # consistency cell
    xi <- 0:(cuts[1] - 1)
    xj <- cuts[1]:(cuts[2] - 1)
    g <- function(t) {
      P <- strongtrue:::.cb2_mat(n, t, p[["k"]])
      rowSums(P[, xi + 1L, drop = FALSE]) * rowSums(P[, xj + 1L, drop = FALSE]) *
        dens(t)
    }
    v <- stats::integrate(g, p[["l"]], p[["u"]], rel.tol = 1e-12,
                          subdivisions = 10000L)$value
    expect_equal(cl$consistency$table[1, 2], v, tolerance = 1e-9)
  }
})

test_that("classify: regression values (EPQ-R)", {
  cl <- classify(gp_fit_case(1), cuts_of(gp_fit_case(1)))
  expect_equal(unname(cl$overall),
               c(0.75887006644, 0.14551114273, 0.09561879083, 0.67595043254,
                 0.42160881506, 0.43973978876), tolerance = 1e-8)
  cl <- classify(gp_fit_case(5), cuts_of(gp_fit_case(5)))
  expect_equal(unname(cl$overall),
               c(0.93529149736, 0.04500858648, 0.01969991616, 0.90876316917,
                 0.76101788380, 0.61822737081), tolerance = 1e-8)
})

test_that("classify: degenerate and dichotomised cases", {
  fit <- gp_fit_case(1)
  n <- fit$n_items
  # a cut at 0 classifies everybody in the upper category
  z <- classify(fit, 0)
  expect_equal(z$accuracy$correct, 1)
  expect_equal(z$consistency$p, 1)
  expect_true(is.na(z$consistency$kappa))
  expect_equal(unname(z$accuracy$observed_marginal), c(0, 1))
  # a cut above all scores that fit mass is practically unreachable
  z1 <- classify(fit, n)
  expect_lt(z1$accuracy$observed_marginal[["x2"]], 0.05)
  # one cut: by_cut equals the overall indices
  one <- classify(fit, 12)
  expect_equal(unname(unlist(one$by_cut[1, -1])), unname(one$overall))
  # with two cuts, by_cut dichotomises: each row is a one-cut classification
  two <- classify(fit, c(8, 15), true_cuts = c(8, 15) / n)
  for (j in 1:2) {
    o <- classify(fit, c(8, 15)[j])
    expect_equal(unname(unlist(two$by_cut[j, -1])), unname(o$overall),
                 tolerance = 1e-10)
  }
  # metric = "proportion" and explicit true cuts
  expect_equal(classify(fit, 12 / n, metric = "proportion")$overall,
               one$overall, tolerance = 1e-12)
  tcl <- classify(fit, 12, true_cuts = 0.4)
  expect_equal(tcl$cuts$true_cut, 0.4)
  expect_false(isTRUE(all.equal(tcl$overall, one$overall)))
  # a lower true cut: fewer false positives, more false negatives
  expect_lt(tcl$accuracy$false_positive, one$accuracy$false_positive)
  expect_gt(tcl$accuracy$false_negative, one$accuracy$false_negative)
})

test_that("classify: bad input is rejected", {
  fit <- gp_fit_case(1)
  expect_error(classify(1, 10), "stst_fit")
  expect_error(classify(fit, c(15, 10)), "increasing")
  expect_error(classify(fit, 100), "between 0")
  expect_error(classify(fit, c(10.2, 10.7)), "different integer")
  expect_error(classify(fit, 10, true_cuts = c(0.2, 0.5)), "true_cuts")
  expect_error(classify(fit, NA_real_), "finite")
})

test_that("classify: conditional indices agree with the marginal ones", {
  for (i in c(1, 5)) {
    fit <- gp_fit_case(i)
    n <- fit$n_items
    p <- fit$params
    cuts <- cuts_of(fit)
    cl <- classify(fit, cuts, conditional = TRUE)
    bs <- cl$conditional$by_score
    expect_equal(sum(bs$prob), 1, tolerance = 1e-12)
    # conditional indices floor negative two-term probabilities at zero,
    # so the marginal identities hold up to that (tiny) truncation
    expect_equal(sum(bs$prob * bs$accuracy), cl$accuracy$correct,
                 tolerance = 1e-6)
    expect_equal(sum(bs$prob * bs$consistency), cl$consistency$p,
                 tolerance = 1e-6)
    pc <- as.matrix(bs[, c("post_t1", "post_t2", "post_t3")])
    expect_equal(unname(rowSums(pc)), rep(1, n + 1L), tolerance = 1e-8)
    expect_equal(unname(colSums(pc * bs$prob)),
                 unname(cl$accuracy$true_marginal), tolerance = 1e-6)
    # posterior from the independent prior-atom representation of true_score()
    at <- strongtrue:::.post_atoms(fit, 6000L)
    W <- strongtrue:::.post_weights(at, 0:n)
    tcat <- findInterval(at$tau, cl$cuts$true_cut) + 1L
    for (j in 1:3) {
      expect_lt(max(abs(colSums(W * (tcat == j)) - pc[, j])), 5e-3)
    }
    # consistency and accuracy by true score integrate to the marginal ones:
    # exact Gauss-Jacobi nodes for the polynomial consistency ...
    ru <- strongtrue:::.tau_rule(fit)
    bt <- classify(fit, cuts, conditional = TRUE, tau = ru$tau)$conditional$by_tau
    expect_equal(sum(ru$w * bt$consistency), cl$consistency$p, tolerance = 1e-10)
    # ... and prior quantiles for the (piecewise polynomial) accuracy
    M <- 20000L
    tq <- qbeta4((seq_len(M) - 0.5) / M, p[["alpha"]], p[["beta"]], p[["l"]],
                 p[["u"]])
    bq <- classify(fit, cuts, conditional = TRUE, tau = tq)$conditional$by_tau
    expect_equal(mean(bq$accuracy), cl$accuracy$correct, tolerance = 1e-4)
    expect_equal(mean(bq$consistency), cl$consistency$p, tolerance = 1e-5)
    expect_equal(unname(rowSums(bq[, c("p_x1", "p_x2", "p_x3")])),
                 rep(1, M), tolerance = 1e-10)
  }
  expect_null(classify(gp_fit_case(1), 12)$conditional)
  expect_error(classify(gp_fit_case(1), 12, conditional = TRUE, tau = 2), "tau")
})

test_that("classify: relative to the actual observed proportions", {
  fit <- gp_fit_case(1)
  cl <- classify(fit, c(8, 15))
  a <- cl$actual
  ci <- cl$cuts$cut_int
  pr <- tapply(fit$freq, findInterval(0:fit$n_items, ci) + 1L, sum) / fit$N
  expect_equal(unname(a$observed_proportions), as.vector(pr))
  expect_equal(unname(colSums(a$accuracy$table)), as.vector(pr))
  expect_equal(unname(colSums(a$consistency$table)), as.vector(pr))
  # a fitted distribution reproduces its own proportions in the limit
  expect_equal(sum(a$accuracy$table), 1, tolerance = 1e-12)
})

test_that("classify: method = 'LL' on a fit uses the binomial error model", {
  fit <- gp_fit_case(1)
  expect_warning(l1 <- classify(fit, 12, method = "LL"), "binomial")
  f0 <- fit
  f0$params[["k"]] <- 0
  h0 <- classify(f0, 12)
  expect_equal(h0$overall[["accuracy"]] > 0, TRUE)
  # LL treats the scores as rounded continuous scores: an integer cut splits
  # the score at the cut in two halves
  pr <- dbetacbinom(f0$n_items, f0$params[["alpha"]], f0$params[["beta"]],
                    f0$params[["l"]], f0$params[["u"]], 0)
  expect_equal(unname(l1$accuracy$observed_marginal[["x1"]]),
               unname(sum(pr[1:12]) + 0.5 * pr[13]), tolerance = 1e-9)
})

test_that("classify_ll: effective test length and rescaling", {
  set.seed(11)
  sc <- round(120 + 80 * rbeta(600, 5, 3))
  r <- 0.88
  cl <- classify_ll(sc, reliability = r, cuts = c(150, 175), min = 100,
                    max = 220)
  mu <- mean(sc)
  v <- mean((sc - mu)^2)
  ne <- ((mu - 100) * (220 - mu) - r * v) / (v * (1 - r))
  expect_equal(cl$ll$n_eff_unrounded, ne)
  expect_equal(cl$n_items, floor(ne + 0.5))
  expect_equal(unname(cl$cuts$cut), (c(150, 175) - 100) / 120 * cl$n_items)
  expect_equal(unname(cl$cuts$true_cut), c(50, 75) / 120)
  expect_equal(cl$params[["k"]], 0)
  # fitted rescaled moments reproduce the three moments used
  expect_equal(cl$ll$moments_rescaled[["mean"]], (mu - 100) * cl$n_items / 120)
  expect_equal(cl$ll$moments_rescaled[["sd"]], sqrt(v) * cl$n_items / 120)
  # equivalent inputs: frequency table, metric
  tb <- as.data.frame(table(score = sc), responseName = "freq")
  tb$score <- as.numeric(as.character(tb$score))
  c2 <- classify_ll(tb, r, c(150, 175), min = 100, max = 220)
  expect_equal(c2$overall, cl$overall)
  c3 <- classify_ll(table(sc), r, c(50, 75) / 120, min = 100, max = 220,
                    metric = "proportion")
  expect_equal(c3$overall, cl$overall, tolerance = 1e-12)
  # default min and max: the observed ones
  c4 <- classify_ll(sc, r, 160)
  c5 <- classify_ll(sc, r, 160, min = min(sc), max = max(sc))
  expect_equal(c4$overall, c5$overall)
  # tables are proper
  expect_equal(sum(cl$accuracy$table), 1, tolerance = 1e-12)
  expect_equal(cl$consistency$table, t(cl$consistency$table), tolerance = 1e-14)
  expect_equal(unname(cl$actual$observed_proportions),
               c(mean(sc < 150), mean(sc >= 150 & sc < 175), mean(sc >= 175)))
  # the fit is the moment fit of the rescaled scores: fitted raw moments equal
  # the fitted beta-binomial moments
  fit_p <- cl$params
  pr <- dbetacbinom(cl$n_items, fit_p[["alpha"]], fit_p[["beta"]],
                    fit_p[["l"]], fit_p[["u"]], 0)
  m <- sum(pr * 0:cl$n_items)
  expect_equal(m, cl$ll$moments_rescaled[["mean"]], tolerance = 1e-6)
  expect_equal(sqrt(sum(pr * (0:cl$n_items - m)^2)),
               cl$ll$moments_rescaled[["sd"]], tolerance = 1e-6)
  # 2PB
  c6 <- classify_ll(sc, r, 160, model = "2PB")
  expect_equal(unname(c6$params[c("l", "u")]), c(0, 1))
})

test_that("classify_ll: interpolation of cuts, identities and errors", {
  set.seed(5)
  sc <- round(100 * rbeta(500, 6, 3))
  cl <- classify_ll(sc, 0.85, 62, min = 0, max = 100)
  ne <- cl$n_items
  p <- cl$params
  pr <- dbetacbinom(ne, p[["alpha"]], p[["beta"]], p[["l"]], p[["u"]], 0)
  cx <- 0.62 * ne
  xs <- floor(cx + 0.5)
  below <- sum(pr[seq_len(xs)]) + (cx - xs + 0.5) * pr[xs + 1L]
  expect_equal(unname(cl$accuracy$observed_marginal[["x1"]]), unname(below),
               tolerance = 1e-8)
  # a cut at the minimum classifies everybody above it
  z <- classify_ll(sc, 0.85, 0, min = 0, max = 100)
  expect_equal(z$accuracy$correct, 1)
  expect_equal(z$consistency$p, 1)
  # errors
  expect_error(classify_ll(sc, 1.2, 50), "reliability")
  expect_error(classify_ll(sc, 0.85, 50, min = 40), "outside")
  expect_error(classify_ll(sc, 0.85, 120, min = 0, max = 100), "between")
  expect_error(classify_ll("a", 0.85, 50), "vector of scores")
  expect_error(classify_ll(rep(5, 10), 0.85, 5, min = 0, max = 10), "no variance")
  expect_error(classify_ll(sc, 0.999999, 50, min = 0, max = 100), "larger than 2000")
})

test_that("classify: print, summary and bootstrap", {
  fit <- gp_fit_case(1)
  cl <- classify(fit, c(8, 15))
  expect_output(print(cl), "Accuracy")
  expect_output(print(cl), "kappa")
  expect_output(print(summary(cl)), "By cut score")
  cl2 <- classify(fit, 12)
  expect_output(print(cl2), "Hanson and Brennan")
  ll <- classify_ll(round(100 * stats::qbeta(ppoints(300), 5, 3)), 0.8, 60,
                    min = 0, max = 100)
  expect_output(print(ll), "Livingston and Lewis")
  expect_output(print(summary(ll)), "observed category proportions")
  b <- stst_boot(fit, R = 6, seed = 3, statistic = function(f)
    classify(f, 12)$overall[c("accuracy", "consistency", "kappa")])
  expect_equal(colnames(b$replicates), c("accuracy", "consistency", "kappa"))
  expect_gt(b$n_ok, 3)
  expect_true(all(is.finite(b$se)))
  expect_equal(unname(b$t0), unname(cl2$overall[c("accuracy", "consistency",
                                                    "kappa")]))
})

test_that("classify: ML fits and 2PB fits work", {
  d <- epqr[epqr$scale == "Extraversion" & epqr$sex == "M", c("score", "freq")]
  f2 <- stst_fit(d, n_items = 23, model = "2PB")
  c2 <- classify(f2, 12)
  expect_equal(sum(c2$accuracy$table), 1, tolerance = 1e-12)
  # 2PB with binomial errors: marginal consistency equals the closed form
  # sum_x1 sum_x2 over the bivariate beta-binomial (checked via integrate)
  p <- f2$params
  g <- function(t) {
    P <- stats::dbinom(rep(0:11, each = length(t)), 23,
                       rep(t, 12)) |> matrix(length(t), 12)
    rowSums(P)^2 * stats::dbeta(t, p[["alpha"]], p[["beta"]])
  }
  lo <- stats::integrate(g, 0, 1, rel.tol = 1e-11, subdivisions = 5000L)$value
  hi <- stats::integrate(function(t) (1 - rowSums(
    matrix(stats::dbinom(rep(0:11, each = length(t)), 23, rep(t, 12)),
           length(t), 12)))^2 * stats::dbeta(t, p[["alpha"]], p[["beta"]]),
    0, 1, rel.tol = 1e-11, subdivisions = 5000L)$value
  expect_equal(c2$consistency$p, lo + hi, tolerance = 1e-8)
  skip_on_cran()
  fm <- stst_fit(d, n_items = 23, model = "4PB", method = "ml")
  expect_equal(sum(classify(fm, c(8, 15))$accuracy$table), 1, tolerance = 1e-12)
})
