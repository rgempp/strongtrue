# Classification consistency and accuracy -------------------------------------
#
# Implemented from the definitions of Hanson and Brennan (1990) and
# Livingston and Lewis (1995) as summarised in the BB-CLASS manual (Brennan,
# 2004). Everything is a functional of the fitted model: a beta distribution
# g(tau) on [l, u] for the proportion-correct true score and the (compound)
# binomial error distribution P(X = x | tau, k) with x = 0, ..., n.
#
# All integrals have integrands that are polynomials in tau (degree <= 2 n)
# times the beta density, or the same restricted to an interval between
# two true cut scores. The first are computed with the Gauss-Jacobi rule for
# the beta itself (exact); the second as cumulative integrals int_0^s, with
# rules adapted to the endpoint singularity of the density (see
# `.cum_lik()`), so that no integral depends on a grid and the results are
# accurate also when alpha < 1 or beta < 1.

# Cumulative likelihood integral ----------------------------------------------
#
# F_x(s) = int_0^s P(X = x | tau(z)) g(z) dz for the standardised true score
# z = (tau - l) / (u - l) in [0, 1] and every x = 0, ..., n; `ptot` is
# F_x(1) = P(X = x). For s <= 1/2 the substitution z = s t turns the integral
# into s^alpha / (alpha B(alpha, beta)) E[h(s T) (1 - s T)^(beta - 1)] with T
# ~ Beta(alpha, 1), which a Gauss-Jacobi rule integrates with the singularity
# of the density at 0 built in (the remaining factor is smooth on [0, 1/2]).
# For s > 1/2 the same is done for the upper tail int_s^1 with T ~
# Beta(beta, 1) and F = ptot - upper tail.
.cum_lik <- function(p, n, s, ptot, m) {
  if (s <= 0) return(numeric(n + 1L))
  if (s >= 1) return(ptot)
  a <- p[["alpha"]]
  b <- p[["beta"]]
  w <- p[["u"]] - p[["l"]]
  lb <- lbeta(a, b)
  if (s <= 0.5) {
    g <- .gauss_jacobi_beta(m, a, 1)
    z <- s * g$nodes
    P <- .cb2_mat(n, p[["l"]] + w * z, p[["k"]])
    cf <- exp(a * log(s) - lb) / a
    as.vector(crossprod(P, cf * g$weights * (1 - z)^(b - 1)))
  } else {
    g <- .gauss_jacobi_beta(m, b, 1)
    d <- 1 - s
    z <- 1 - d * g$nodes
    P <- .cb2_mat(n, p[["l"]] + w * z, p[["k"]])
    cf <- exp(b * log(d) - lb) / b
    ptot - as.vector(crossprod(P, cf * g$weights * z^(a - 1)))
  }
}

# Core computations ------------------------------------------------------------
#
# `params`: named vector (alpha, beta, l, u, k). `n`: number of items.
# `A`: (n + 1) x K matrix, row x = probabilities that the score x is
# assigned to each of the K observed categories (see `.class_A()`).
# `tcuts`: true cut scores in the proportion metric. `act`: observed
# proportions in the K categories of the actual data, or NULL.
.class_core <- function(params, n, A, tcuts, act = NULL,
                        conditional = FALSE, tau = NULL) {
  K <- ncol(A)
  x <- 0:n
  catx <- max.col(A, ties.method = "first")
  lab_t <- paste0("t", seq_len(K))
  lab_x <- paste0("x", seq_len(K))

  # marginal quantities: exact rule for the beta (polynomial integrands)
  ru <- .tau_rule(list(params = params, n_items = n), n + 2L)
  PM <- .cb2_mat(n, ru$tau, params[["k"]])
  Pc <- PM %*% A
  ptot <- as.vector(crossprod(ru$w, PM))          # P(X = x)
  mobs <- as.vector(crossprod(ru$w, Pc))          # P(X in category j)
  S <- crossprod(Pc * ru$w, Pc)                   # consistency table
  dimnames(S) <- list(lab_x, lab_x)

  # true category x observed score: differences of cumulative integrals
  s <- pmin(pmax((tcuts - params[["l"]]) /
                   (params[["u"]] - params[["l"]]), 0), 1)
  mq <- n + 40L
  Fm <- rbind(numeric(n + 1L),
              t(vapply(s, function(si) .cum_lik(params, n, si, ptot, mq),
                       numeric(n + 1L))),
              ptot)
  Jx <- Fm[-1L, , drop = FALSE] - Fm[-(K + 1L), , drop = FALSE]
  J <- Jx %*% A
  dimnames(J) <- list(lab_t, lab_x)

  acc <- list(table = J, correct = sum(diag(J)),
              false_positive = sum(J[upper.tri(J)]),
              false_negative = sum(J[lower.tri(J)]),
              true_marginal = stats::setNames(rowSums(J), lab_t),
              observed_marginal = stats::setNames(mobs, lab_x))
  pc <- sum(diag(S))
  pch <- sum(mobs^2)
  con <- list(table = S, p = pc, chance = pch,
              kappa = .kappa(pc, pch),
              misclassification = 1 - pc)
  overall <- c(accuracy = acc$correct, false_positive = acc$false_positive,
               false_negative = acc$false_negative, consistency = pc,
               chance = pch, kappa = con$kappa)

  # dichotomised at each cut
  by_cut <- do.call(rbind, lapply(seq_len(K - 1L), function(j) {
    lo <- seq_len(j)
    hi <- (j + 1L):K
    J2 <- matrix(c(sum(J[lo, lo]), sum(J[hi, lo]), sum(J[lo, hi]),
                   sum(J[hi, hi])), 2L)
    S2 <- matrix(c(sum(S[lo, lo]), sum(S[hi, lo]), sum(S[lo, hi]),
                   sum(S[hi, hi])), 2L)
    m2 <- c(sum(mobs[lo]), sum(mobs[hi]))
    p2 <- sum(diag(S2))
    c2 <- sum(m2^2)
    data.frame(cut = j, accuracy = sum(diag(J2)),
               false_positive = J2[1L, 2L], false_negative = J2[2L, 1L],
               consistency = p2, chance = c2,
               kappa = .kappa(p2, c2))
  }))

  # relative to the actual observed category proportions: columns of the
  # model tables are rescaled to the observed proportions (BB-CLASS)
  actual <- NULL
  if (!is.null(act)) {
    r <- ifelse(mobs > 1e-300, act / mobs, ifelse(act == 0, 0, NA_real_))
    Ja <- sweep(J, 2L, r, "*")
    Sa <- sweep(S, 2L, r, "*")
    rm <- rowSums(Sa)
    pca <- sum(diag(Sa))
    pcha <- sum(rm * act)
    actual <- list(
      observed_proportions = stats::setNames(act, lab_x),
      accuracy = list(table = Ja, correct = sum(diag(Ja)),
                      false_positive = sum(Ja[upper.tri(Ja)]),
                      false_negative = sum(Ja[lower.tri(Ja)])),
      consistency = list(table = Sa, p = pca, chance = pcha,
                         kappa = .kappa(pca, pcha),
                         misclassification = 1 - pca))
  }

  cond <- NULL
  if (conditional) {
    ok <- ptot > 0
    pt <- ifelse(ok, ptot, NA_real_)
    Cx <- crossprod(PM * ru$w, Pc)                  # int P(x|tau) P(cat j|tau) g
    # Lord's two-term approximation can give small negative joint
    # probabilities at extreme scores; floor them at zero (as in
    # true_score()) and normalise by the resulting marginals so that the
    # posterior category probabilities lie in [0, 1] and sum to one.
    tJ <- pmax(t(Jx), 0)
    pq <- rowSums(tJ)
    pq <- ifelse(ok & pq > 0, pq, NA_real_)
    post <- tJ / pq
    dimnames(post) <- list(NULL, lab_t)
    Cx <- pmax(Cx, 0)
    pc <- rowSums(Cx)
    pc <- ifelse(ok & pc > 0, pc, NA_real_)
    by_score <- data.frame(
      x = x, prob = ptot, category = catx,
      accuracy = rowSums(A * post),
      consistency = rowSums(A * Cx) / pc)
    by_score <- cbind(by_score, as.data.frame(post))
    names(by_score)[-(1:5)] <- paste0("post_", lab_t)
    if (is.null(tau)) {
      tau <- seq(params[["l"]], params[["u"]], length.out = 101L)
    } else if (!is.numeric(tau) || anyNA(tau) || any(tau < 0 | tau > 1)) {
      stop("`tau` must be numeric values in [0, 1].", call. = FALSE)
    }
    PT <- .cb2_mat(n, tau, params[["k"]]) %*% A
    tc <- findInterval(tau, tcuts) + 1L
    by_tau <- data.frame(tau = tau, category = tc,
                         accuracy = PT[cbind(seq_along(tau), tc)],
                         consistency = rowSums(PT^2))
    pj <- as.data.frame(PT)
    names(pj) <- paste0("p_", lab_x)
    cond <- list(by_score = by_score, by_tau = cbind(by_tau, pj))
  }
  list(K = K, accuracy = acc, consistency = con, overall = overall,
       by_cut = by_cut, actual = actual, conditional = cond)
}

.kappa <- function(p, pchance) {
  # chance agreement numerically equal to 1 (e.g., a cut that puts everyone
  # in one category): kappa is undefined
  if (is.finite(pchance) && pchance < 1 - sqrt(.Machine$double.eps))
    (p - pchance) / (1 - pchance)
  else NA_real_
}

# Validation of cuts -----------------------------------------------------------
.class_cuts <- function(cuts, n, metric, what = "cuts") {
  if (!is.numeric(cuts) || length(cuts) < 1L || anyNA(cuts) ||
      any(!is.finite(cuts))) {
    stop("`", what, "` must be a numeric vector of finite cut scores.",
         call. = FALSE)
  }
  if (is.unsorted(cuts, strictly = TRUE)) {
    stop("`", what, "` must be strictly increasing.", call. = FALSE)
  }
  cuts
}

.class_true_cuts <- function(true_cuts, default, K1) {
  if (is.null(true_cuts)) return(default)
  if (!is.numeric(true_cuts) || length(true_cuts) != K1 ||
      anyNA(true_cuts) || is.unsorted(true_cuts, strictly = TRUE) ||
      any(true_cuts < 0 | true_cuts > 1)) {
    stop("`true_cuts` must be increasing proportions in [0, 1], one for each ",
         "cut.", call. = FALSE)
  }
  true_cuts
}

# Smallest integer score that reaches a (possibly non-integer) cut.
.cut_int <- function(cut) ceiling(cut - 1e-8)

# Assignment matrix of the scores 0:n to the K categories defined by `cut`
# (increasing). `split = FALSE`: crisp, category j + 1 if x >= cut[j].
# `split = TRUE` (Livingston and Lewis): the rescaled scores are regarded as
# rounded continuous scores, so that a score is below a cut c with
# probability min(max(c + 1/2 - x, 0), 1) (linear interpolation of the
# distribution function between x - 1/2 and x + 1/2); a cut at 0 or below
# classifies everybody above it.
.class_A <- function(n, cut, split) {
  x <- 0:n
  U <- vapply(cut, function(cj) {
    if (split) {
      if (cj <= 0) rep(1, n + 1L) else pmin(pmax(x - cj + 0.5, 0), 1)
    } else as.numeric(x >= .cut_int(cj))
  }, numeric(n + 1L))
  U <- cbind(1, U, 0)
  U[, -ncol(U), drop = FALSE] - U[, -1L, drop = FALSE]
}

.class_assemble <- function(core, method, call, n, params, cuts_df, extra,
                            model) {
  structure(c(list(call = call, method = method, model = model,
                   n_items = n, params = params, cuts = cuts_df,
                   categories = core$K),
              core[c("accuracy", "consistency", "overall", "by_cut",
                     "actual", "conditional")],
              extra),
            class = "stst_class")
}

#' Classification consistency and accuracy
#'
#' Classification consistency and accuracy of decisions based on cut scores
#' of the observed number-correct score, implied by a fitted strong true
#' score model: the beta-binomial approach of Hanson and Brennan (1990),
#' extended to several categories (`classify()`), and the procedure of
#' Livingston and Lewis (1995) for scores that are not numbers of
#' dichotomous items (`classify_ll()`).
#'
#' @section Definitions:
#' With `K - 1` cut scores `x_1 < ... < x_(K-1)` an examinee is placed in
#' category `j + 1` when the observed score `X` reaches `x_j` but not
#' `x_(j+1)` (`X >= x_j`, the BB-CLASS convention); with `method = "HB"`
#' non-integer cut scores act as the next integer. Let `g` be the fitted beta distribution of the
#' proportion-correct true score `tau` and `P(X = x | tau)` the error model
#' (binomial or Lord's two-term compound binomial, [dcbinom2()]).
#' *True* categories are defined with true cut scores `t_1 < ... < t_(K-1)`
#' in the proportion-correct metric: `tau` is in category `j + 1` when
#' `t_j <= tau < t_(j+1)`. By default `t_j = x_j / n` (BB-CLASS's default
#' `tcut`); `true_cuts` overrides it.
#'
#' \itemize{
#'   \item *Accuracy.* The joint distribution of the true category (rows)
#'     and of the category of the observed score on the same occasion
#'     (columns), `P(tau in t, X in x) = int_t P(X in x | tau) g(tau) dtau`.
#'     `accuracy` (the probability of a correct classification) is its
#'     trace; `false_positive` is the sum of the entries above the diagonal
#'     (true category lower than the observed one) and `false_negative` the
#'     sum below it, as in BB-CLASS.
#'   \item *Consistency.* The joint distribution of the categories of two
#'     independent parallel administrations,
#'     `P(X1 in i, X2 in j) = int P(X in i | tau) P(X in j | tau) g(tau) dtau`;
#'     `consistency` is its trace (`p`), `chance` is `sum_j P(X in j)^2`
#'     (`p_c`) and `kappa = (p - p_c) / (1 - p_c)`.
#'   \item `by_cut` repeats the indices dichotomising at each cut.
#'   \item `actual` rescales the columns of both tables to the observed
#'     category proportions of the data (the "actual observed scores" tables
#'     of BB-CLASS and the version of Livingston and Lewis, 1995, that
#'     compares the model with the actual score distribution).
#' }
#'
#' @section Computation:
#' Integrals are not evaluated on a grid of `tau`. Those over the whole
#' distribution use a Gauss-Jacobi rule for the beta (exact, since the
#' integrands are polynomials in `tau`); those over an interval between
#' true cuts use cumulative integrals with rules that incorporate the
#' singularity of the density at a limit, so results are accurate when
#' `alpha < 1` or `beta < 1`. They agree with the 1000-point quadrature of
#' BB-CLASS (Brennan, 2004) to its printed precision. With `k > 0` the
#' two-term approximation can give small negative probabilities; they are
#' not truncated here, so all tables sum to one exactly.
#'
#' @section Conditional indices (`conditional = TRUE`):
#' `conditional$by_score` gives, for each observed score `x` and its category,
#' the posterior probability of each true category given `X = x`
#' (`post_t1`, ...), the conditional `accuracy` (the posterior probability
#' that the examinee's true category is the category assigned by `x`) and
#' the conditional `consistency` (the probability that a second parallel
#' administration gives the same category, averaged over the posterior of
#' `tau`). `conditional$by_tau` gives, on a grid of true scores, the
#' probabilities of the observed categories given `tau`, the accuracy (the
#' probability of the category of `tau`) and the consistency
#' `sum_j P(X in j | tau)^2`. Averaged with the observed-score
#' probabilities (`by_score$prob`) or integrated over `g`, they give the
#' marginal indices.
#'
#' @section Livingston and Lewis procedure:
#' `classify_ll()` computes the effective test length
#' `n_eff = ((mean - min) (max - mean) - r var) / (var (1 - r))`, rounded
#' to the nearest integer (halves up), where `mean` and `var` (divisor `N`)
#' are the moments of the reported scores, `min` and `max` the lowest and
#' highest score and `r` the reliability. Scores are rescaled to
#' `0, ..., n_eff` (`(X - min) n_eff / (max - min)`) and the beta-binomial
#' model is fitted by the method of moments (Hanson, 1991) to the first four
#' moments of the rescaled scores (which are not rounded), always with the
#' binomial error model. Cuts in the reported metric are rescaled in the
#' same way, `x'_j = n_eff (x_j - min) / (max - min)`, which is generally not
#' an integer. The rescaled scores are treated as rounded continuous scores
#' (linear interpolation of the distribution function between `x - 1/2` and
#' `x + 1/2`, as in Livingston and Lewis, 1995, p. 184): the score
#' `x` is below the cut `c` with probability `min(max(c + 1/2 - x, 0), 1)`.
#' For example, with `c = 21.91` the score 22 is assigned to the lower
#' category with probability `0.41`. With this rule the manual's
#' example (non-integer rescaled cuts) is reproduced; the manual does not
#' say how integer rescaled cuts are treated, and here they split the score
#' at the cut in two halves (a cut at 0 or below classifies everybody in the
#' upper category). `classify()` with `method = "LL"` on a fit to scores that
#' already are on the `0, ..., n_eff` scale applies the same binomial error
#' model and interpolation, ignoring `k`; `method = "HB"` always uses crisp
#' integer cuts (`X >= ceiling(cut)`). The default true cut scores are
#' `(x_j - min) / (max - min)`. The actual observed category proportions
#' (`actual`) are computed from the reported scores with crisp cuts
#' (`X >= x_j`).
#'
#' The model for the rescaled scores is fitted by the method of moments with
#' the same rules as [stst_fit()] (four moments, falling back to three or
#' two; the rule and any note are stored in `ll`). The chi-square
#' goodness of fit of the manual is not computed. `classify_ll()` has no
#' bootstrap (there is no `"stst_fit"` object); to bootstrap LL results fit
#' the rescaled integer scores with [stst_fit()] and use `method = "LL"`.
#'
#' @param fit A fitted `"stst_fit"` object.
#' @param cuts Increasing cut scores. With `metric = "raw"` they are in the
#'   raw-score metric (`0` to `n_items`; for `classify_ll()`, the metric of
#'   the reported scores); with `metric = "proportion"`, proportions of the
#'   score range (`x = p * n_items`, or `min + p * (max - min)`).
#' @param metric `"raw"` (default) or `"proportion"`: the metric of `cuts`.
#' @param method `"HB"` (Hanson and Brennan, 1990; the error model of the
#'   fit) or `"LL"` (Livingston and Lewis, 1995: always the binomial error
#'   model).
#' @param true_cuts Optional true cut scores in the proportion-correct
#'   metric (one for each cut, increasing, in `[0, 1]`); default
#'   `cuts / n_items` (see Definitions).
#' @param conditional Logical; also return conditional indices.
#' @param tau Grid of true scores in `[0, 1]` for `conditional$by_tau`;
#'   default 101 values on `[l, u]`.
#' @param ... Ignored.
#' @param x For `classify_ll()`, the reported scores: a numeric vector, a
#'   data.frame with columns `score` and `freq`, or a one-dimensional
#'   `table`. For the methods, an object of class `"stst_class"`.
#' @param reliability Reliability of the reported scores (`classify_ll()`),
#'   in `(0, 1)`.
#' @param min,max Lowest and highest possible score for `classify_ll()`;
#'   default the lowest and highest observed score (as BB-CLASS does).
#' @param model `"4PB"` (default) or `"2PB"` true-score distribution for
#'   `classify_ll()`.
#' @param bounds Optional fixed limits `c(l, u)` (`NA` = free) of the
#'   four-parameter beta, as in [stst_fit()].
#' @param object An object of class `"stst_class"`.
#' @param digits Digits to print.
#' @return An object of class `"stst_class"`, a list with `method`, `model`,
#'   `n_items` (the number of items, or the effective test length),
#'   `params` (fitted beta and `k`), `cuts` (a data.frame with the cut
#'   scores `cut`, for `method = "HB"` the integer score that reaches them
#'   `cut_int`, and the true cuts `true_cut`; for `classify_ll()` `cut` is on
#'   the rescaled metric and `cut_reported` gives the cuts in the reported
#'   metric), `categories`,
#'   `accuracy`, `consistency` (each a list with the `K x K` table and the
#'   indices), `overall` (named vector `accuracy`, `false_positive`,
#'   `false_negative`, `consistency`, `chance`, `kappa`), `by_cut`, `actual`
#'   (tables relative to the observed proportions, when the data are
#'   available), `conditional` (`NULL` unless requested) and, for
#'   `classify_ll()`, `ll` (effective test length, moments, fit rule).
#' @references
#' Brennan, R. L. (2004). *Manual for BB-CLASS: A Computer Program that uses
#' the Beta-Binomial Model for Classification Consistency and Accuracy*
#' (CASMA Research Report No. 9). Center for Advanced Studies in Measurement
#' and Assessment, University of Iowa.
#'
#' Hanson, B. A. (1991). *Method of moments estimates for the four-parameter
#' beta compound binomial model and the calculation of classification
#' consistency indexes* (ACT Research Report 91-5). American College
#' Testing.
#'
#' Hanson, B. A., & Brennan, R. L. (1990). An investigation of
#' classification consistency indexes estimated under alternative strong
#' true score models. *Journal of Educational Measurement*, 27, 345-359.
#'
#' Lee, W., Hanson, B. A., & Brennan, R. L. (2002). Estimating consistency
#' and accuracy indices for multiple classifications. *Applied
#' Psychological Measurement*, 26(4), 412-432.
#'
#' Livingston, S. A., & Lewis, C. (1995). Estimating the consistency and
#' accuracy of classifications based on test scores. *Journal of
#' Educational Measurement*, 32, 179-197.
#' @examples
#' d <- epqr[epqr$scale == "Extraversion" & epqr$sex == "M", c("score", "freq")]
#' fit <- stst_fit(d, n_items = 23, reliability = 0.72)
#' cl <- classify(fit, cuts = 12)
#' cl
#' classify(fit, cuts = c(8, 15))$overall
#' head(classify(fit, cuts = 12, conditional = TRUE)$conditional$by_score)
#'
#' # sampling variability of the indices
#' b <- stst_boot(fit, R = 20, seed = 1, statistic = function(f)
#'   classify(f, cuts = 12)$overall[c("accuracy", "consistency", "kappa")])
#' b
#'
#' # Livingston and Lewis: reported scores of a 0-100 scale
#' set.seed(2)
#' sc <- round(100 * rbeta(400, 6, 3))
#' classify_ll(sc, reliability = 0.85, cuts = 60, min = 0, max = 100)
#' @export
classify <- function(fit, cuts, metric = c("raw", "proportion"),
                     method = c("HB", "LL"), true_cuts = NULL,
                     conditional = FALSE, tau = NULL, ...) {
  .check_fit(fit)
  metric <- match.arg(metric)
  method <- match.arg(method)
  n <- fit$n_items
  cuts <- .class_cuts(cuts, n, metric)
  rawcut <- if (metric == "proportion") cuts * n else cuts
  if (any(rawcut < 0 | rawcut > n)) {
    stop("Cut scores must lie between 0 and the number of items (", n, ").",
         call. = FALSE)
  }
  ci <- .cut_int(rawcut)
  if (method == "HB" && is.unsorted(ci, strictly = TRUE)) {
    stop("Cut scores must define different integer cuts of the score ",
         "scale.", call. = FALSE)
  }
  tc <- .class_true_cuts(true_cuts, rawcut / n, length(cuts))
  p <- fit$params
  if (method == "LL" && p[["k"]] > 0) {
    warning("method = \"LL\" uses the binomial error model: k = ",
            format(p[["k"]], digits = 4), " is ignored.", call. = FALSE)
    p[["k"]] <- 0
  }
  freq <- fit$freq
  act <- vapply(seq_len(length(ci) + 1L), function(j) {
    sum(freq[findInterval(0:n, ci) + 1L == j])
  }, numeric(1)) / sum(freq)
  A <- .class_A(n, rawcut, method == "LL")
  core <- .class_core(p, n, A, tc, act, conditional, tau)
  cdf <- if (method == "HB") data.frame(cut = rawcut, cut_int = ci,
                                        true_cut = tc)
         else data.frame(cut = rawcut, true_cut = tc)
  .class_assemble(core, method, match.call(), n, p, cdf, list(), fit$model)
}

# Moments of the rescaled scores ---------------------------------------------

# Factorial moments E[X^(i)], i = 1..4, from the mean, variance, skewness
# and kurtosis (not excess) of a distribution.
.fact_from_moments <- function(mean, var, skew, kurt) {
  sd <- sqrt(var)
  m1 <- mean
  m2 <- var + m1^2
  m3 <- skew * sd^3 + 3 * m1 * var + m1^3
  m4 <- kurt * var^2 + 4 * m1 * skew * sd^3 + 6 * m1^2 * var + m1^4
  c(m1, m2 - m1, m3 - 3 * m2 + 2 * m1, m4 - 6 * m3 + 11 * m2 - 6 * m1)
}

# Frequency table (scores, weights) from the inputs of classify_ll().
.ll_data <- function(x) {
  if (is.data.frame(x) && all(c("score", "freq") %in% names(x))) {
    sc <- as.numeric(x[["score"]])
    fr <- as.numeric(x[["freq"]])
  } else if (inherits(x, "table") && length(dim(x)) == 1L) {
    sc <- as.numeric(names(x))
    fr <- as.numeric(x)
  } else if (is.numeric(x) && is.null(dim(x))) {
    tb <- table(x)
    sc <- as.numeric(names(tb))
    fr <- as.numeric(tb)
  } else {
    stop("`x` must be a vector of scores, a table, or a data.frame with ",
         "columns `score` and `freq`.", call. = FALSE)
  }
  if (anyNA(sc) || anyNA(fr) || any(fr < 0) || any(!is.finite(sc)) ||
      sum(fr) <= 0) {
    stop("Scores must be finite and frequencies non-negative with a ",
         "positive sum.", call. = FALSE)
  }
  keep <- fr > 0
  list(score = sc[keep], freq = fr[keep])
}

#' @rdname classify
#' @export
classify_ll <- function(x, reliability, cuts, min = NULL, max = NULL,
                        metric = c("raw", "proportion"), true_cuts = NULL,
                        model = c("4PB", "2PB"), bounds = c(NA, NA),
                        conditional = FALSE, tau = NULL, ...) {
  metric <- match.arg(metric)
  model <- match.arg(model)
  d <- .ll_data(x)
  if (!is.numeric(reliability) || length(reliability) != 1L ||
      !(reliability > 0 && reliability < 1)) {
    stop("`reliability` must be a single number in (0, 1).", call. = FALSE)
  }
  smin <- if (is.null(min)) base::min(d$score) else min
  smax <- if (is.null(max)) base::max(d$score) else max
  if (!is.numeric(smin) || !is.numeric(smax) || length(smin) != 1L ||
      length(smax) != 1L || !(smin < smax)) {
    stop("`min` and `max` must be single numbers with min < max.",
         call. = FALSE)
  }
  if (base::min(d$score) < smin || base::max(d$score) > smax) {
    stop("Scores outside [min, max].", call. = FALSE)
  }
  N <- sum(d$freq)
  pr <- d$freq / N
  mu <- sum(pr * d$score)
  v <- sum(pr * (d$score - mu)^2)
  if (!(v > 0)) stop("The scores have no variance.", call. = FALSE)
  sk <- sum(pr * (d$score - mu)^3) / v^1.5
  ku <- sum(pr * (d$score - mu)^4) / v^2
  neff_raw <- ((mu - smin) * (smax - mu) - reliability * v) /
    (v * (1 - reliability))
  neff <- floor(neff_raw + 0.5)
  if (!is.finite(neff) || neff < 3) {
    stop("The effective test length (", format(neff_raw, digits = 4),
         ") is smaller than 3: the model cannot be applied.", call. = FALSE)
  }
  if (neff > 2000) {
    stop("The effective test length (", format(neff_raw, digits = 4),
         ") is larger than 2000; the reliability is too close to 1 for ",
         "this procedure.", call. = FALSE)
  }
  f <- neff / (smax - smin)
  mom <- c(mean = (mu - smin) * f, var = v * f^2, skew = sk, kurt = ku)
  fact <- .fact_from_moments(mom[["mean"]], mom[["var"]], mom[["skew"]],
                             mom[["kurt"]])
  tm <- .true_moments(fact, neff, 0)
  if (!is.finite(tm$var) || tm$var <= 0) {
    stop("The true-score variance estimate is not positive; ",
         "the model cannot be fitted by moments.", call. = FALSE)
  }
  fb <- if (model == "2PB") c(0, 1) else as.numeric(bounds)
  ft <- .fit_true_dist(tm, fb)
  params <- c(alpha = ft$alpha, beta = ft$beta, l = ft$l, u = ft$u, k = 0)

  cuts <- .class_cuts(cuts, neff, metric)
  xcut <- if (metric == "proportion") smin + cuts * (smax - smin) else cuts
  if (any(xcut < smin | xcut > smax)) {
    stop("Cut scores must lie between `min` and `max`.", call. = FALSE)
  }
  pcut <- (xcut - smin) / (smax - smin)
  xp <- pcut * neff
  tc <- .class_true_cuts(true_cuts, pcut, length(cuts))
  K <- length(cuts) + 1L
  catx <- findInterval(d$score, xcut) + 1L
  act <- vapply(seq_len(K), function(j) sum(d$freq[catx == j]), numeric(1)) / N
  core <- .class_core(params, neff, .class_A(neff, xp, TRUE), tc, act,
                      conditional, tau)
  ll <- list(n_eff_unrounded = neff_raw, n_eff = neff, N = N,
             min = smin, max = smax, reliability = reliability,
             moments = c(mean = mu, sd = sqrt(v), skew = sk, kurt = ku),
             moments_rescaled = c(mean = mom[["mean"]], sd = sqrt(mom[["var"]]),
                                  skew = sk, kurt = ku),
             moments_fit = ft$moments_fit, rule = ft$rule, notes = ft$notes,
             true_moments = c(mean = neff * tm$mean,
                              sd = neff * sqrt(tm$var), skew = tm$skew,
                              kurt = tm$kurt),
             reliability_implied = neff^2 * tm$var / mom[["var"]])
  cdf <- data.frame(cut = xp, true_cut = tc, cut_reported = xcut)
  .class_assemble(core, "LL", match.call(), neff, params, cdf,
                  list(ll = ll), model)
}

# Methods -----------------------------------------------------------------------

.fmt_tab <- function(M, digits) {
  M2 <- cbind(M, marg = rowSums(M))
  M2 <- rbind(M2, marg = colSums(M2))
  print(format(round(M2, digits), nsmall = digits, trim = FALSE),
        quote = FALSE, print.gap = 2L)
}

#' @rdname classify
#' @export
print.stst_class <- function(x, digits = 4L, ...) {
  nm <- if (x$method == "LL") "Livingston and Lewis (1995)"
        else "Hanson and Brennan (1990)"
  cat(sprintf("Classification consistency and accuracy, %s\n", nm))
  p <- x$params
  cat(sprintf("Model: %s beta(%.4g, %.4g) on [%.4g, %.4g], %s; %s = %d; %d categories\n",
              x$model, p[["alpha"]], p[["beta"]], p[["l"]], p[["u"]],
              if (p[["k"]] > 0) sprintf("Lord's k = %.4g", p[["k"]])
              else "binomial errors",
              if (x$method == "LL") "effective test length" else "items",
              as.integer(x$n_items), x$categories))
  if (!is.null(x$ll)) {
    cat(sprintf("Effective test length = %.5f, rounded %d; reported scores %g to %g\n",
                x$ll$n_eff_unrounded, as.integer(x$ll$n_eff), x$ll$min,
                x$ll$max))
    cat(sprintf("Moments fitted: %d (%s)\n", as.integer(x$ll$moments_fit),
                x$ll$rule))
    for (w in x$ll$notes) cat("Note:", w, "\n")
  }
  cu <- x$cuts
  cat("Cut scores (observed score >= cut):\n")
  print(format(cu, digits = digits), row.names = FALSE, print.gap = 2L)
  cat("\nAccuracy (rows: true category, columns: observed category)\n")
  .fmt_tab(x$accuracy$table, digits)
  cat(sprintf("correct = %.*f; false positive = %.*f; false negative = %.*f\n",
              digits, x$accuracy$correct, digits, x$accuracy$false_positive,
              digits, x$accuracy$false_negative))
  cat("\nConsistency (two parallel administrations)\n")
  .fmt_tab(x$consistency$table, digits)
  cat(sprintf("p = %.*f; p chance = %.*f; kappa = %.*f; misclassification = %.*f\n",
              digits, x$consistency$p, digits, x$consistency$chance,
              digits, x$consistency$kappa, digits,
              x$consistency$misclassification))
  if (x$categories > 2L) {
    cat("\nBy cut score:\n")
    print(format(x$by_cut, digits = digits), row.names = FALSE,
          print.gap = 2L)
  }
  if (!is.null(x$conditional)) {
    cat("\nConditional indices are in `$conditional` (by observed score and by true score).\n")
  }
  invisible(x)
}

#' @rdname classify
#' @export
summary.stst_class <- function(object, ...) {
  structure(object[c("method", "model", "n_items", "params", "cuts",
                     "overall", "by_cut", "actual", "ll")],
            class = "summary.stst_class")
}

#' @rdname classify
#' @export
print.summary.stst_class <- function(x, digits = 4L, ...) {
  cat(sprintf("Classification indices (%s, %d %s)\n",
              if (x$method == "LL") "Livingston and Lewis" else "Hanson and Brennan",
              as.integer(x$n_items),
              if (x$method == "LL") "effective items" else "items"))
  cat("\nModel-implied indices:\n")
  print(signif(x$overall, digits))
  cat("\nBy cut score:\n")
  print(format(x$by_cut, digits = digits), row.names = FALSE, print.gap = 2L)
  if (!is.null(x$actual)) {
    a <- x$actual
    cat("\nRelative to the observed category proportions of the data:\n")
    print(signif(c(accuracy = a$accuracy$correct,
                   false_positive = a$accuracy$false_positive,
                   false_negative = a$accuracy$false_negative,
                   consistency = a$consistency$p,
                   chance = a$consistency$chance,
                   kappa = a$consistency$kappa), digits))
  }
  invisible(x)
}
