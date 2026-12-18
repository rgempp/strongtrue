# Conditional standard errors of measurement and reliability -----------------

# Conversion table -> numeric vector of scale scores for raw scores 0:n.
# `scale` can be a numeric vector of length n + 1 or a data.frame with a
# column `raw` and a column `scale_score` or `scale` (in that order of
# preference, so that the rows of `epqr_scale` can be passed as they are; if
# neither exists the second column is used).
.scale_vec <- function(scale, n) {
  if (is.null(scale)) return(NULL)
  if (is.data.frame(scale) || is.matrix(scale)) {
    sc <- as.data.frame(scale)
    if (!("raw" %in% names(sc))) {
      stop("A conversion table needs a column `raw` (and a column `scale`).",
           call. = FALSE)
    }
    col <- intersect(c("scale_score", "scale"), names(sc))
    col <- if (length(col)) col[1L] else setdiff(names(sc), "raw")[1L]
    if (is.na(col)) stop("A conversion table needs a column `scale`.",
                         call. = FALSE)
    raw <- sc[["raw"]]
    s <- sc[[col]]
    if (anyDuplicated(raw)) {
      stop("The conversion table has repeated raw scores.", call. = FALSE)
    }
    ix <- match(0:n, raw)
    if (anyNA(ix)) {
      stop("The conversion table must cover the raw scores 0:", n, ".",
           call. = FALSE)
    }
    if (!is.numeric(s)) {
      stop("The scale scores of the conversion table must be numeric.",
           call. = FALSE)
    }
    s <- as.numeric(s[ix])
  } else if (is.numeric(scale) && length(scale) == n + 1L) {
    s <- as.numeric(scale)
  } else {
    stop("`scale` must be a data.frame with columns `raw` and `scale`, or ",
         "a numeric vector with one value for each raw score 0:n.",
         call. = FALSE)
  }
  if (anyNA(s) || any(!is.finite(s))) {
    stop("The conversion table has missing or non-finite scale scores.",
         call. = FALSE)
  }
  s
}

# Matrix (length(tau) x (n + 1)) of Lord's two-term probabilities
# P(X = x | tau, k) (the vectorised form of dcbinom2(); no truncation).
.cb2_mat <- function(n, tau, k) {
  x <- 0:n
  nt <- length(tau)
  tt <- rep(tau, times = n + 1L)
  xx <- rep(x, each = nt)
  B <- function(m, i) matrix(stats::dbinom(i, m, tt), nt, n + 1L)
  b0 <- B(n, xx)
  if (k == 0) return(b0)
  b2 <- B(n - 2L, xx) - 2 * B(n - 2L, xx - 1) + B(n - 2L, xx - 2)
  b0 - k * tau * (1 - tau) * b2
}

# E[s(X) | tau] and Var[s(X) | tau] for each tau.
.cond_scale <- function(tau, n, k, s) {
  P <- .cb2_mat(n, tau, k)
  E <- as.vector(P %*% s)
  V <- as.vector(P %*% s^2) - E^2
  list(E = E, V = pmax(V, 0), P = P)
}

# Gauss-Jacobi rule for tau under the fitted four-parameter beta; exact for
# the polynomials in tau of degree <= 2 n + 1 that occur in the conditional
# moments (m = n + 2 nodes).
.tau_rule <- function(fit, m = fit$n_items + 2L) {
  p <- fit$params
  g <- .gauss_jacobi_beta(m, p[["alpha"]], p[["beta"]])
  list(tau = p[["l"]] + (p[["u"]] - p[["l"]]) * g$nodes, w = g$weights)
}

# Mean and variance of tau under the fitted beta.
.tau_moments <- function(p) {
  w <- p[["u"]] - p[["l"]]
  a <- p[["alpha"]]
  b <- p[["beta"]]
  list(mean = p[["l"]] + w * a / (a + b),
       var = w^2 * a * b / ((a + b)^2 * (a + b + 1)))
}

# Posterior of tau given X = x ------------------------------------------------
#
# The prior (fitted beta on [l, u]) is represented by `M` equiprobable atoms,
# the quantiles of the prior at (i - 1/2) / M (probability integral
# transform). This puts the atoms where the prior has mass, so the rule is
# accurate when alpha or beta is below one (singular density at a limit).
# The weight of atom i given X = x is proportional to the likelihood
# P(X = x | tau_i, k), floored at 0 (Lord's two-term approximation can give
# small negative probabilities) and renormalised.
.post_atoms <- function(fit, M = 4000L) {
  p <- fit$params
  u <- (seq_len(M) - 0.5) / M
  tau <- p[["l"]] + (p[["u"]] - p[["l"]]) * stats::qbeta(u, p[["alpha"]],
                                                          p[["beta"]])
  P <- pmax(.cb2_mat(fit$n_items, tau, p[["k"]]), 0)
  list(tau = tau, L = P, M = M)
}

# Normalised posterior weights: matrix M x length(x).
.post_weights <- function(at, x) {
  W <- at$L[, x + 1L, drop = FALSE]
  cs <- colSums(W)
  if (any(!(cs > 0))) {
    warning("The likelihood is zero for some scores under the fitted model; ",
            "posterior summaries are NA for them.", call. = FALSE)
    cs[!(cs > 0)] <- NA_real_
  }
  sweep(W, 2L, cs, "/")
}

# Posterior quantiles of tau. Within a cell (equal prior mass 1 / M) the
# likelihood is treated as constant, so the posterior distribution function
# is linear in the prior distribution function: the posterior quantile
# is the prior quantile at (i - 1 + f) / M, where i is the cell that contains
# the probability and f the fraction of its posterior mass below it.
.post_quantile <- function(w, probs, p) {
  M <- length(w)
  cum <- c(0, cumsum(w))
  i <- findInterval(probs, cum, all.inside = TRUE)
  f <- ifelse(w[i] > 0, (probs - cum[i]) / w[i], 0)
  f <- pmin(pmax(f, 0), 1)
  p[["l"]] + (p[["u"]] - p[["l"]]) *
    stats::qbeta((i - 1 + f) / M, p[["alpha"]], p[["beta"]])
}

# Weighted mean and sd of values `v` with posterior weights `w`.
.wmoments <- function(v, w) {
  m <- sum(w * v)
  c(mean = m, sd = sqrt(max(sum(w * (v - m)^2), 0)))
}

# Equal-tailed interval of a non-monotone function of tau (atoms sorted by
# value, distribution function interpolated between their mid-masses).
.wquantile_atoms <- function(v, w, probs) {
  o <- order(v)
  cw <- cumsum(w[o]) - w[o] / 2
  stats::approx(cw, v[o], xout = probs, rule = 2, ties = "ordered")$y
}

#' Conditional standard error of measurement
#'
#' Conditional standard error of measurement (CSEM) implied by a fitted strong
#' true score model, for raw scores and, given a conversion table, for scale
#' scores.
#'
#' @section Conditional on the true score (`at = "true"`):
#' Given the proportion-correct true score `tau`, the number-correct score
#' follows Lord's two-term approximation (see [dcbinom2()]), whose mean is
#' `n * tau` and whose variance is `(n - 2 k) * tau * (1 - tau)`. The raw CSEM
#' is therefore `sqrt((n - 2 k) tau (1 - tau))` (the binomial error
#' `sqrt(n tau (1 - tau))` when `k = 0`). For a conversion table `s(x)` the
#' conditional mean and standard deviation of the scale score are computed
#' from the probabilities `P(X = x | tau)`:
#' `E[s(X) | tau]` is the true scale score and `sd[s(X) | tau]` the scale CSEM
#' (Kolen, Hanson and Brennan, 1992; Brennan and Lee, 1999). The column
#' `prob_within` is `P(|s(X) - E[s(X) | tau]| <= within)`, as in the
#' conditional s.e.m. output of RG Equate. No truncation of negative
#' probabilities is applied (the reference programs do not).
#'
#' By default `tau` is a grid of 101 values on `[l, u]`. To obtain the plug-in
#' CSEM at the observed scores, as binomial programs such as BINSS do, use
#' `tau = (0:n) / n` (and `k = 0` for a binomial model).
#'
#' @section Conditional on the observed score (`at = "observed"`):
#' The CSEM of an examinee with number-correct score `x` is the root of the
#' posterior expectation of the conditional error variance,
#' `sqrt(E[Var(X | tau) | X = x])` (and the same for the scale score), where
#' the posterior of `tau` given `X = x` is that of [true_score()]: the fitted
#' beta distribution as prior and the two-term probabilities as likelihood.
#' This averages over the plausible true scores of examinees with that score
#' instead of plugging in `x / n`, and is defined at the extreme scores, where
#' the posterior is concentrated near the limits of the true-score
#' distribution. It is still a measure of the variability of observed scores
#' around the true score, not of the uncertainty about the true score of an
#' examinee with score `x`: that is the posterior standard deviation of
#' [true_score()] (`raw_sd`), which is smaller. See the section "Three
#' measures of error for an observed score" in [true_score()].
#'
#' @param fit A fitted `"stst_fit"` object.
#' @param scale Optional conversion table: a data.frame with columns `raw`
#'   (all of `0:n`) and `scale_score` (or `scale`), such as the rows of
#'   [epqr_scale] for one scale, sex and form, or a numeric vector of scale
#'   scores for `0:n`.
#' @param at `"true"` (default) for the CSEM conditional on `tau`, or
#'   `"observed"` for the CSEM conditional on the observed score.
#' @param tau Values of `tau` in `[0, 1]` for `at = "true"`; default a grid of
#'   101 values on `[l, u]`.
#' @param within Half-width of the interval used for `prob_within`.
#' @param grid Number of prior atoms for the posterior (`at = "observed"`).
#' @param se `"none"` (default) or `"boot"`: bootstrap standard errors and
#'   percentile intervals for the CSEMs (see the section on uncertainty).
#' @param R Number of bootstrap replicates when `se = "boot"`.
#' @param boot_type `"parametric"` (default), `"nonparametric"` or
#'   `"persons"` (fits to an item matrix; also resamples KR-20), passed to
#'   [stst_boot()] as `type`.
#' @param level Confidence level of the percentile intervals.
#' @param seed Optional seed for the bootstrap (see [stst_boot()]).
#' @section Uncertainty of the CSEMs:
#' With `se = "boot"`, the model is refitted to `R` bootstrap samples of the
#' score distribution with [stst_boot()] (same model, method, reliability and
#' bounds; `k` recomputed from the stored reliability), and the CSEMs are
#' recomputed at the same `tau` values or observed scores. The standard
#' errors are the standard deviations of the replicates and the intervals
#' are percentile intervals. They reflect the sampling variability of the
#' fitted true-score model, not uncertainty about the choice of model; the
#' reliability coefficient is held fixed except with `boot_type = "persons"`.
#' Replicates that fail to fit are dropped; their
#' number is stored in the attribute `"boot"`.
#' @return A data.frame of class `"stst_csem"` (with a [plot][plot.stst_csem()]
#'   method). For `at = "true"`: `tau`, `csem_raw` and, with
#'   `scale`, `expected_scale`, `csem_scale`, `prob_within`. For
#'   `at = "observed"`: `x`, `prob` (the model probability of the score),
#'   `csem_raw` and, with `scale`, `expected_scale` (posterior mean of the true
#'   scale score) and `csem_scale`. With `se = "boot"`, columns
#'   `se_csem_raw`, `lower_csem_raw`, `upper_csem_raw` (and the same for
#'   `csem_scale`) are added, and the attribute `"boot"` holds `R`, the
#'   number of successful replicates, `type` and `level`.
#' @references
#' Brennan, R. L., & Lee, W.-C. (1999). Conditional scale-score standard
#' errors of measurement under binomial and compound binomial assumptions.
#' *Educational and Psychological Measurement, 59*(1), 5-24.
#'
#' Kolen, M. J., Hanson, B. A., & Brennan, R. L. (1992). Conditional standard
#' errors of measurement for scale scores. *Journal of Educational
#' Measurement*, 29, 285-307.
#'
#' Lord, F. M. (1965). A strong true-score theory, with applications.
#' *Psychometrika, 30*, 239-270.
#' @examples
#' d <- epqr[epqr$scale == "Extraversion" & epqr$sex == "M", c("score", "freq")]
#' fit <- stst_fit(d, n_items = 23, reliability = 0.72)
#' head(csem(fit, tau = c(0.2, 0.5, 0.8)))
#' tab <- epqr_scale[epqr_scale$scale == "Extraversion" &
#'                   epqr_scale$sex == "M" & epqr_scale$form == "new", ]
#' head(csem(fit, scale = tab, tau = c(0.2, 0.5, 0.8)))
#' head(csem(fit, scale = tab, at = "observed"))
#' \donttest{
#' # bootstrap standard errors and 95% intervals of the scale CSEM
#' cb <- csem(fit, scale = tab, at = "observed", se = "boot", R = 30, seed = 1)
#' head(cb[, c("x", "csem_scale", "se_csem_scale", "lower_csem_scale",
#'             "upper_csem_scale")])
#' }
#' @export
csem <- function(fit, scale = NULL, at = c("true", "observed"), tau = NULL,
                 within = 1, grid = 4000L, se = c("none", "boot"), R = 200L,
                 boot_type = c("parametric", "nonparametric", "persons"), level = 0.95,
                 seed = NULL) {
  .check_fit(fit)
  at <- match.arg(at)
  se <- match.arg(se)
  boot_type <- match.arg(boot_type)
  if (at == "true" && is.null(tau)) {
    tau <- seq(fit$params[["l"]], fit$params[["u"]], length.out = 101L)
  }
  out <- .csem_core(fit, scale, at, tau, within, grid)
  if (se == "none") return(.as_stst_csem(out, at))
  if (!is.numeric(level) || length(level) != 1L || level <= 0 || level >= 1) {
    stop("`level` must be a single number in (0, 1).", call. = FALSE)
  }
  cols <- intersect(c("csem_raw", "csem_scale"), names(out))
  stat <- function(g) {
    o <- .csem_core(g, scale, at, tau, within, grid)
    unlist(o[cols], use.names = FALSE)
  }
  b <- stst_boot(fit, R = R, type = boot_type, statistic = stat, seed = seed)
  rep <- b$replicates
  if (nrow(rep) < 2L) {
    stop("Too few successful bootstrap replicates.", call. = FALSE)
  }
  a <- (1 - level) / 2
  m <- nrow(out)
  for (j in seq_along(cols)) {
    idx <- (j - 1L) * m + seq_len(m)
    r <- rep[, idx, drop = FALSE]
    out[[paste0("se_", cols[j])]] <- apply(r, 2L, stats::sd)
    out[[paste0("lower_", cols[j])]] <- apply(r, 2L, stats::quantile,
                                              probs = a, names = FALSE)
    out[[paste0("upper_", cols[j])]] <- apply(r, 2L, stats::quantile,
                                              probs = 1 - a, names = FALSE)
  }
  attr(out, "boot") <- list(R = R, n_ok = b$n_ok, n_failed = b$n_failed,
                            type = boot_type, level = level)
  .as_stst_csem(out, at)
}

.as_stst_csem <- function(out, at) {
  attr(out, "at") <- at
  class(out) <- c("stst_csem", "data.frame")
  out
}

#' Plot conditional standard errors of measurement
#'
#' Plots the CSEM returned by [csem()] against the true score (`at = "true"`)
#' or the observed score (`at = "observed"`), in the raw or the scale metric.
#' When the CSEMs were computed with `se = "boot"`, the percentile intervals
#' are drawn as a shaded band.
#'
#' @param x An object returned by [csem()].
#' @param metric `"auto"` (default: the scale metric when a conversion table
#'   was given, the raw metric otherwise), `"raw"` or `"scale"`.
#' @param band Draw the bootstrap interval band when it is available.
#' @param add Add to the current plot instead of starting a new one.
#' @param col Colour of the CSEM curve.
#' @param band_col Colour of the band (default: the curve colour, transparent).
#' @param xlab,ylab,main Axis labels and title; defaults depend on `at` and
#'   `metric`.
#' @param ylim Limits of the vertical axis; by default from zero to the
#'   largest CSEM or interval limit.
#' @param ... Further graphical parameters passed to [graphics::plot()] (for
#'   a new plot) or [graphics::lines()] (with `add = TRUE`).
#' @return `x`, invisibly.
#' @examples
#' d <- epqr[epqr$scale == "Extraversion" & epqr$sex == "M", c("score", "freq")]
#' fit <- stst_fit(d, n_items = 23, reliability = 0.72)
#' tab <- epqr_scale[epqr_scale$scale == "Extraversion" &
#'                   epqr_scale$sex == "M" & epqr_scale$form == "new", ]
#' plot(csem(fit, scale = tab))
#' plot(csem(fit, scale = tab, at = "observed"), add = TRUE, col = "#D55E00")
#' \donttest{
#' plot(csem(fit, scale = tab, at = "observed", se = "boot", R = 30, seed = 1))
#' }
#' @export
plot.stst_csem <- function(x, metric = c("auto", "raw", "scale"), band = TRUE,
                           add = FALSE, col = "#0072B2", band_col = "#0072B233",
                           xlab = NULL, ylab = NULL, main = NULL, ylim = NULL,
                           ...) {
  metric <- match.arg(metric)
  if (metric == "auto") {
    metric <- if ("csem_scale" %in% names(x)) "scale" else "raw"
  }
  y_col <- paste0("csem_", metric)
  if (!y_col %in% names(x)) {
    stop("No scale CSEM in `x`: call csem() with `scale`.", call. = FALSE)
  }
  at <- attr(x, "at")
  if (is.null(at)) at <- if ("tau" %in% names(x)) "true" else "observed"
  xv <- if (at == "true") x$tau else x$x
  y <- x[[y_col]]
  lo <- x[[paste0("lower_", y_col)]]
  up <- x[[paste0("upper_", y_col)]]
  has_band <- band && !is.null(lo) && !is.null(up)
  o <- order(xv)
  if (!add) {
    if (is.null(xlab)) {
      xlab <- if (at == "true") "Proportion-correct true score"
              else "Number-correct score"
    }
    if (is.null(ylab)) {
      ylab <- if (metric == "scale") "CSEM (scale score)" else "CSEM (raw score)"
    }
    if (is.null(main)) main <- ""
    if (is.null(ylim)) {
      ylim <- range(c(0, y, if (has_band) c(lo, up)), finite = TRUE)
    }
    graphics::plot(xv[o], y[o], type = "n", xlab = xlab, ylab = ylab,
                   main = main, ylim = ylim, ...)
  }
  if (has_band) {
    graphics::polygon(c(xv[o], rev(xv[o])), c(lo[o], rev(up[o])),
                      col = band_col, border = NA)
  }
  if (add) {
    graphics::lines(xv[o], y[o], col = col, lwd = 2, ...)
  } else {
    graphics::lines(xv[o], y[o], col = col, lwd = 2)
  }
  if (at == "observed") graphics::points(xv[o], y[o], col = col, pch = 19,
                                         cex = 0.6)
  invisible(x)
}

.csem_core <- function(fit, scale, at, tau, within, grid) {
  n <- fit$n_items
  p <- fit$params
  k <- p[["k"]]
  s <- .scale_vec(scale, n)
  if (at == "true") {
    if (is.null(tau)) tau <- seq(p[["l"]], p[["u"]], length.out = 101L)
    if (!is.numeric(tau) || anyNA(tau) || any(tau < 0 | tau > 1)) {
      stop("`tau` must be numeric values in [0, 1].", call. = FALSE)
    }
    out <- data.frame(tau = tau,
                      csem_raw = sqrt(pmax((n - 2 * k) * tau * (1 - tau), 0)))
    if (!is.null(s)) {
      cs <- .cond_scale(tau, n, k, s)
      out$expected_scale <- cs$E
      out$csem_scale <- sqrt(cs$V)
      out$prob_within <- vapply(seq_along(tau), function(i) {
        sum(cs$P[i, abs(s - cs$E[i]) <= within + 1e-12])
      }, numeric(1))
      out$prob_within[out$csem_scale == 0] <- NA_real_
    }
    return(out)
  }
  at_ <- .post_atoms(fit, grid)
  x <- 0:n
  W <- .post_weights(at_, x)
  ev <- as.vector(crossprod(W, (n - 2 * k) * at_$tau * (1 - at_$tau)))
  out <- data.frame(x = x, prob = unname(fit$fitted$prob),
                    csem_raw = sqrt(pmax(ev, 0)))
  if (!is.null(s)) {
    cs <- .cond_scale(at_$tau, n, k, s)
    out$expected_scale <- as.vector(crossprod(W, cs$E))
    out$csem_scale <- sqrt(pmax(as.vector(crossprod(W, cs$V)), 0))
  }
  out
}

#' Reliability and standard error of measurement implied by the model
#'
#' Reliability and overall standard error of measurement (SEM) of the raw
#' scores, and of scale scores given a conversion table, implied by a fitted
#' strong true score model.
#'
#' @section Raw scores:
#' With `tau` distributed as the fitted beta, the error variance is
#' `E[(n - 2 k) tau (1 - tau)]` (closed form), the true-score variance
#' `n^2 Var(tau)`, and the model variance of the observed scores is their sum
#' (`Var(X) = E[Var(X | tau)] + Var(E[X | tau])`, an identity also for
#' the two-term approximation). `reliability_model` is the ratio of the true
#' to the model variance; `reliability_observed = 1 - sem^2 / Var(X)` uses the
#' variance of the observed scores instead. For method-of-moments fits that
#' fit the variance, both coincide with the reliability used to compute Lord's
#' `k` (for `k` computed from a reliability).
#'
#' @section Scale scores:
#' With conversion table `s(x)`, the scale SEM is
#' `sqrt(E[Var(s(X) | tau)])`, the expectation taken over the fitted
#' true-score distribution, and the reliability is
#' `1 - E[Var(s(X) | tau)] / Var(s(X))` (Kolen, Hanson and Brennan, 1992).
#' `Var(s(X))` is the variance of the scale scores of the observed
#' distribution (`reliability_observed`, the default and the convention of
#' the RG Equate program) or of the fitted distribution
#' (`reliability_model`, equal to `Var(E[s(X) | tau]) / Var(s(X))`); `var`
#' selects which one is returned as `reliability`.
#'
#' The expectation over `tau` is computed with a Gauss-Jacobi rule for the
#' beta distribution itself, with `n + 2` nodes: the conditional variance is a
#' polynomial in `tau` of degree at most `2n`, so the rule is exact (to
#' rounding), whatever the values of `alpha` and `beta`. This matters when
#' `alpha < 1` or `beta < 1`: the density is then unbounded at a limit and
#' rules based on equally spaced points or on Gauss-Legendre nodes converge
#' slowly. (In the Psychoticism (men) case of Gempp and Chesta, 2007,
#' `alpha = 0.43`, the 2007 program gives a scale SEM that is 2.3e-4 below the
#' exact value; see the tests.)
#'
#' @inheritParams csem
#' @param var Which variance of the scale scores enters the reliability:
#'   `"observed"` (default) or `"model"`.
#' @return An object of class `"stst_reliability"`: a list with `raw` (`sem`,
#'   `var_error`, `var_true`, `var_model`, `var_observed`, `reliability_model`,
#'   `reliability_observed`, `reliability`) and, if `scale` is given, `scale`
#'   (`sem`, `var_error`, `mean`, `var_true`, `var_model`, `var_observed`,
#'   `reliability_model`, `reliability_observed`, `reliability`).
#' @references
#' Kolen, M. J., Hanson, B. A., & Brennan, R. L. (1992). Conditional standard
#' errors of measurement for scale scores. *Journal of Educational
#' Measurement*, 29, 285-307.
#' @examples
#' d <- epqr[epqr$scale == "Extraversion" & epqr$sex == "M", c("score", "freq")]
#' fit <- stst_fit(d, n_items = 23, reliability = 0.72)
#' tab <- epqr_scale[epqr_scale$scale == "Extraversion" &
#'                   epqr_scale$sex == "M" & epqr_scale$form == "new", ]
#' reliability(fit)
#' reliability(fit, scale = tab)
#' @export
reliability <- function(fit, scale = NULL, var = c("observed", "model")) {
  .check_fit(fit)
  var <- match.arg(var)
  n <- fit$n_items
  p <- fit$params
  k <- p[["k"]]
  tm <- .tau_moments(p)
  err <- (n - 2 * k) * (tm$mean - (tm$var + tm$mean^2))
  vt <- n^2 * tm$var
  vm <- vt + err
  vo <- fit$moments["sd", "raw"]^2
  raw <- list(sem = sqrt(max(err, 0)), var_error = err, var_true = vt,
              var_model = vm, var_observed = vo,
              reliability_model = vt / vm,
              reliability_observed = 1 - err / vo)
  raw$reliability <- if (var == "model") raw$reliability_model
                     else raw$reliability_observed
  out <- list(raw = raw, scale = NULL, var = var)
  s <- .scale_vec(scale, n)
  if (!is.null(s)) {
    ru <- .tau_rule(fit)
    cs <- .cond_scale(ru$tau, n, k, s)
    ev <- sum(ru$w * cs$V)
    mE <- sum(ru$w * cs$E)
    vtrue <- sum(ru$w * (cs$E - mE)^2)
    pr <- fit$freq / sum(fit$freq)
    ms <- sum(pr * s)
    vso <- sum(pr * (s - ms)^2)
    vsm <- ev + vtrue
    sc <- list(sem = sqrt(max(ev, 0)), var_error = ev, mean = mE,
               var_true = vtrue, var_model = vsm, var_observed = vso,
               reliability_model = vtrue / vsm,
               reliability_observed = 1 - ev / vso)
    sc$reliability <- if (var == "model") sc$reliability_model
                      else sc$reliability_observed
    out$scale <- sc
  }
  structure(out, class = "stst_reliability")
}

#' @export
print.stst_reliability <- function(x, digits = max(3L, getOption("digits") - 3L),
                                   ...) {
  r <- x$raw
  cat("Raw scores:\n")
  cat(sprintf("  SEM = %s; reliability = %s (model variance) / %s (observed variance)\n",
              format(r$sem, digits = digits),
              format(r$reliability_model, digits = digits),
              format(r$reliability_observed, digits = digits)))
  if (!is.null(x$scale)) {
    s <- x$scale
    cat("Scale scores:\n")
    cat(sprintf("  SEM = %s; reliability = %s (observed variance) / %s (model variance)\n",
                format(s$sem, digits = digits),
                format(s$reliability_observed, digits = digits),
                format(s$reliability_model, digits = digits)))
  }
  invisible(x)
}

.check_fit <- function(fit) {
  if (!inherits(fit, "stst_fit")) {
    stop("`fit` must be a fitted `stst_fit` object.", call. = FALSE)
  }
  invisible(TRUE)
}
