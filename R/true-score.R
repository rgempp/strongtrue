#' Posterior of the true score given the observed score
#'
#' Empirical Bayes estimate of the proportion-correct true score `tau` of an
#' examinee with number-correct score `x`, with posterior standard deviation
#' and an equal-tailed credible interval, under a fitted strong true score
#' model.
#'
#' @section Method:
#' The prior of `tau` is the fitted four-parameter beta distribution (an
#' empirical Bayes prior: its parameters are estimated from the same test
#' data, and their uncertainty is ignored, see [stst_boot()]) and the
#' likelihood is `P(X = x | tau)`, the binomial or Lord two-term probability
#' of [dcbinom2()] with the fitted `k`. The posterior density is proportional
#' to their product. The two-term approximation can give small negative
#' probabilities; they are floored at 0 in the likelihood and the posterior is
#' renormalised. The posterior is represented by `grid = 4000` atoms
#' placed at equally spaced quantiles of the prior (probability integral
#' transform), which is accurate also when `alpha < 1` or `beta < 1`. The
#' summaries are the posterior mean (expected a posteriori, EAP), the
#' posterior standard deviation and the equal-tailed credible interval, whose
#' limits are the posterior quantiles at `(1 - level) / 2` and
#' `1 - (1 - level) / 2` (the likelihood is treated as constant within the
#' mass of each atom, which makes the posterior distribution function linear
#' in the prior one). With the default grid the mean and standard deviation
#' are accurate to about `1e-5` and the interval limits to about `1e-4` in the
#' proportion-correct metric.
#'
#' This is the interval estimation of true scores with a beta prior used for
#' number-correct scores and, through the transformation, for scale scores in
#' Lee, Brennan and Kolen (2002; ACT Research Report 2002-5). With
#' a conversion table `s(x)`, the true scale score of an examinee with true
#' score `tau` is `E[s(X) | tau]` (the expected scale score), and the summaries
#' for the scale metric are those of the posterior distribution of that
#' function of `tau`.
#'
#' @section Three measures of error for an observed score:
#' For an examinee with observed score `x`, three different quantities are
#' often called "the error" and should not be confused:
#' \itemize{
#'   \item the CSEM, `sqrt(Var(X | tau))`, the spread of the observed scores
#'     of one examinee over hypothetical replications; it is a function of the
#'     true score (see [csem()]), and `csem(at = "observed")` averages it over
#'     the posterior of `tau` given `x`, `sqrt(E[Var(X | tau) | X = x])`;
#'   \item the posterior standard deviation of the true score, `raw_sd =
#'     sqrt(Var(n tau | X = x))`, the uncertainty about the true score of an
#'     examinee whose observed score is `x`; it is smaller than the CSEM
#'     because the prior (the true-score distribution) adds information, and
#'     it goes with the posterior mean `raw_mean`, which is shrunk toward the
#'     mean of the group;
#'   \item the root mean squared error of the observed score itself as an
#'     estimate of the true score, `raw_rmse = sqrt(E[(x - n tau)^2 | X =
#'     x])`, equal to `sqrt(raw_sd^2 + (x - raw_mean)^2)`; it includes the
#'     bias of `x`, which is large at the extremes of the distribution.
#' }
#' To describe the precision of a test at a score level use the CSEM; to
#' report an interval for the true score of a person use the posterior
#' (`raw_lower`, `raw_upper`); to judge how far the reported score itself is
#' likely to be from the true score use `raw_rmse`. All three are model-based
#' and assume the fitted true-score distribution is the right prior for the
#' examinee.
#'
#' @param fit A fitted `"stst_fit"` object.
#' @param x Observed number-correct scores, integers in `0:n`; default all
#'   scores.
#' @param level Credibility level of the interval.
#' @param scale Optional conversion table (see [csem()]).
#' @param grid Number of prior atoms.
#' @return A data.frame with one row per score: `x`, the posterior mean `tau`
#'   (`tau_mean`), `tau_sd`, `tau_lower`, `tau_upper` for the proportion
#'   correct, the same quantities in the raw-score metric (`raw_mean =
#'   n * tau_mean`, `raw_sd`, `raw_lower`, `raw_upper`), `raw_rmse` (the
#'   root mean squared error of the observed score as an estimate of the true
#'   score, `sqrt(E[(x - n tau)^2 | X = x])`) and, with `scale`, in
#'   the scale metric (`scale_mean`, `scale_sd`, `scale_lower`,
#'   `scale_upper`). The credibility level is in the attribute `"level"`.
#' @references
#' Lee, W.-C., Brennan, R. L., & Kolen, M. J. (2002). *Interval estimation for
#' true scores under various scale transformations* (ACT Research Report
#' 2002-5). ACT, Inc.
#' @examples
#' d <- epqr[epqr$scale == "Extraversion" & epqr$sex == "M", c("score", "freq")]
#' fit <- stst_fit(d, n_items = 23, reliability = 0.72)
#' true_score(fit, x = c(0, 5, 12, 23))
#' tab <- epqr_scale[epqr_scale$scale == "Extraversion" &
#'                   epqr_scale$sex == "M" & epqr_scale$form == "new", ]
#' true_score(fit, x = c(5, 12), scale = tab)
#' predict(fit, newdata = c(5, 12))
#' @export
true_score <- function(fit, x = 0:fit$n_items, level = 0.95, scale = NULL,
                       grid = 4000L) {
  .check_fit(fit)
  n <- fit$n_items
  if (!is.numeric(x) || anyNA(x) || any(x != round(x)) || any(x < 0 | x > n)) {
    stop("`x` must be integer scores in 0:", n, ".", call. = FALSE)
  }
  if (!is.numeric(level) || length(level) != 1L || !(level > 0 && level < 1)) {
    stop("`level` must be in (0, 1).", call. = FALSE)
  }
  s <- .scale_vec(scale, n)
  k <- fit$params[["k"]]
  at <- .post_atoms(fit, grid)
  W <- .post_weights(at, x)
  a <- (1 - level) / 2
  pr <- c(a, 1 - a)
  tauS <- t(vapply(seq_along(x), function(j) {
    w <- W[, j]
    if (anyNA(w)) return(rep(NA_real_, 4L))
    c(.wmoments(at$tau, w), .post_quantile(w, pr, fit$params))
  }, numeric(4L)))
  out <- data.frame(x = x, tau_mean = tauS[, 1L], tau_sd = tauS[, 2L],
                    tau_lower = tauS[, 3L], tau_upper = tauS[, 4L])
  out$raw_mean <- n * out$tau_mean
  out$raw_sd <- n * out$tau_sd
  out$raw_lower <- n * out$tau_lower
  out$raw_upper <- n * out$tau_upper
  out$raw_rmse <- sqrt(out$raw_sd^2 + (x - out$raw_mean)^2)
  if (!is.null(s)) {
    ts <- .cond_scale(at$tau, n, k, s)$E
    # the true scale score E[s(X) | tau]; if it is non-decreasing in tau the
    # interval is the image of the interval for tau
    mono <- all(diff(.cond_scale(seq(fit$params[["l"]], fit$params[["u"]],
                                     length.out = 501L), n, k, s)$E) >= -1e-10)
    sS <- t(vapply(seq_along(x), function(j) {
      w <- W[, j]
      if (anyNA(w)) return(rep(NA_real_, 4L))
      q <- if (mono) .cond_scale(c(out$tau_lower[j], out$tau_upper[j]), n, k, s)$E
           else .wquantile_atoms(ts, w, pr)
      c(.wmoments(ts, w), q)
    }, numeric(4L)))
    out$scale_mean <- sS[, 1L]
    out$scale_sd <- sS[, 2L]
    out$scale_lower <- sS[, 3L]
    out$scale_upper <- sS[, 4L]
  }
  attr(out, "level") <- level
  out
}

#' Predict the true score of new examinees
#'
#' `predict()` method for `"stst_fit"` objects: the posterior of the true
#' score given observed scores, see [true_score()].
#'
#' @param object A fitted `"stst_fit"` object.
#' @param newdata Observed number-correct scores: a numeric vector, or a
#'   data.frame with a column `score` (or `x`). Default: all scores `0:n`.
#' @param level,scale,... `level` and `scale` as in [true_score()]; other
#'   arguments (e.g. `grid`) are passed to it.
#' @return The data.frame of [true_score()], with one row for each element of
#'   `newdata`.
#' @seealso [true_score()]
#' @examples
#' d <- epqr[epqr$scale == "Extraversion" & epqr$sex == "M", c("score", "freq")]
#' fit <- stst_fit(d, n_items = 23, reliability = 0.72)
#' predict(fit, newdata = c(8, 15))
#' @export
predict.stst_fit <- function(object, newdata, level = 0.95, scale = NULL, ...) {
  if (missing(newdata) || is.null(newdata)) {
    x <- 0:object$n_items
  } else if (is.data.frame(newdata)) {
    col <- intersect(c("score", "x"), names(newdata))
    if (!length(col)) {
      stop("`newdata` needs a column `score` or `x`.", call. = FALSE)
    }
    x <- newdata[[col[1L]]]
  } else {
    x <- newdata
  }
  true_score(object, x = x, level = level, scale = scale, ...)
}
