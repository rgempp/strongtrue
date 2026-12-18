#' Profile likelihood of Lord's k
#'
#' Refits the four-parameter beta compound binomial model by maximum
#' likelihood with Lord's `k` fixed at each of a grid of values and returns
#' the maximised log-likelihood, the other parameters and the implied
#' reliability. A flat profile shows that the score distribution carries
#' little information about `k`.
#'
#' @section Why profile k:
#' Lord's `k` enters the observed-score distribution only through a small
#' correction to the binomial error model, so with short tests and moderate
#' samples very different values of `k`, each with its own true-score
#' distribution, fit the score frequencies almost equally well: `k` is weakly
#' identified by the score distribution. For that reason [stst_fit()] takes
#' `k` from a reliability coefficient by default (Lord, 1965). The profile
#' makes the weak identification visible for a given data set: the deviance
#' `2 * (max(logLik) - logLik)` stays small over a wide range of `k`, while
#' the implied reliability changes. It also shows how the other parameters
#' trade off against `k`.
#'
#' @param fit A fitted `"stst_fit"` object (any model or method; the profile
#'   is always computed with the 4PCB model by maximum likelihood, with the
#'   limits fixed or free as in `fit`).
#' @param k Values of `k` (non-negative). Default: 21 values from 0 to
#'   `min((n - 2) / 2, max(4 * k_fit, 2))`, where `k_fit` is the `k` of `fit`.
#' @param x An object of class `"stst_profile_k"`.
#' @param level For `plot`: draw a horizontal line at the chi-square (1 df)
#'   quantile of this level, a rough guide only (`k = 0` is a boundary).
#' @param ... Further graphical parameters for `plot`.
#' @return A data.frame of class `"stst_profile_k"` with columns `k`,
#'   `logLik`, `deviance` (`2 * (max(logLik) - logLik)`), `alpha`, `beta`,
#'   `l`, `u`, `reliability` (model-implied) and `converged`; the attribute
#'   `"k_fit"` holds the `k` of `fit`.
#' @references
#' Lord, F. M. (1965). A strong true-score theory, with applications.
#' *Psychometrika, 30*, 239-270.
#' @examples
#' d <- epqr[epqr$scale == "Extraversion" & epqr$sex == "M", c("score", "freq")]
#' fit <- stst_fit(d, n_items = 23, reliability = 0.72, method = "ml")
#' \donttest{
#' pk <- profile_k(fit, k = seq(0, 4, by = 0.5))
#' pk[, c("k", "deviance", "reliability")]
#' plot(pk)
#' }
#' @export
profile_k <- function(fit, k = NULL) {
  .check_fit(fit)
  n <- fit$n_items
  if (n < 3) stop("Lord's k needs at least 3 items.", call. = FALSE)
  k_fit <- fit$params[["k"]]
  if (is.null(k)) {
    k <- seq(0, min((n - 2) / 2, max(4 * k_fit, 2)), length.out = 21L)
  }
  if (!is.numeric(k) || anyNA(k) || any(k < 0) || any(k >= n / 2)) {
    stop("`k` must be non-negative values below n / 2.", call. = FALSE)
  }
  r <- fit$refit
  bounds <- if (is.null(r$bounds) || r$model == "2PB") c(NA, NA) else r$bounds
  d <- data.frame(score = 0:n, freq = as.numeric(fit$freq))
  rows <- lapply(k, function(kk) {
    f <- tryCatch(suppressWarnings(
      stst_fit(d, n_items = n, model = "4PCB", method = "ml", k = kk,
               bounds = bounds, control = r$control)),
      error = function(e) NULL)
    if (is.null(f)) {
      return(data.frame(k = kk, logLik = NA_real_, alpha = NA_real_,
                        beta = NA_real_, l = NA_real_, u = NA_real_,
                        reliability = NA_real_, converged = FALSE))
    }
    p <- f$params
    data.frame(k = kk, logLik = f$ml$loglik, alpha = p[["alpha"]],
               beta = p[["beta"]], l = p[["l"]], u = p[["u"]],
               reliability = f$reliability$implied,
               converged = identical(f$ml$convergence, 0L))
  })
  out <- do.call(rbind, rows)
  out$deviance <- 2 * (max(out$logLik, na.rm = TRUE) - out$logLik)
  out <- out[, c("k", "logLik", "deviance", "alpha", "beta", "l", "u",
                 "reliability", "converged")]
  rownames(out) <- NULL
  attr(out, "k_fit") <- k_fit
  class(out) <- c("stst_profile_k", "data.frame")
  out
}

#' @rdname profile_k
#' @export
plot.stst_profile_k <- function(x, level = 0.95, ...) {
  op <- graphics::par(mfrow = c(1, 2))
  on.exit(graphics::par(op))
  graphics::plot(x$k, x$deviance, type = "b", pch = 16, col = "#0072B2",
                 xlab = "Lord's k", ylab = "Deviance from the maximum", ...)
  if (!is.null(level)) {
    graphics::abline(h = stats::qchisq(level, 1), lty = 3)
  }
  graphics::abline(v = attr(x, "k_fit"), lty = 2, col = "#D55E00")
  graphics::plot(x$k, x$reliability, type = "b", pch = 16, col = "#009E73",
                 xlab = "Lord's k", ylab = "Implied reliability", ...)
  graphics::abline(v = attr(x, "k_fit"), lty = 2, col = "#D55E00")
  invisible(x)
}
