# Negative probabilities of Lord's two-term approximation -------------------

# Summaries of the negative probabilities that the two-term approximation
# produces under the fitted model (params: alpha, beta, l, u, k; n items).
# Expectations over tau use a Gauss-Jacobi rule with `m` nodes for the fitted
# beta distribution.
.lord_negative <- function(params, n, m = 200L) {
  k <- params[["k"]]
  out <- list(k = k, k_ratio = k / n, min_marginal = NA_real_,
              neg_marginal = 0, neg_conditional = 0, max_neg_conditional = 0,
              csem_change = 0, csem_change_max = 0)
  marg <- dbetacbinom(n, params[["alpha"]], params[["beta"]], params[["l"]],
                      params[["u"]], k)
  out$min_marginal <- min(marg)
  out$neg_marginal <- sum(pmin(marg, 0))
  if (k <= 0 || n < 3) return(out)
  g <- .gauss_jacobi_beta(m, params[["alpha"]], params[["beta"]])
  tau <- params[["l"]] + (params[["u"]] - params[["l"]]) * g$nodes
  w <- g$weights
  P <- .cb2_mat(n, tau, k)
  neg <- rowSums(pmin(P, 0))
  out$neg_conditional <- sum(w * neg)
  out$max_neg_conditional <- min(neg)
  # conditional SD after truncation and renormalisation vs the formula
  Pt <- pmax(P, 0)
  Pt <- Pt / rowSums(Pt)
  x <- 0:n
  mt <- as.vector(Pt %*% x)
  sdt <- sqrt(pmax(as.vector(Pt %*% x^2) - mt^2, 0))
  sdf <- sqrt(pmax((n - 2 * k) * tau * (1 - tau), 0))
  out$csem_change <- sum(w * abs(sdt - sdf)) / sum(w * sdf)
  out$csem_change_max <- max(abs(sdt - sdf))
  out
}

.lord_note <- function(chk, tol = 1e-3) {
  if (is.null(chk) || chk$k <= 0) return(character())
  if (chk$neg_marginal < 0 || -chk$neg_conditional > tol) {
    sprintf(paste0("Lord's two-term approximation gives negative ",
                   "probabilities (expected mass %.2g per examinee; k/n = %.3f); ",
                   "see lord_check()."), -chk$neg_conditional, chk$k_ratio)
  } else character()
}

#' Check the negative probabilities of Lord's two-term approximation
#'
#' Lord's (1965) two-term approximation to the compound binomial distribution
#' is not a probability distribution for every true score: for some `tau`
#' and extreme scores `x` it gives small negative values of
#' `P(X = x | tau, k)`, and, more rarely, negative marginal probabilities.
#' `lord_check()` quantifies them under a fitted model, so that the user can
#' judge whether the results depend on how they are handled.
#'
#' @section How the package handles them:
#' The marginal distribution of the observed scores ([dbetacbinom()]) is
#' computed exactly from the two-term approximation and sums to 1; negative
#' marginal values are kept in the moments and fitted frequencies (as in the
#' reference programs), floored at `1e-12` inside the ML log-likelihood (only
#' cells with observed frequency > 0 enter it) and set to zero, with
#' renormalisation, by [simulate.stst_fit()]. The conditional CSEM given `tau`
#' uses the closed-form variance `(n - 2k) tau (1 - tau)` and the scale-score
#' CSEM the probabilities as computed, without truncation, as the reference
#' programs do. Where a probability must be nonnegative (the posterior of
#' `tau` in [true_score()] and `csem(at = "observed")`, and the conditional
#' classification indices of [classify()]), negative values are set to zero
#' and the distribution renormalised.
#'
#' The size of the problem depends mainly on `k / n`. In the data sets used to
#' validate the package (`k / n` up to about .10) the expected negative mass
#' per examinee is below `1e-3` and truncation changes the conditional
#' standard deviation by less than 0.5% on average; with `k / n` near .2 the
#' change can reach several percent at the extremes of the scale. A note is
#' added to the fit when the expected negative mass exceeds `1e-3` or a
#' marginal probability is negative.
#'
#' @param fit A fitted `"stst_fit"` object.
#' @param m Number of Gauss-Jacobi nodes for the expectations over `tau`.
#' @param x An object of class `"stst_lord_check"`.
#' @param digits Digits to print.
#' @param ... Ignored.
#' @return An object of class `"stst_lord_check"`: a list with `k`,
#'   `k_ratio` (`k / n`), `min_marginal` and `neg_marginal` (smallest and sum
#'   of the negative marginal probabilities), `neg_conditional` (expected
#'   negative mass of `P(X = x | tau)` per examinee, over the fitted
#'   true-score distribution), `max_neg_conditional` (most negative mass at
#'   any `tau`), `csem_change` (mean absolute change of the conditional
#'   standard deviation when the negative probabilities are set to zero and
#'   the rest renormalised, relative to the mean CSEM) and `csem_change_max`
#'   (largest absolute change, raw-score units).
#' @references
#' Lord, F. M. (1965). A strong true-score theory, with applications.
#' *Psychometrika, 30*, 239-270.
#' @examples
#' d <- epqr[epqr$scale == "Lie" & epqr$sex == "F", c("score", "freq")]
#' fit <- stst_fit(d, n_items = 21, reliability = 0.78)
#' lord_check(fit)
#' @export
lord_check <- function(fit, m = 200L) {
  .check_fit(fit)
  structure(.lord_negative(fit$params, fit$n_items, m), class = "stst_lord_check")
}

#' @rdname lord_check
#' @export
print.stst_lord_check <- function(x, digits = 3, ...) {
  cat("Negative probabilities of Lord's two-term approximation\n")
  cat(sprintf("k = %.4g, k/n = %.3f\n", x$k, x$k_ratio))
  if (x$k <= 0) {
    cat("k = 0: binomial errors, no negative probabilities.\n")
    return(invisible(x))
  }
  cat(sprintf("Marginal: smallest probability %s; negative mass %s\n",
              format(signif(x$min_marginal, digits)),
              format(signif(x$neg_marginal, digits))))
  cat(sprintf("Conditional: expected negative mass per examinee %s (worst tau: %s)\n",
              format(signif(x$neg_conditional, digits)),
              format(signif(x$max_neg_conditional, digits))))
  cat(sprintf("Effect of truncation on the conditional SD: %.2f%% on average, at most %s raw points\n",
              100 * x$csem_change, format(signif(x$csem_change_max, digits))))
  invisible(x)
}
