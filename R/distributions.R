#' Four-parameter beta distribution
#'
#' Density, distribution function, quantile function and random generation
#' for the beta distribution with shape parameters `alpha`, `beta` on the
#' interval `[l, u]`.
#'
#' @param x,q Vector of quantiles.
#' @param p Vector of probabilities.
#' @param n Number of observations.
#' @param alpha,beta Positive shape parameters.
#' @param l,u Lower and upper bounds, `0 <= l < u <= 1` for proportion-correct
#'   true scores (any `l < u` is accepted).
#' @param log,log.p Logical; return log values.
#' @param lower.tail Logical; if `TRUE`, probabilities are `P[X <= x]`.
#' @return `dbeta4` gives the density, `pbeta4` the distribution function,
#'   `qbeta4` the quantile function and `rbeta4` random deviates.
#' @name beta4
NULL

#' @rdname beta4
#' @export
dbeta4 <- function(x, alpha, beta, l = 0, u = 1, log = FALSE) {
  .check_bounds(l, u)
  z <- (x - l) / (u - l)
  d <- stats::dbeta(z, alpha, beta, log = TRUE) - log(u - l)
  if (log) d else exp(d)
}

#' @rdname beta4
#' @export
pbeta4 <- function(q, alpha, beta, l = 0, u = 1, lower.tail = TRUE,
                   log.p = FALSE) {
  .check_bounds(l, u)
  stats::pbeta((q - l) / (u - l), alpha, beta, lower.tail = lower.tail,
               log.p = log.p)
}

#' @rdname beta4
#' @export
qbeta4 <- function(p, alpha, beta, l = 0, u = 1, lower.tail = TRUE,
                   log.p = FALSE) {
  .check_bounds(l, u)
  l + (u - l) * stats::qbeta(p, alpha, beta, lower.tail = lower.tail,
                             log.p = log.p)
}

#' @rdname beta4
#' @export
rbeta4 <- function(n, alpha, beta, l = 0, u = 1) {
  .check_bounds(l, u)
  l + (u - l) * stats::rbeta(n, alpha, beta)
}

#' Lord's two-term approximation to the compound binomial
#'
#' Conditional probability of a number-correct score given the
#' proportion-correct true score `tau`, under Lord's (1965) two-term
#' approximation to the compound binomial distribution:
#' \deqn{P(X = x \mid \tau, k) = b(x; n, \tau) - k\,\tau(1-\tau)
#'   [b(x; n-2, \tau) - 2 b(x-1; n-2, \tau) + b(x-2; n-2, \tau)].}
#' With `k = 0` it reduces to the binomial distribution.
#'
#' @param x Vector of scores (integers in `0:n`).
#' @param n Number of items.
#' @param tau Proportion-correct true score (scalar).
#' @param k Lord's k (heterogeneity of item difficulties).
#' @param truncate Logical; if `TRUE`, negative probabilities that the
#'   approximation can produce are set to zero and the result renormalised
#'   over `0:n`.
#' @return Vector of probabilities.
#' @export
dcbinom2 <- function(x, n, tau, k = 0, truncate = FALSE) {
  stopifnot(length(tau) == 1L, length(n) == 1L, n >= 2)
  b0 <- stats::dbinom(x, n, tau)
  b2 <- stats::dbinom(x, n - 2, tau) -
    2 * stats::dbinom(x - 1, n - 2, tau) +
    stats::dbinom(x - 2, n - 2, tau)
  p <- b0 - k * tau * (1 - tau) * b2
  if (truncate) {
    full <- dcbinom2(0:n, n, tau, k, truncate = FALSE)
    tot <- sum(pmax(full, 0))
    p <- pmax(p, 0) / tot
  }
  p
}

.check_bounds <- function(l, u) {
  if (any(!(l < u))) stop("`l` must be smaller than `u`.", call. = FALSE)
  invisible(TRUE)
}
