#' Observed-score distribution under a beta true-score model
#'
#' Marginal probabilities `P(X = x)`, `x = 0, ..., n`, when the
#' proportion-correct true score follows a four-parameter beta distribution
#' and the conditional error distribution is binomial (`k = 0`) or Lord's
#' two-term compound binomial (`k != 0`).
#'
#' With `method = "exact"` (default) the beta binomial probabilities are
#' obtained from the finite double sum of Lord (1964) as derived in Hanson
#' (1991), whose terms are all non-negative; for `k != 0` Hanson's (1991)
#' correction of the `k = 0` probabilities is then applied. This is accurate
#' also when `alpha` or `beta` is smaller than one, where the integrand is
#' singular at a limit. With `method = "quadrature"` the integral over
#' `[l, u]` is computed by Gauss-Legendre quadrature with `nodes` nodes.
#'
#' For `k > 0` the two-term approximation may give slightly negative
#' probabilities in the tails; they are returned as computed (not truncated).
#'
#' @param n Number of items.
#' @param alpha,beta,l,u Parameters of the four-parameter beta true-score
#'   distribution.
#' @param k Lord's k.
#' @param nodes Number of quadrature nodes (`method = "quadrature"`).
#' @param method `"exact"` or `"quadrature"`.
#' @return Numeric vector of length `n + 1` named `0:n`.
#' @references
#' Hanson, B. A. (1991). *Method of moments estimates for the four-parameter
#' beta compound binomial model and the calculation of classification
#' consistency indexes* (ACT Research Report 91-5). American College Testing.
#'
#' Lord, F. M. (1965). A strong true-score theory, with applications.
#' *Psychometrika, 30*, 239-270.
#' @examples
#' p <- dbetacbinom(20, alpha = 3, beta = 2, l = 0.1, u = 0.95, k = 1)
#' round(p, 4)
#' sum(p)
#' @export
dbetacbinom <- function(n, alpha, beta, l = 0, u = 1, k = 0, nodes = 200L,
                        method = c("exact", "quadrature")) {
  method <- match.arg(method)
  .check_bounds(l, u)
  if (method == "exact") {
    p0 <- .dbetabinom_exact(n, alpha, beta, l, u)
    out <- if (k != 0) .lord_correction(p0, n, k) else p0
  } else {
    gl <- .gauss_legendre(nodes, l, u)
    g <- dbeta4(gl$nodes, alpha, beta, l, u)
    P <- vapply(seq_along(gl$nodes),
                function(j) dcbinom2(0:n, n, gl$nodes[j], k),
                numeric(n + 1L))
    out <- as.vector(P %*% (g * gl$weights))
  }
  names(out) <- 0:n
  out
}

# P(X = i), i = 0..n, for binomial errors and a four-parameter beta true
# score: with t = (tau - l) / (u - l) ~ Beta(alpha, beta),
#   P(X = i) = C(n, i) sum_r sum_s C(i, r) C(n - i, s) l^(i-r) (1-u)^(n-i-s)
#              (u-l)^(r+s) B(alpha + r, beta + s) / B(alpha, beta)
# (binomial expansion of [(u-l)t + l]^i [(1-u) + (u-l)(1-t)]^(n-i); Lord,
# 1964; Hanson, 1991). Evaluated on the log scale.
.dbetabinom_exact <- function(n, alpha, beta, l, u) {
  w <- u - l
  lw <- log(w)
  ll <- if (l > 0) log(l) else -Inf
  lu <- if (u < 1) log1p(-u) else -Inf
  lB0 <- lbeta(alpha, beta)
  # log B(alpha + r, beta + s) for all r, s >= 0 with r + s <= n, from three
  # vectors of log-gamma values (avoids n^2 calls to lbeta per cell)
  j <- 0:n
  lga <- lgamma(alpha + j)
  lgb <- lgamma(beta + j)
  lgab <- lgamma(alpha + beta + 0:n)
  # a * log(x) with the convention 0 * log(0) = 0
  mlog <- function(a, lx) ifelse(a == 0, 0, a * lx)
  out <- numeric(n + 1L)
  for (i in 0:n) {
    # If l = 0 only r = i contributes; if u = 1 only s = n - i contributes.
    r <- if (l > 0) 0:i else i
    s <- if (u < 1) 0:(n - i) else n - i
    lr <- lchoose(i, r) + mlog(i - r, ll) + r * lw
    ls <- lchoose(n - i, s) + mlog(n - i - s, lu) + s * lw
    lb <- outer(lga[r + 1L], lgb[s + 1L], "+") -
      matrix(lgab[outer(r, s, "+") + 1L], length(r), length(s)) - lB0
    lt <- outer(lr, ls, "+") + lb
    mx <- max(lt)
    out[i + 1L] <- if (is.finite(mx)) {
      exp(lchoose(n, i) + mx) * sum(exp(lt - mx))
    } else 0
  }
  out
}

# Lord's two-term correction applied to the k = 0 marginal probabilities
# (Lord, 1965, Eq. 53-55; Hanson, 1991, Eq. 41):
#   P_k(i) = P_0(i) - k / (n (n - 1)) [pt(i-1) - 2 pt(i) + pt(i+1)],
#   pt(j) = j (n - j) P_0(j).
.lord_correction <- function(p0, n, k) {
  j <- 0:n
  pt <- j * (n - j) * p0
  p0 - k / (n * (n - 1)) * (c(0, pt[-(n + 1L)]) - 2 * pt + c(pt[-1L], 0))
}
