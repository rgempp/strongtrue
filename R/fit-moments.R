#' Lord's k from the reliability
#'
#' Lord's (1965) `k` summarises the heterogeneity of item difficulties in the
#' two-term approximation to the compound binomial distribution (see
#' [dcbinom2()]). Following Hanson (1991), the average error variance under
#' the approximation is set equal to `variance * (1 - reliability)` and the
#' resulting equation is solved for `k`:
#' \deqn{k = \frac{n[(n-1)\rho\sigma^2 - n\sigma^2 + \mu(n-\mu)]}
#'   {2[\mu(n-\mu) - \rho\sigma^2]},}
#' where `n` is the number of items, `mu` and `sigma^2` are the mean and
#' variance of the number-correct scores and `rho` is the reliability
#' (usually KR-20). Negative values (which arise when the reliability does
#' not exceed the one implied by the binomial model, e.g. KR-21) are set to
#' zero, which reduces the model to the binomial error model.
#'
#' @param mean,variance Mean and variance of the observed number-correct
#'   scores. The variance must use the divisor `N` (population variance),
#'   as the moments returned by [stst_fit()] do.
#' @param n_items Number of items.
#' @param reliability Reliability coefficient, in `(0, 1)`.
#' @param truncate Logical; if `TRUE` (default) negative values are set to 0.
#' @return A single number, Lord's `k`.
#' @references
#' Hanson, B. A. (1991). *Method of moments estimates for the four-parameter
#' beta compound binomial model and the calculation of classification
#' consistency indexes* (ACT Research Report 91-5). American College Testing.
#'
#' Lord, F. M. (1965). A strong true-score theory, with applications.
#' *Psychometrika, 30*, 239-270.
#' @examples
#' lord_k(mean = 14.118, variance = 3.987^2, n_items = 23, reliability = 0.72)
#' @export
lord_k <- function(mean, variance, n_items, reliability, truncate = TRUE) {
  K <- n_items
  mnm <- mean * (K - mean)
  num <- K * ((K - 1) * reliability * variance - K * variance + mnm)
  den <- 2 * (mnm - reliability * variance)
  k <- num / den
  if (truncate) k <- pmax(k, 0)
  k
}

# True-score moments ---------------------------------------------------------

# Falling factorial K^(i) = K (K - 1) ... (K - i + 1); equals 1 for i <= 0.
.ff <- function(K, i) if (i <= 0) 1 else prod(K - seq_len(i) + 1)

# Non-central moments (orders 1 to 4) of the proportion-correct true score
# from the factorial moments of the observed scores, for a given Lord's k.
# Recursion implied by the two-term compound binomial (Lord, 1965; Hanson,
# 1991, Eq. 7-8):
#   E[X^(i)] = [K^(i) + c_i] E[tau^i] - c_i E[tau^(i-1)],
#   c_i = k i (i - 1) (K - 2)^(i-2).
# For k = 0 it reduces to E[tau^i] = E[X^(i)] / K^(i) (Keats & Lord, 1962).
.true_moments <- function(fact, K, k) {
  m <- numeric(4)
  m[1] <- fact[1] / K
  for (i in 2:4) {
    ci <- k * i * (i - 1) * .ff(K - 2, i - 2)
    m[i] <- (fact[i] + ci * m[i - 1]) / (.ff(K, i) + ci)
  }
  .moments_from_noncentral(m)
}

.moments_from_noncentral <- function(m) {
  m1 <- m[1]
  v <- m[2] - m1^2
  c3 <- m[3] - 3 * m[2] * m1 + 2 * m1^3
  c4 <- m[4] - 4 * m[3] * m1 + 6 * m[2] * m1^2 - 3 * m1^4
  list(noncentral = m, mean = m1, var = v,
       skew = if (v > 0) c3 / v^1.5 else NA_real_,
       kurt = if (v > 0) c4 / v^2 else NA_real_)
}

# Kurtosis (not excess) of a beta distribution with shapes a, b.
.beta_kurt <- function(a, b) {
  r <- a + b
  3 * (r + 1) * (2 * r^2 + a * b * (r - 6)) / (a * b * (r + 2) * (r + 3))
}

# Distribution fits from true-score moments ---------------------------------

# Four-moment solution (Hanson, 1991, Eq. 11-13). Returns a list with
# `ok`, the parameters (when they exist) and `reason` when not admissible.
.fit_4mom <- function(tm) {
  g3 <- tm$skew
  g4 <- tm$kurt
  bad <- function(why) list(ok = FALSE, reason = why)
  if (!is.finite(g3) || !is.finite(g4)) return(bad("moments not finite"))
  # r = alpha + beta from skewness and kurtosis (Eq. 10-11).
  den <- 6 + 3 * g3^2 - 2 * g4
  r <- 6 * (g4 - g3^2 - 1) / den
  if (!is.finite(r) || r <= 0) return(bad("no real solution for alpha, beta"))
  ab <- 6 * r^2 * (r + 1) / ((r + 2) * (r + 3) * g4 - 3 * (r - 6) * (r + 1))
  disc <- 1 - 4 * ab / r^2
  if (!is.finite(ab) || ab <= 0 || disc < 0) {
    return(bad("no real solution for alpha, beta"))
  }
  sq <- r / 2 * sqrt(disc)
  lo <- r / 2 - sq
  hi <- r / 2 + sq
  # Positive skewness: the larger solution is beta (Hanson, 1991, Eq. 12).
  if (g3 > 0) {
    a <- lo
    b <- hi
  } else {
    a <- hi
    b <- lo
  }
  s <- sqrt(tm$var * (a + b + 1) / (a * b))
  l <- tm$mean - a * s
  u <- tm$mean + b * s
  res <- list(ok = TRUE, alpha = a, beta = b, l = l, u = u, reason = NULL)
  if (!(a > 0 && b > 0)) {
    res$ok <- FALSE
    res$reason <- "alpha or beta not positive"
  } else if (l < 0) {
    res$ok <- FALSE
    res$reason <- "lower limit < 0"
  } else if (u > 1) {
    res$ok <- FALSE
    res$reason <- "upper limit > 1"
  }
  res
}

# Three-moment solution for a given lower limit `l` (u, alpha, beta free;
# Hanson, 1991, Eq. 14-23). With Y = tau - l, the moments A, B, C of orders
# 1 to 3 of Y equal w xi_t with w = u - l and xi_t the moments of the
# standard beta. Eliminating xi_3 (a function of xi_1, xi_2) leaves an
# equation that is linear in w. Returns NULL if no valid solution exists.
.fit_3mom_given_l <- function(l, m) {
  A <- m[1] - l
  B <- m[2] - l^2 - 2 * l * A
  C <- m[3] - l^3 - 3 * l^2 * A - 3 * l * B
  d1 <- B - A^2
  num <- B * (C - A * B) - 2 * C * d1
  den <- A * (C - A * B) - 2 * B * d1
  if (!is.finite(den) || abs(den) < 1e-14 || d1 <= 0) return(NULL)
  w <- num / den
  r <- (A * w - B) / d1
  if (!is.finite(w) || !is.finite(r) || w <= 0 || r <= 0) return(NULL)
  xi1 <- A / w
  if (xi1 <= 0 || xi1 >= 1) return(NULL)
  list(alpha = r * xi1, beta = r * (1 - xi1), l = l, u = l + w)
}

# Moments of 1 - tau from the non-central moments of tau (orders 1 to 3).
.reflect_moments <- function(m) {
  c(1 - m[1], 1 - 2 * m[1] + m[2], 1 - 3 * m[1] + 3 * m[2] - m[3])
}

# Three-moment solution for a given *upper* limit `u`, by reflection:
# 1 - tau has lower limit 1 - u and shape parameters (beta, alpha).
.fit_3mom_given_u <- function(u, m) {
  f <- .fit_3mom_given_l(1 - u, .reflect_moments(m))
  if (is.null(f)) return(NULL)
  list(alpha = f$beta, beta = f$alpha, l = 1 - f$u, u = u)
}

.admissible <- function(f) {
  !is.null(f) && f$alpha > 0 && f$beta > 0 && f$l >= -1e-12 &&
    f$u <= 1 + 1e-12 && f$l < f$u
}

# Two-moment solution on fixed bounds [l, u].
.fit_2mom <- function(tm, l = 0, u = 1) {
  w <- u - l
  mu <- (tm$mean - l) / w
  v <- tm$var / w^2
  if (!(mu > 0 && mu < 1 && v > 0 && v < mu * (1 - mu))) return(NULL)
  r <- mu * (1 - mu) / v - 1
  list(alpha = mu * r, beta = (1 - mu) * r, l = l, u = u)
}

# Cascade used by the method of moments (Hanson, 1991):
#  1. all four parameters free: four moments;
#  2. otherwise three moments (alpha, beta and one limit) with the remaining
#     limit chosen so that the fitted true-score kurtosis is as close as
#     possible to the kurtosis implied by the observed moments: first the
#     two boundary solutions (l = 0 and u = 1), then a grid search over
#     l > 0 (with u < 1) that must strictly improve on the better boundary
#     solution;
#  3. otherwise two moments on [0, 1].
# `fixed` gives fixed limits c(l, u); NA means free. Returns the parameters,
# the number of moments fitted and a description of the rule used.
.fit_true_dist <- function(tm, fixed = c(NA_real_, NA_real_)) {
  fl <- fixed[1]
  fu <- fixed[2]
  m <- tm$noncentral
  notes <- character()
  if (!is.na(fl) && !is.na(fu)) {
    f <- .fit_2mom(tm, fl, fu)
    if (is.null(f)) stop("Two-moment fit on the fixed bounds is not possible.",
                         call. = FALSE)
    return(c(f, list(moments_fit = 2L,
                     rule = "2 moments (both limits fixed)", notes = notes)))
  }
  if (is.na(fl) && is.na(fu)) {
    f4 <- .fit_4mom(tm)
    if (f4$ok) {
      return(list(alpha = f4$alpha, beta = f4$beta, l = f4$l, u = f4$u,
                  moments_fit = 4L, rule = "4 moments", notes = notes))
    }
    notes <- paste0("4-moment solution not admissible (", f4$reason, ")")
    cands <- list(
      list(f = .fit_3mom_given_l(0, m), rule = "3 moments, l = 0"),
      list(f = .fit_3mom_given_u(1, m), rule = "3 moments, u = 1"))
    cands <- Filter(function(z) .admissible(z$f), cands)
    best <- NULL
    best_d <- Inf
    for (cz in cands) {
      d <- (.beta_kurt(cz$f$alpha, cz$f$beta) - tm$kurt)^2
      if (d < best_d) {
        best <- cz
        best_d <- d
      }
    }
    grid <- .grid_search_l(m, tm$kurt)
    if (!is.null(grid) && grid$d < best_d - 1e-12) {
      best <- list(f = grid$f, rule = "3 moments, 0 < l and u < 1")
      best_d <- grid$d
    }
    if (!is.null(best)) {
      return(c(best$f, list(moments_fit = 3L, rule = best$rule,
                            notes = notes)))
    }
    notes <- c(notes, "no admissible 3-moment solution")
    f <- .fit_2mom(tm, 0, 1)
    if (is.null(f)) stop("No admissible beta solution was found.",
                         call. = FALSE)
    return(c(f, list(moments_fit = 2L, rule = "2 moments (l = 0, u = 1)",
                     notes = notes)))
  }
  # One limit fixed: three moments.
  if (!is.na(fl)) {
    f <- .fit_3mom_given_l(fl, m)
    what <- sprintf("3 moments, l fixed at %g", fl)
  } else {
    f <- .fit_3mom_given_u(fu, m)
    what <- sprintf("3 moments, u fixed at %g", fu)
  }
  if (.admissible(f)) {
    return(c(f, list(moments_fit = 3L, rule = what, notes = notes)))
  }
  notes <- sprintf("3-moment solution with the fixed limit is not admissible")
  f <- .fit_2mom(tm, if (is.na(fl)) 0 else fl, if (is.na(fu)) 1 else fu)
  if (is.null(f)) stop("No admissible beta solution was found.", call. = FALSE)
  c(f, list(moments_fit = 2L, rule = "2 moments (fixed limit and the other at its bound)",
            notes = notes))
}

# Grid search over l in (0, mean) for a solution with u < 1 minimising the
# squared difference between fitted and target true-score kurtosis. A local
# refinement follows the best grid point.
.grid_search_l <- function(m, target_kurt, ngrid = 400L) {
  obj <- function(l) {
    f <- .fit_3mom_given_l(l, m)
    if (!.admissible(f) || f$u >= 1) return(NULL)
    list(f = f, d = (.beta_kurt(f$alpha, f$beta) - target_kurt)^2)
  }
  ls <- seq(0, m[1], length.out = ngrid + 2L)[-c(1L, ngrid + 2L)]
  ds <- vapply(ls, function(l) {
    o <- obj(l)
    if (is.null(o)) Inf else o$d
  }, numeric(1))
  if (all(!is.finite(ds))) return(NULL)
  i <- which.min(ds)
  lo <- ls[max(i - 1L, 1L)]
  hi <- ls[min(i + 1L, length(ls))]
  fn <- function(l) {
    o <- obj(l)
    if (is.null(o)) 1e10 else o$d
  }
  opt <- stats::optimize(fn, c(lo, hi), tol = 1e-12)
  l_best <- if (opt$objective < ds[i]) opt$minimum else ls[i]
  obj(l_best)
}
