# Maximum likelihood estimation ------------------------------------------------
#
# The observed frequencies f_x (x = 0..n) are multinomial with cell
# probabilities P(X = x) given by the model's marginal distribution
# (dbetacbinom(), exact method). The log-likelihood used is
#   sum_x f_x log P(X = x),
# i.e. the log-likelihood of the N individual scores (the multinomial
# coefficient is omitted).
#
# Unconstrained parameterisation theta (free parameters only):
#   log alpha, log beta,
#   l free and u free : l = plogis(a),  u = l + (1 - l) plogis(b)
#   only l free       : l = u0 plogis(a)
#   only u free       : u = l0 + (1 - l0) plogis(b)
#   k free            : k = k_max plogis(c)
# so that 0 <= l < u <= 1 and 0 <= k <= k_max hold for every theta.

.ml_floor <- 1e-12

.ml_spec <- function(fixed, k_free, k, k_max) {
  list(l = fixed[1], u = fixed[2], k_free = k_free,
       k = if (k_free) NA_real_ else k, k_max = k_max)
}

.ml_npar <- function(spec) {
  2L + is.na(spec$l) + is.na(spec$u) + spec$k_free
}

.ml_unpack <- function(theta, spec) {
  lfree <- is.na(spec$l)
  ufree <- is.na(spec$u)
  pos <- 2L
  if (lfree) { pos <- pos + 1L; za <- stats::plogis(theta[pos]) }
  if (ufree) { pos <- pos + 1L; zb <- stats::plogis(theta[pos]) }
  if (lfree && ufree) {
    l <- za
    u <- l + (1 - l) * zb
  } else if (lfree) {
    u <- spec$u
    l <- u * za
  } else if (ufree) {
    l <- spec$l
    u <- l + (1 - l) * zb
  } else {
    l <- spec$l
    u <- spec$u
  }
  k <- if (spec$k_free) spec$k_max * stats::plogis(theta[pos + 1L]) else spec$k
  c(alpha = exp(theta[1L]), beta = exp(theta[2L]), l = l, u = u, k = k)
}

.ml_pack <- function(p, spec) {
  cl <- function(x, lo, hi) min(max(x, lo), hi)
  th <- c(log(p[["alpha"]]), log(p[["beta"]]))
  lfree <- is.na(spec$l)
  ufree <- is.na(spec$u)
  l <- p[["l"]]
  u <- p[["u"]]
  if (lfree && ufree) {
    l <- cl(l, 0.01, 0.9)
    th <- c(th, stats::qlogis(l),
            stats::qlogis(cl((u - l) / (1 - l), 0.02, 0.98)))
  } else if (lfree) {
    th <- c(th, stats::qlogis(cl(l / spec$u, 0.02, 0.98)))
  } else if (ufree) {
    th <- c(th, stats::qlogis(cl((u - spec$l) / (1 - spec$l), 0.02, 0.98)))
  }
  if (spec$k_free) {
    th <- c(th, stats::qlogis(cl(p[["k"]] / spec$k_max, 0.01, 0.99)))
  }
  th
}

# Cell probabilities of the model (no names).
.ml_prob <- function(p, K) {
  p0 <- .dbetabinom_exact(K, p[[1L]], p[[2L]], p[[3L]], p[[4L]])
  if (p[[5L]] != 0) .lord_correction(p0, K, p[[5L]]) else p0
}

.ml_loglik <- function(prob, freq) {
  pos <- freq > 0
  sum(freq[pos] * log(pmax(prob[pos], .ml_floor)))
}

.ml_nll <- function(theta, spec, freq, K) {
  p <- .ml_unpack(theta, spec)
  if (anyNA(p) || !all(is.finite(p)) || !(p[[3L]] < p[[4L]]) ||
      p[[1L]] > 1e6 || p[[2L]] > 1e6) {
    return(1e10)
  }
  prob <- tryCatch(.ml_prob(p, K), error = function(e) NULL,
                   warning = function(w) NULL)
  if (is.null(prob) || anyNA(prob) || !all(is.finite(prob))) return(1e10)
  -.ml_loglik(prob, freq)
}

# Box constraints on theta: they stop the optimiser from drifting along the
# flat directions towards the boundary (a limit at 0 or 1, alpha or beta
# very large or small). With logit(-10) = 4.5e-5 a value at the bound is
# always flagged as a boundary solution (tolerance 1e-3 by default).
.ml_bounds <- function(spec) {
  np <- .ml_npar(spec)
  list(lower = c(-7, -7, rep(-10, np - 2L)), upper = c(9, 9, rep(10, np - 2L)))
}

# Optimisation of the negative log-likelihood from `theta0`: L-BFGS-B first;
# if it does not report convergence, or fails, nlminb (also with bounds) is
# tried and the better solution is kept.
.ml_optimize <- function(theta0, spec, freq, K, maxit = 500L) {
  fn <- function(th) .ml_nll(th, spec, freq, K)
  np <- length(theta0)
  bd <- .ml_bounds(spec)
  theta0 <- pmin(pmax(theta0, bd$lower + 1e-6), bd$upper - 1e-6)
  res <- function(par, value, conv, iter, opt, msg) {
    list(par = par, value = value, convergence = conv, iterations = iter,
         optimizer = opt, message = msg)
  }
  o1 <- tryCatch(
    stats::optim(theta0, fn, method = "L-BFGS-B", lower = bd$lower,
                 upper = bd$upper,
                 control = list(maxit = maxit, factr = 1e4, pgtol = 0,
                                ndeps = rep(1e-5, np))),
    error = function(e) NULL)
  r1 <- if (is.null(o1)) NULL else
    res(o1$par, o1$value, o1$convergence, unname(o1$counts[["gradient"]]),
        "L-BFGS-B", if (is.null(o1$message)) "" else o1$message)
  if (!is.null(r1) && r1$convergence == 0L && r1$value < 1e9) return(r1)
  o2 <- tryCatch(
    stats::nlminb(if (is.null(r1)) theta0 else r1$par, fn,
                  lower = bd$lower, upper = bd$upper,
                  control = list(iter.max = maxit, eval.max = 2 * maxit,
                                 rel.tol = 1e-13)),
    error = function(e) NULL)
  r2 <- if (is.null(o2)) NULL else
    res(o2$par, o2$objective, o2$convergence, o2$iterations, "nlminb",
        o2$message)
  if (is.null(r1)) return(r2)
  if (is.null(r2)) return(r1)
  if (r2$value < r1$value - 1e-10 || r1$value >= 1e9) r2 else r1
}

# One optimisation problem. `start` is a vector of natural parameters.
.ml_core <- function(start, spec, freq, K, maxit) {
  th0 <- .ml_pack(start, spec)
  o <- .ml_optimize(th0, spec, freq, K, maxit)
  if (is.null(o)) return(NULL)
  o$spec <- spec
  o$nat <- .ml_unpack(o$par, spec)
  o$loglik <- -o$value
  o
}

# Default starting values (used when the moment solution is unavailable).
.ml_default_start <- function(freq, K, spec, k0) {
  om <- .obs_moments(freq)
  mu <- min(max(om$mean / K, 0.05), 0.95)
  vt <- (om$var / K^2 - mu * (1 - mu) / K) / (1 - 1 / K)
  if (!is.finite(vt) || vt <= 0 || vt >= mu * (1 - mu)) {
    vt <- 0.3 * mu * (1 - mu)
  }
  r <- mu * (1 - mu) / vt - 1
  l <- if (is.na(spec$l)) 0.05 else spec$l
  u <- if (is.na(spec$u)) 0.95 else spec$u
  c(alpha = mu * r, beta = (1 - mu) * r, l = l, u = u, k = k0)
}

# Full ML procedure with boundary handling. Returns the final core fit with
# the notes (`boundary`, `notes`) attached.
.ml_run <- function(freq, K, spec, starts, tol, maxit) {
  fits <- lapply(starts, function(s) .ml_core(s, spec, freq, K, maxit))
  fits <- Filter(Negate(is.null), fits)
  if (!length(fits)) stop("The likelihood could not be maximised.",
                          call. = FALSE)
  ok <- vapply(fits, function(f) f$convergence == 0L, logical(1))
  ll <- vapply(fits, function(f) f$loglik, numeric(1))
  if (any(ok)) ll[!ok] <- -Inf
  fit <- fits[[which.max(ll)]]
  notes <- character()
  boundary <- character()
  for (it in 1:3) {
    p <- fit$nat
    sp <- fit$spec
    changed <- FALSE
    if (is.na(sp$l) && p[["l"]] < tol) {
      sp$l <- 0
      boundary <- c(boundary, "l")
      changed <- TRUE
    }
    if (is.na(sp$u) && 1 - p[["u"]] < tol) {
      sp$u <- 1
      boundary <- c(boundary, "u")
      changed <- TRUE
    }
    if (isTRUE(sp$k_free) && p[["k"]] < tol) {
      sp$k_free <- FALSE
      sp$k <- 0
      boundary <- c(boundary, "k")
      changed <- TRUE
    }
    if (isTRUE(sp$k_free) && p[["k"]] > sp$k_max * (1 - tol)) {
      sp$k_free <- FALSE
      sp$k <- sp$k_max
      boundary <- c(boundary, "kmax")
      changed <- TRUE
    }
    if (!changed) break
    if (!is.na(sp$l)) p[["l"]] <- sp$l
    if (!is.na(sp$u)) p[["u"]] <- sp$u
    if (!sp$k_free) p[["k"]] <- sp$k
    f2 <- .ml_core(p, sp, freq, K, maxit)
    if (is.null(f2) || f2$loglik < fit$loglik - 0.01) {
      notes <- c(notes, "Refit with the boundary value fixed was worse; the interior solution is kept.")
      boundary <- setdiff(boundary, c("l", "u", "k", "kmax"))
      break
    }
    fit <- f2
  }
  if (length(boundary)) {
    lab <- c(l = "lower limit l = 0", u = "upper limit u = 1", k = "k = 0",
             kmax = sprintf("k at its upper bound k_max = %g (k is weakly identified)", fit$spec$k_max))
    notes <- c(sprintf("Boundary solution: %s; the model was refitted with %s fixed.",
                       paste(lab[boundary], collapse = " and "),
                       if (length(boundary) > 1L) "these values" else "this value"),
               notes)
  }
  fit$boundary <- boundary
  fit$notes <- notes
  fit
}

# Hessian of the negative log-likelihood in the unconstrained parameters.
.ml_hessian <- function(fit, freq, K) {
  fn <- function(th) .ml_nll(th, fit$spec, freq, K)
  H <- tryCatch(stats::optimHess(fit$par, fn,
                                 control = list(ndeps = rep(1e-4, length(fit$par)))),
                error = function(e) NULL)
  if (is.null(H)) return(NULL)
  (H + t(H)) / 2
}

# Moments of the (standard-beta based) true-score distribution on the
# proportion scale, in the format of `.true_moments()`.
.beta4_moments <- function(a, b, l, u) {
  w <- u - l
  r <- a + b
  v <- w^2 * a * b / (r^2 * (r + 1))
  list(noncentral = rep(NA_real_, 4), mean = l + w * a / r, var = v,
       skew = 2 * (b - a) * sqrt(r + 1) / ((r + 2) * sqrt(a * b)),
       kurt = .beta_kurt(a, b))
}

# Model-implied reliability: variance of the true score on the raw scale over
# the variance of the model-implied observed distribution.
.implied_rel <- function(p, K) {
  prob <- .ml_prob(p, K)
  fm <- .prob_moments(prob)
  K^2 * .beta4_moments(p[["alpha"]], p[["beta"]], p[["l"]], p[["u"]])$var /
    fm$sd^2
}

# Variance matrix of the natural parameters (alpha, beta, l, u, k; zero rows
# for fixed ones) by the delta method from the inverse Hessian. Also returns
# a function giving the standard error of any smooth function of them.
.ml_vcov <- function(object) {
  ml <- object$ml
  nm <- c("alpha", "beta", "l", "u", "k")
  free <- ml$free
  empty <- matrix(NA_real_, 5, 5, dimnames = list(nm, nm))
  H <- ml$hessian
  if (is.null(H) || anyNA(H)) return(list(V = empty, ok = FALSE, free = free))
  ev <- eigen(H, symmetric = TRUE, only.values = TRUE)$values
  if (!all(is.finite(ev)) || min(ev) <= 1e-8 * max(abs(ev))) {
    return(list(V = empty, ok = FALSE, free = free))
  }
  Vth <- solve(H)
  th <- ml$theta
  spec <- ml$spec
  J <- .num_jac(function(t) .ml_unpack(t, spec), th)
  V <- J %*% Vth %*% t(J)
  dimnames(V) <- list(nm, nm)
  list(V = V, ok = TRUE, free = free, Vth = Vth)
}

.num_jac <- function(f, x, h = 1e-6) {
  f0 <- f(x)
  J <- matrix(0, length(f0), length(x))
  for (j in seq_along(x)) {
    xp <- xm <- x
    xp[j] <- x[j] + h
    xm[j] <- x[j] - h
    J[, j] <- (f(xp) - f(xm)) / (2 * h)
  }
  J
}

# Standard error of a scalar function g(natural parameters), delta method.
.ml_se_fun <- function(object, g) {
  vc <- .ml_vcov(object)
  if (!vc$ok) return(NA_real_)
  ml <- object$ml
  gr <- drop(.num_jac(function(t) g(.ml_unpack(t, ml$spec)), ml$theta))
  sqrt(max(drop(t(gr) %*% vc$Vth %*% gr), 0))
}

# The ML branch of stst_fit(). `kstart`: starting k when k is estimated.
.stst_fit_ml <- function(d, K, model, bounds, kmode, kval, k_source, rel_in,
                         warn, control, cl) {
  ctl <- list(boundary_tol = 1e-3, k_max = 5, maxit = 500L)
  ctl[names(control)] <- control
  om <- d$moments
  if (!(om$var > 0)) stop("The observed scores have no variance.",
                          call. = FALSE)
  k_free <- kmode == "estimate"
  k_max <- max(ctl$k_max, 2 * kval)
  spec <- .ml_spec(bounds, k_free, kval, k_max)
  if (k_free) kval <- min(max(kval, 0.05), k_max * 0.9)

  # starting values: moment solution (when admissible) and defaults
  starts <- list()
  tm <- tryCatch(.true_moments(om$fact, K, kval), error = function(e) NULL)
  ft <- NULL
  if (!is.null(tm) && is.finite(tm$var) && tm$var > 0) {
    ft <- tryCatch(.fit_true_dist(tm, bounds), error = function(e) NULL)
  }
  if (!is.null(ft)) {
    starts[[1L]] <- c(alpha = ft$alpha, beta = ft$beta, l = ft$l, u = ft$u,
                      k = kval)
  }
  starts[[length(starts) + 1L]] <- .ml_default_start(d$freq, K, spec, kval)
  # the default start is only used when the first one does not converge
  fit <- .ml_run(starts[1L], K = K, freq = d$freq, spec = spec,
                 tol = ctl$boundary_tol, maxit = ctl$maxit)
  if (fit$convergence != 0L && length(starts) > 1L) {
    f2 <- .ml_run(starts, K = K, freq = d$freq, spec = spec,
                  tol = ctl$boundary_tol, maxit = ctl$maxit)
    if (f2$convergence == 0L || f2$loglik > fit$loglik) fit <- f2
  }
  p <- fit$nat
  fspec <- fit$spec
  prob <- .ml_prob(p, K)
  names(prob) <- NULL
  if (fit$convergence != 0L) {
    warn <- c(warn, sprintf("Optimiser (%s) did not report convergence: %s",
                            fit$optimizer, fit$message))
    warning("The maximum likelihood optimiser did not converge.",
            call. = FALSE)
  }
  if (any(prob < 0)) {
    msg <- sprintf("Negative fitted probabilities (min = %.3g) at the ML solution (floored at %g in the likelihood).",
                   min(prob), .ml_floor)
    warn <- c(warn, msg)
    if (any(prob < 0 & d$freq > 0)) warning(msg, call. = FALSE)
  }
  warn <- c(warn, fit$notes)
  H <- .ml_hessian(fit, d$freq, K)
  free <- c("alpha", "beta", if (is.na(fspec$l)) "l", if (is.na(fspec$u)) "u",
            if (fspec$k_free) "k")
  efreq <- d$N * prob
  fm <- .prob_moments(prob)
  tmo <- .beta4_moments(p[["alpha"]], p[["beta"]], p[["l"]], p[["u"]])
  mom <- cbind(
    raw = c(om$mean, om$sd, om$skew, om$kurt),
    fitted = c(fm$mean, fm$sd, fm$skew, fm$kurt),
    true = c(K * tmo$mean, K * sqrt(tmo$var), tmo$skew, tmo$kurt))
  rownames(mom) <- c("mean", "sd", "skew", "kurt")
  npar <- .ml_npar(fspec)
  rel <- list(input = rel_in, kr20 = d$kr20, kr21 = d$kr21,
              k_source = if (k_free) "estimated by maximum likelihood"
                         else k_source,
              implied = K^2 * tmo$var / fm$sd^2)
  gof <- .gof_chisq(d$freq, efreq, npar)
  start_used <- starts[[1L]]
  ml <- list(optimizer = fit$optimizer, convergence = fit$convergence,
             iterations = fit$iterations, message = fit$message,
             loglik = fit$loglik, theta = fit$par, spec = fspec,
             hessian = H, free = free, boundary = fit$boundary,
             start = start_used, k_max = k_max)
  structure(list(
    call = cl, model = model, method = "ml", n_items = K, N = d$N,
    freq = d$freq, params = p, moments = mom,
    fit_rule = list(moments_fit = NA_integer_,
                    rule = "maximum likelihood", notes = fit$notes),
    fitted = list(prob = prob, freq = efreq),
    reliability = rel, gof = gof, warnings = warn,
    true_moments = tmo, input_type = d$type, npar = npar, ml = ml),
    class = "stst_fit")
}
