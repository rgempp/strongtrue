#' Inference for `stst_fit` objects
#'
#' Log-likelihood, variance matrix, Wald confidence intervals, model
#' comparison and simulation for fitted strong true score models.
#'
#' @section Log-likelihood:
#' `logLik()` is the multinomial log-likelihood of the observed score
#' frequencies, `sum(freq * log(prob))`, evaluated at the estimates (for both
#' estimation methods); it is the log-likelihood of the `N` individual
#' scores, so the multinomial coefficient is not included. Fitted
#' probabilities below `1e-12` (the two-term approximation can give negative
#' ones) are floored at that value. The degrees of freedom are the number of
#' free parameters: for `method = "ml"` the parameters that were estimated
#' (`alpha`, `beta`, the limits that are not fixed and `k` when
#' `k = "estimate"`; a limit found to be on its boundary is refitted as
#' fixed and not counted); for `method = "moments"`, the number of moments
#' fitted. `AIC()` and `BIC()` therefore work. Note that moment estimates are
#' not maximisers, so their `logLik` is not larger than that of the ML fit of
#' the same model.
#'
#' @section Variance matrix and intervals:
#' For `method = "ml"`, `vcov()` inverts the numerical Hessian of the negative
#' log-likelihood (`stats::optimHess()`) in the unconstrained parameters
#' (`log(alpha)`, `log(beta)`, logit-type transforms of the limits, and of `k`
#' when estimated) and maps it to the natural parameters by the delta method.
#' By default only the free parameters are returned. Fixed parameters (user
#' `bounds`, boundary solutions, `k` fixed at Lord's value) have no sampling
#' variance here: in particular, with `k = "lord"` the uncertainty in `k` is
#' ignored. If the Hessian is not positive definite (for example when the
#' likelihood is flat in a direction, as can happen for `k` and the
#' limits), the matrix is `NA` with a warning. For `method = "moments"`,
#' `vcov()` returns `NULL` with a message: use the bootstrap ([stst_boot()],
#' whose `vcov()` method gives the covariance of the replicates) or
#' `method = "ml"`.
#'
#' `confint()` gives Wald intervals `estimate +/- z * se`. With
#' `log_shapes = TRUE` the intervals for `alpha` and `beta` are computed on the
#' log scale and back-transformed, which keeps them positive. Intervals for
#' the limits are truncated to `[0, 1]`.
#'
#' With `method = "boot"` the intervals are the equal-tailed percentile
#' intervals of the bootstrap replicates of the parameters ([stst_boot()],
#' with `R` replicates of the given `type`, or a `stst_boot` object passed as
#' `boot`); this is also the way to obtain intervals for moment estimates.
#' For a moment fit `method = "wald"` (the default) is not available, and a
#' message announces that the bootstrap is used (an explicit
#' `method = "wald"` is an error).
#'
#' @section Model comparison:
#' `anova()` compares two or more fits to the same frequency table. Between
#' consecutive models, a likelihood-ratio test is reported when both were
#' fitted by maximum likelihood and one is a restriction of the other (the
#' restricted model fixes at a value parameters that the larger model
#' estimates, e.g. 2PB in 4PB, or `k = 0` in the model with `k` estimated;
#' the other parameters are free or fixed identically). The test has degrees
#' of freedom equal to the difference in the number of free parameters. When
#' the restriction puts a parameter on the boundary of its space (`l = 0`,
#' `u = 1` or `k = 0`, as when the 2PB model is compared with the 4PB model)
#' the test is not regular and the chi-square reference distribution does
#' not hold (Self & Liang, 1987). In the simplest case, one parameter on the
#' boundary and the others interior, the null distribution is a mixture of
#' chi-squares with fewer degrees of freedom and the chi-square p-value is
#' conservative. With both limits on the boundary and the shape parameters
#' adapting to them, as in 2PB against 4PB, the size and even the direction
#' of the error are not known in general (for the Extraversion scale of men
#' in [epqr] the bootstrap p-value is larger than the chi-square one). A note
#' says that the chi-square p-value is conservative (one parameter on the
#' boundary) or only approximate (more than one). With `boot = B`
#' (B > 0) a parametric bootstrap p-value is added (column `Pr(boot)`): `B`
#' frequency tables are simulated from the restricted fit, both models are
#' refitted by maximum likelihood with their own specifications, and the
#' p-value is `(1 + #{LR* >= LR}) / (1 + B')`, with `B'` the number of
#' successful replicates. Otherwise only the information criteria are
#' reported. The Pearson and likelihood-ratio goodness-of-fit statistics of
#' a fit (see [stst_fit()]) are also approximate: their degrees of freedom
#' do not account for limits chosen by the fallback rules or fixed at a
#' boundary, and expected frequencies below about 5 make the chi-square
#' approximation poor; [simulate()] can be used for a parametric bootstrap
#' of them.
#'
#' @section Simulation:
#' `simulate()` draws `nsim` multinomial frequency tables of size `N`
#' (default: the observed `N`) from the fitted cell probabilities (negative
#' probabilities, if any, are set to zero and the rest renormalised). The
#' `seed` argument is handled as in [stats::simulate()]: the random-number
#' state is restored on exit and the seed used is stored in the `"seed"`
#' attribute.
#'
#' @param object A fitted `"stst_fit"` object.
#' @param parm Names of the parameters (`"alpha"`, `"beta"`, `"l"`, `"u"`,
#'   `"k"`); default: the free ones.
#' @param level Confidence level.
#' @param free_only For `vcov`: return only the free parameters (default).
#'   If `FALSE` all five parameters are returned, with `NA` rows for the
#'   fixed ones.
#' @param log_shapes For `confint`: log-scale intervals for `alpha`,
#'   `beta`.
#' @param nsim Number of tables or score vectors to simulate.
#' @param seed `NULL` or an integer, as in [stats::simulate()] (also used by
#'   `confint(method = "boot")`).
#' @param N Number of examinees to simulate (default: the observed `N`).
#' @param type For `simulate`: `"freq"` (default): frequency tables (a data.frame with the
#'   scores `0:n_items` as row names and one column `sim_i` per replicate);
#'   `"scores"`: vectors of total scores (`N` rows). For
#'   `confint(method = "boot")`: `"parametric"` (default) or
#'   `"nonparametric"` bootstrap, see [stst_boot()].
#' @param method For `confint`: `"wald"` (default) or `"boot"`.
#' @param boot For `confint`: optional `stst_boot` object to take the
#'   replicates from (implies `method = "boot"`).
#' @param R For `confint(method = "boot")`: number of bootstrap replicates.
#' @param ... For `anova`, further fitted objects; ignored elsewhere.
#' @param boot For `anova`: number of parametric bootstrap replicates for the
#'   likelihood-ratio tests (0, the default, for none).
#' @return `logLik` an object of class `"logLik"` with attributes `df` and
#'   `nobs`; `vcov` a matrix (or `NULL` for moment fits); `confint` a matrix
#'   with columns for the two limits; `anova` an object of classes
#'   `"anova"` and `"data.frame"` with the number of parameters, log-likelihood,
#'   AIC, BIC and the likelihood-ratio tests; `simulate` a data.frame.
#' @references
#' Self, S. G., & Liang, K.-Y. (1987). Asymptotic properties of maximum
#' likelihood estimators and likelihood ratio tests under nonstandard
#' conditions. *Journal of the American Statistical Association, 82*(398),
#' 605-610.
#' @examples
#' d <- epqr[epqr$scale == "Extraversion" & epqr$sex == "M", c("score", "freq")]
#' f2 <- stst_fit(d, n_items = 23, model = "2PB", method = "ml")
#' f4 <- stst_fit(d, n_items = 23, model = "4PB", method = "ml")
#' logLik(f4)
#' AIC(f2, f4)
#' vcov(f4)
#' confint(f4)
#' anova(f2, f4)
#' \donttest{
#' anova(f2, f4, boot = 99, seed = 1)
#' }
#' sim <- simulate(f4, nsim = 2, seed = 1)
#' colSums(sim)
#' @name stst_fit-inference
NULL

#' @rdname stst_fit-inference
#' @export
logLik.stst_fit <- function(object, ...) {
  ll <- if (identical(object$method, "ml")) object$ml$loglik
        else .ml_loglik(object$fitted$prob, object$freq)
  structure(ll, df = object$npar, nobs = object$N, class = "logLik")
}

#' @rdname stst_fit-inference
#' @export
vcov.stst_fit <- function(object, free_only = TRUE, ...) {
  if (!identical(object$method, "ml")) {
    message("vcov() is only available for method = \"ml\"; for moment ",
            "estimates use the bootstrap (stst_boot(), or confint(method = ",
            "\"boot\")) or refit with method = \"ml\".")
    return(NULL)
  }
  vc <- .ml_vcov(object)
  if (!vc$ok) {
    warning("The Hessian is not positive definite (flat likelihood or ",
            "boundary); the variance matrix is not available.",
            call. = FALSE)
  }
  V <- vc$V
  if (free_only) V <- V[vc$free, vc$free, drop = FALSE]
  V
}

#' @rdname stst_fit-inference
#' @export
confint.stst_fit <- function(object, parm, level = 0.95, log_shapes = FALSE,
                             method = c("wald", "boot"), boot = NULL, R = 200,
                             type = c("parametric", "nonparametric", "persons"),
                             seed = NULL, ...) {
  explicit <- !missing(method)
  method <- match.arg(method)
  type <- match.arg(type)
  if (!is.null(boot)) method <- "boot"
  if (method == "wald" && !identical(object$method, "ml")) {
    if (explicit) {
      stop("Wald intervals require `method = \"ml\"` fits; use ",
           "`method = \"boot\"` for moment estimates.", call. = FALSE)
    }
    message("Wald intervals are not available for moment estimates; using ",
            "the percentile bootstrap (`method = \"boot\"`).")
    method <- "boot"
  }
  p <- object$params
  if (method == "boot") {
    if (is.null(boot)) boot <- stst_boot(object, R = R, type = type,
                                         seed = seed)
    if (!inherits(boot, "stst_boot")) {
      stop("`boot` must be a `stst_boot` object.", call. = FALSE)
    }
    if (missing(parm)) {
      return(confint(boot, level = level))
    }
    if (is.numeric(parm)) parm <- names(p)[parm]
    return(confint(boot, parm = parm, level = level))
  }
  if (missing(parm)) parm <- object$ml$free
  if (is.numeric(parm)) parm <- names(p)[parm]
  if (!all(parm %in% names(p))) stop("Unknown parameter in `parm`.",
                                     call. = FALSE)
  V <- suppressWarnings(vcov(object, free_only = FALSE))
  se <- sqrt(diag(V))
  a <- (1 - level) / 2
  z <- stats::qnorm(1 - a)
  est <- p[parm]
  s <- se[parm]
  lo <- est - z * s
  hi <- est + z * s
  if (log_shapes) {
    for (j in intersect(parm, c("alpha", "beta"))) {
      lo[j] <- est[j] * exp(-z * s[j] / est[j])
      hi[j] <- est[j] * exp(z * s[j] / est[j])
    }
  }
  for (j in intersect(parm, c("l", "u"))) {
    lo[j] <- max(lo[j], 0)
    hi[j] <- min(hi[j], 1)
  }
  out <- cbind(lo, hi)
  dimnames(out) <- list(parm, paste(format(100 * c(a, 1 - a), trim = TRUE,
                                           digits = 3), "%"))
  out
}

# Which parameters are free / fixed (and at which value) in a fit: used to
# decide whether two models are nested.
.fit_structure <- function(object) {
  if (identical(object$method, "ml")) {
    sp <- object$ml$spec
    c(l = sp$l, u = sp$u, k = if (sp$k_free) NA_real_ else sp$k)
  } else {
    NULL
  }
}

# TRUE if model `a` is a restriction of model `b`: each of l, u, k is either
# free in both, fixed at the same value in both, or fixed in `a` and free in
# `b`; and at least one is restricted.
.is_nested <- function(a, b) {
  sa <- .fit_structure(a)
  sb <- .fit_structure(b)
  if (is.null(sa) || is.null(sb)) return(FALSE)
  ok <- vapply(names(sa), function(nm) {
    x <- sa[[nm]]
    y <- sb[[nm]]
    if (is.na(y)) TRUE                         # free in b: anything in a
    else !is.na(x) && abs(x - y) < 1e-12      # fixed in b: same in a
  }, logical(1))
  all(ok) && sum(is.na(sa)) < sum(is.na(sb))
}

# Parameters that the restricted model `a` fixes at a boundary of the
# parameter space of the larger model `b` (l = 0, u = 1, k = 0).
.on_boundary <- function(a, b) {
  sa <- .fit_structure(a)
  sb <- .fit_structure(b)
  if (is.null(sa) || is.null(sb)) return(character())
  out <- character()
  for (nm in intersect(names(sa), c("l", "u", "k"))) {
    if (is.na(sb[[nm]]) && !is.na(sa[[nm]])) {
      edge <- switch(nm, l = 0, u = 1, k = 0)
      if (abs(sa[[nm]] - edge) < 1e-12) out <- c(out, sprintf("%s = %g", nm, edge))
    }
  }
  out
}

# Parametric bootstrap of the likelihood-ratio statistic: tables simulated
# from the restricted fit `a`, both models refitted by ML with their own
# specifications; p = (1 + #{LR* >= LR}) / (1 + B).
.lrt_boot <- function(a, b, chi, B, seed) {
  tabs <- as.matrix(simulate(a, nsim = B, seed = seed))
  lr <- vapply(seq_len(B), function(j) {
    fa <- tryCatch(.refit_from(a, tabs[, j]), error = function(e) NULL)
    fb <- tryCatch(.refit_from(b, tabs[, j]), error = function(e) NULL)
    if (is.null(fa) || is.null(fb) || !identical(fa$ml$convergence, 0L) ||
        !identical(fb$ml$convergence, 0L)) return(NA_real_)
    max(2 * (fb$ml$loglik - fa$ml$loglik), 0)
  }, numeric(1))
  lr <- lr[!is.na(lr)]
  list(p = if (length(lr)) (1 + sum(lr >= chi - 1e-8)) / (1 + length(lr))
           else NA_real_,
       n_ok = length(lr), lr = lr)
}

#' @rdname stst_fit-inference
#' @export
anova.stst_fit <- function(object, ..., boot = 0L, seed = NULL) {
  objs <- c(list(object), list(...))
  isf <- vapply(objs, inherits, logical(1), what = "stst_fit")
  if (!all(isf)) stop("All arguments must be `stst_fit` objects.",
                      call. = FALSE)
  if (length(objs) < 2L) stop("Supply at least two fitted models.",
                              call. = FALSE)
  same <- vapply(objs[-1L], function(o) {
    o$n_items == object$n_items && isTRUE(all.equal(o$freq, object$freq))
  }, logical(1))
  if (!all(same)) stop("All models must be fitted to the same data.",
                       call. = FALSE)
  mc <- match.call(expand.dots = TRUE)
  labs <- c(deparse(mc$object), vapply(as.list(mc)[-(1:2)],
                                       function(a) deparse(a)[1L], ""))
  labs <- labs[seq_along(objs)]
  ll <- vapply(objs, function(o) as.numeric(logLik(o)), numeric(1))
  df <- vapply(objs, function(o) o$npar, numeric(1))
  n <- object$N
  tab <- data.frame(npar = df, logLik = ll, AIC = -2 * ll + 2 * df,
                    BIC = -2 * ll + log(n) * df,
                    Chisq = NA_real_, Df = NA_real_, `Pr(>Chisq)` = NA_real_,
                    check.names = FALSE, row.names = make.unique(labs))
  if (!is.numeric(boot) || length(boot) != 1L || is.na(boot) || boot < 0) {
    stop("`boot` must be a non-negative integer.", call. = FALSE)
  }
  boot <- as.integer(boot)
  if (boot > 0L) tab$`Pr(boot)` <- NA_real_
  notes <- character()
  for (i in 2:length(objs)) {
    a <- objs[[i - 1L]]
    b <- objs[[i]]
    nest <- NULL
    if (.is_nested(a, b)) nest <- list(small = i - 1L, big = i)
    else if (.is_nested(b, a)) nest <- list(small = i, big = i - 1L)
    if (is.null(nest)) {
      if (!all(vapply(objs[c(i - 1L, i)], function(o) identical(o$method, "ml"),
                      logical(1)))) {
        notes <- c(notes, sprintf("Models %d and %d: no test (moment estimates are not maximum likelihood).", i - 1L, i))
      } else {
        notes <- c(notes, sprintf("Models %d and %d are not nested: compare AIC/BIC.", i - 1L, i))
      }
      next
    }
    chi <- 2 * (ll[nest$big] - ll[nest$small])
    ddf <- df[nest$big] - df[nest$small]
    if (chi < 0) {
      notes <- c(notes, sprintf("Models %d and %d: the larger model has the smaller likelihood (optimiser did not reach the maximum); LR statistic set to 0.", i - 1L, i))
      chi <- 0
    }
    tab$Chisq[i] <- chi
    tab$Df[i] <- ddf
    tab$`Pr(>Chisq)`[i] <- stats::pchisq(chi, ddf, lower.tail = FALSE)
    onb <- .on_boundary(objs[[nest$small]], objs[[nest$big]])
    if (length(onb)) {
      notes <- c(notes, sprintf(paste0(
        "Models %d and %d: the restriction puts %s on the boundary of the ",
        "parameter space; the chi-square p-value is %s%s."),
        i - 1L, i, paste(onb, collapse = ", "),
        if (length(onb) == 1L) "conservative" else "only approximate",
        if (boot > 0L) "; see the parametric bootstrap p-value"
        else " (use `boot` for a parametric bootstrap p-value)"))
    }
    if (boot > 0L) {
      bt <- .lrt_boot(objs[[nest$small]], objs[[nest$big]], chi, boot, seed)
      tab$`Pr(boot)`[i] <- bt$p
      notes <- c(notes, sprintf(
        "Models %d and %d: parametric bootstrap from the restricted model, %d of %d replicates successful.",
        i - 1L, i, bt$n_ok, boot))
    }
  }
  heading <- c("Analysis of deviance / information criteria for strong true score models\n",
               paste0("Fitted to N = ", format(n), " examinees, ",
                      object$n_items, " items. LR tests compare each model with the previous one when they are nested (ML fits).\n"),
               if (length(notes)) paste0(notes, "\n"))
  structure(tab, heading = heading, class = c("anova", "data.frame"))
}

#' @rdname stst_fit-inference
#' @export
simulate.stst_fit <- function(object, nsim = 1, seed = NULL, N = NULL,
                              type = c("freq", "scores"), ...) {
  type <- match.arg(type)
  if (!exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
    stats::runif(1)
  }
  if (is.null(seed)) {
    RNGstate <- get(".Random.seed", envir = .GlobalEnv)
  } else {
    R.seed <- get(".Random.seed", envir = .GlobalEnv)
    set.seed(seed)
    RNGstate <- structure(seed, kind = as.list(RNGkind()))
    on.exit(assign(".Random.seed", R.seed, envir = .GlobalEnv))
  }
  if (is.null(N)) N <- object$N
  N <- as.integer(round(N))
  if (length(N) != 1L || is.na(N) || N < 1L) stop("`N` must be a positive integer.",
                                                   call. = FALSE)
  nsim <- as.integer(nsim)
  prob <- pmax(object$fitted$prob, 0)
  prob <- prob / sum(prob)
  sc <- 0:object$n_items
  if (type == "freq") {
    out <- as.data.frame(vapply(seq_len(nsim), function(i) {
      as.vector(stats::rmultinom(1L, N, prob))
    }, numeric(object$n_items + 1L)))
    names(out) <- paste0("sim_", seq_len(nsim))
    rownames(out) <- sc
  } else {
    out <- as.data.frame(vapply(seq_len(nsim), function(i) {
      sample(sc, N, replace = TRUE, prob = prob)
    }, numeric(N)))
    names(out) <- paste0("sim_", seq_len(nsim))
  }
  attr(out, "seed") <- RNGstate
  out
}
