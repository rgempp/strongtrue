#' Bootstrap for strong true score fits
#'
#' Refits the model to resampled score frequencies and summarises the
#' sampling distribution of the parameters or of any function of the fit
#' (reliability, CSEM, posterior summaries, ...). It also provides the
#' uncertainty of method-of-moments fits, for which there is no analytic
#' variance matrix.
#'
#' @section Resampling:
#' `type = "parametric"` draws `R` multinomial frequency tables of size `N`
#' from the fitted cell probabilities (with [simulate.stst_fit()]; negative
#' probabilities are set to zero). `type = "nonparametric"` draws them from
#' the observed relative frequencies (resampling examinees with replacement).
#' Each table is analysed with the same specification as the original fit: the
#' model, estimation method, fixed limits, `control` and Lord's `k`. If `k`
#' was computed from a reliability, the same reliability value is used
#' (the value supplied or, for item matrices, the KR-20 of the original data,
#' which is not resampled) and `k` is recomputed from the resampled moments;
#' a user-supplied `k` is kept and an estimated `k` is re-estimated. The
#' nonparametric bootstrap therefore resamples the score distribution only.
#'
#' `type = "persons"` is available when the model was fitted to an item
#' matrix: it resamples examinees (rows of the matrix) with replacement and
#' refits the model to each resampled matrix, recomputing KR-20 and Lord's
#' `k` from it (unless a reliability was supplied to [stst_fit()], which is
#' then kept). It therefore also reflects the sampling variability of the
#' reliability coefficient, which the other two types hold fixed.
#'
#' Refits that fail (an error, no admissible solution, or non-convergence
#' of the ML optimiser) are dropped and counted in `n_failed`; with `R` small
#' and small samples the bootstrap distribution then rests on the successful
#' refits only, which can bias it. Warnings of the refits are suppressed.
#'
#' @param fit A fitted `"stst_fit"` object.
#' @param R Number of bootstrap replicates.
#' @param type `"parametric"` (default), `"nonparametric"` or `"persons"`
#'   (item matrices only).
#' @param statistic A function of a `"stst_fit"` object that returns a numeric
#'   vector of fixed length (default [coef()], the parameters). For example
#'   `function(f) c(rel = reliability(f)$raw$reliability_model)`.
#' @param seed `NULL` or an integer; the random-number state is restored on
#'   exit, as in [stats::simulate()].
#' @param object An object of class `"stst_boot"` (for `confint` and `vcov`).
#' @param x An object of class `"stst_boot"`.
#' @param parm Names or indices of the statistics; default those that vary
#'   across replicates.
#' @param level Confidence level.
#' @param digits Digits to print.
#' @param ... Ignored.
#' @return `stst_boot` returns an object of class `"stst_boot"`, a list with
#'   `t0` (the statistic on the original fit), `replicates` (matrix with one
#'   row per successful replicate), `se` (standard deviation of the
#'   replicates), `bias` (mean of the replicates minus `t0`), `R`, `n_ok`,
#'   `n_failed`, `type` and `seed`. `confint` gives equal-tailed percentile
#'   intervals of the replicates and `vcov` their covariance matrix.
#' @examples
#' d <- epqr[epqr$scale == "Extraversion" & epqr$sex == "M", c("score", "freq")]
#' fit <- stst_fit(d, n_items = 23, reliability = 0.72)
#' b <- stst_boot(fit, R = 20, seed = 1)
#' b
#' confint(b)
#' \donttest{
#' b2 <- stst_boot(fit, R = 200, type = "nonparametric", seed = 2,
#'                 statistic = function(f) reliability(f)$raw$reliability_model)
#' confint(b2)
#' confint(fit, method = "boot", R = 100, seed = 3)
#' }
#' @export
stst_boot <- function(fit, R = 200,
                      type = c("parametric", "nonparametric", "persons"),
                      statistic = function(fit) coef(fit), seed = NULL) {
  .check_fit(fit)
  type <- match.arg(type)
  if (!is.numeric(R) || length(R) != 1L || R < 1) {
    stop("`R` must be a positive integer.", call. = FALSE)
  }
  R <- as.integer(R)
  if (!is.function(statistic)) stop("`statistic` must be a function.",
                                    call. = FALSE)
  if (is.null(fit$refit)) {
    stop("The fit has no stored specification; refit it with this version ",
         "of the package.", call. = FALSE)
  }
  t0 <- statistic(fit)
  if (!is.numeric(t0)) stop("`statistic` must return a numeric vector.",
                            call. = FALSE)
  n <- fit$n_items
  N <- as.integer(round(fit$N))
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
  if (type == "persons") {
    if (is.null(fit$items)) {
      stop("`type = \"persons\"` needs a fit to an item matrix.", call. = FALSE)
    }
    items <- fit$items
    rows <- lapply(seq_len(R), function(j) sample.int(nrow(items), replace = TRUE))
    tabs <- NULL
  } else if (type == "parametric") {
    tabs <- as.matrix(simulate(fit, nsim = R, N = N))
  } else {
    pr <- fit$freq / sum(fit$freq)
    tabs <- stats::rmultinom(R, N, pr)
  }
  one <- function(j) {
    f <- tryCatch(
      if (type == "persons") .refit_items(fit, items[rows[[j]], , drop = FALSE])
      else .refit_from(fit, tabs[, j]),
      error = function(e) NULL)
    if (is.null(f)) return(NULL)
    if (identical(f$method, "ml") && !identical(f$ml$convergence, 0L)) {
      return(NULL)
    }
    v <- tryCatch(suppressWarnings(statistic(f)), error = function(e) NULL)
    if (is.null(v) || !is.numeric(v) || length(v) != length(t0) ||
        anyNA(v)) {
      return(NULL)
    }
    v
  }
  res <- lapply(seq_len(R), one)
  ok <- !vapply(res, is.null, logical(1))
  rep <- if (any(ok)) do.call(rbind, res[ok])
         else matrix(NA_real_, 0L, length(t0))
  colnames(rep) <- names(t0)
  structure(list(t0 = t0, replicates = rep,
                 se = if (nrow(rep) > 1L) apply(rep, 2L, stats::sd)
                      else rep(NA_real_, length(t0)),
                 bias = if (nrow(rep)) colMeans(rep) - t0
                        else rep(NA_real_, length(t0)),
                 R = R, n_ok = sum(ok), n_failed = sum(!ok), type = type,
                 seed = RNGstate),
            class = "stst_boot")
}

# Refit the specification of `fit` to a frequency vector over 0:n.
.refit_from <- function(fit, freq) {
  r <- fit$refit
  d <- data.frame(score = 0:fit$n_items, freq = as.numeric(freq))
  args <- list(x = d, n_items = fit$n_items, model = r$model,
               method = r$method, k = r$k, reliability = r$reliability,
               bounds = r$bounds, control = r$control)
  if (r$model != "4PCB") {
    args$k <- "lord"
    args$reliability <- NULL
  }
  suppressWarnings(do.call(stst_fit, args))
}

# Refit the specification of `fit` to a resampled item matrix: KR-20 (and
# Lord's k) recomputed unless a reliability was supplied by the user.
.refit_items <- function(fit, items) {
  r <- fit$refit
  args <- list(x = items, model = r$model, method = r$method, k = r$k,
               reliability = r$reliability_input, bounds = r$bounds,
               control = r$control)
  if (r$model != "4PCB") {
    args$k <- "lord"
    args$reliability <- NULL
  }
  suppressWarnings(do.call(stst_fit, args))
}

#' @rdname stst_boot
#' @export
print.stst_boot <- function(x, digits = max(3L, getOption("digits") - 3L), ...) {
  cat(sprintf("Bootstrap (%s): %d replicates requested, %d successful, %d failed\n",
              x$type, x$R, x$n_ok, x$n_failed))
  tab <- cbind(estimate = x$t0, bias = x$bias, std.error = x$se)
  print(signif(tab, digits))
  invisible(x)
}

#' @rdname stst_boot
#' @export
confint.stst_boot <- function(object, parm, level = 0.95, ...) {
  rep <- object$replicates
  if (nrow(rep) < 2L) stop("Too few successful bootstrap replicates.",
                           call. = FALSE)
  nm <- colnames(rep)
  if (is.null(nm)) nm <- paste0("V", seq_len(ncol(rep)))
  if (missing(parm)) {
    parm <- which(apply(rep, 2L, stats::sd) > 0)
  }
  if (is.character(parm)) parm <- match(parm, nm)
  if (anyNA(parm)) stop("Unknown statistic in `parm`.", call. = FALSE)
  a <- (1 - level) / 2
  out <- t(apply(rep[, parm, drop = FALSE], 2L, stats::quantile,
                 probs = c(a, 1 - a), names = FALSE, type = 7))
  if (length(parm) == 1L) out <- matrix(out, 1L)
  dimnames(out) <- list(nm[parm], paste(format(100 * c(a, 1 - a), trim = TRUE,
                                               digits = 3), "%"))
  out
}

#' @rdname stst_boot
#' @export
vcov.stst_boot <- function(object, ...) {
  if (nrow(object$replicates) < 2L) {
    stop("Too few successful bootstrap replicates.", call. = FALSE)
  }
  stats::cov(object$replicates)
}

#' @rdname stst_boot
#' @param col,line_col Colours of the histogram bars and of the lines that
#'   mark the estimate (solid) and the percentile interval (dashed).
#' @param breaks Passed to [graphics::hist()].
#' @details `plot()` draws one histogram of the replicates per statistic
#'   (those that vary, unless `parm` is given), with the estimate on the
#'   original fit and the equal-tailed percentile interval of `level`.
#' @export
plot.stst_boot <- function(x, parm, level = 0.95, col = "#56B4E9",
                           line_col = "#D55E00", breaks = "Sturges", ...) {
  rep <- x$replicates
  ci <- if (missing(parm)) confint(x, level = level)
        else confint(x, parm = parm, level = level)
  nm <- rownames(ci)
  np <- length(nm)
  if (np > 1L) {
    nc <- min(np, 3L)
    op <- graphics::par(mfrow = c(ceiling(np / nc), nc),
                        mar = c(4.1, 4.1, 2.1, 1.1))
    on.exit(graphics::par(op))
  }
  cols <- colnames(rep)
  if (is.null(cols)) cols <- paste0("V", seq_len(ncol(rep)))
  for (j in seq_len(np)) {
    i <- match(nm[j], cols)
    graphics::hist(rep[, i], breaks = breaks, col = col, border = "white",
                   main = nm[j], xlab = "", las = 1, ...)
    graphics::abline(v = x$t0[i], col = line_col, lwd = 2)
    graphics::abline(v = ci[j, ], col = line_col, lty = 2)
  }
  invisible(x)
}
