#' Methods for `stst_fit` objects
#'
#' @param x,object An object of class `"stst_fit"` (or `"summary.stst_fit"`
#'   for the print method of the summary).
#' @param digits Number of significant digits to print.
#' @param type For `residuals`: `"pearson"` (default; `(O - E) / sqrt(E)`,
#'   `NA` where the fitted frequency is not positive), `"response"`
#'   (`O - E`) or `"deviance"` (signed square root of the cell contribution
#'   to the likelihood-ratio statistic).
#' @param which For `plot`: `1` for observed against fitted frequencies,
#'   `2` for the true-score density; the default shows both side by side.
#' @param col For `plot`: colours of the observed frequencies, the fitted
#'   frequencies and the true-score density, in that order (Okabe-Ito colours
#'   by default).
#' @param main Optional title for `plot`; a vector of length 2 titles the
#'   two panels when both are shown.
#' @param ... Further arguments: ignored by `print`, `summary`, `coef`,
#'   `fitted`, `residuals` and `nobs`; passed to [graphics::plot()] for the
#'   first panel of `plot`.
#' @return `print` returns `x` invisibly. `summary` returns an object of class
#'   `"summary.stst_fit"` (a list with `coefficients`, `moments`, `gof`,
#'   `reliability` and `fit_rule`). `coef` returns the named parameter vector
#'   `alpha`, `beta`, `l`, `u`, `k`. `fitted` returns the expected
#'   frequencies over `0:n_items`, `residuals` the residuals, `nobs` the
#'   number of examinees `N`, and `plot` returns `NULL` invisibly.
#' @examples
#' fit <- stst_fit(table(rbinom(300, 20, rbeta(300, 4, 3))), n_items = 20,
#'                 model = "2PB")
#' summary(fit)
#' round(head(fitted(fit)), 2)
#' round(head(residuals(fit)), 2)
#' nobs(fit)
#' plot(fit)
#' @name stst_fit-methods
NULL

#' @rdname stst_fit-methods
#' @export
print.stst_fit <- function(x, digits = max(3L, getOption("digits") - 3L), ...) {
  ml <- identical(x$method, "ml")
  cat("Strong true score model: ", x$model,
      if (ml) " (maximum likelihood)\n" else " (method of moments)\n", sep = "")
  cat("Call: ", paste(deparse(x$call), collapse = " "), "\n", sep = "")
  if (ml) {
    cat(sprintf("N = %s, items = %d, free parameters = %d\n",
                format(x$N), x$n_items, x$npar))
    cat(sprintf("logLik = %s, AIC = %s, BIC = %s; %s (%s, %s iterations)\n",
                format(x$ml$loglik, digits = digits),
                format(-2 * x$ml$loglik + 2 * x$npar, digits = digits),
                format(-2 * x$ml$loglik + log(x$N) * x$npar, digits = digits),
                if (x$ml$convergence == 0L) "converged" else "NOT converged",
                x$ml$optimizer, x$ml$iterations))
  } else {
    cat(sprintf("N = %s, items = %d, moments fitted = %d (%s)\n",
                format(x$N), x$n_items, x$fit_rule$moments_fit,
                x$fit_rule$rule))
  }
  cat("\nParameters:\n")
  print(signif(x$params, digits))
  cat(sprintf("\nImplied reliability: %s\n",
              format(x$reliability$implied, digits = digits)))
  g <- x$gof
  cat(sprintf("Chi-square: Pearson = %s (df = %d), LR = %s (df = %d)\n",
              format(g$pearson["chisq"], digits = digits), g$pearson["df"],
              format(g$lr["chisq"], digits = digits), g$lr["df"]))
  if (length(x$warnings)) {
    cat("\nNotes:\n")
    cat(paste0("  - ", x$warnings), sep = "\n")
  }
  invisible(x)
}

#' @rdname stst_fit-methods
#' @export
summary.stst_fit <- function(object, ...) {
  p <- object$params
  coefs <- data.frame(estimate = unname(p), row.names = names(p))
  ml <- identical(object$method, "ml")
  ic <- NULL
  if (ml) {
    V <- suppressWarnings(vcov(object, free_only = FALSE))
    se <- sqrt(diag(V))
    se[!(names(p) %in% object$ml$free)] <- NA_real_
    coefs$std.error <- unname(se)
    coefs$z <- coefs$estimate / coefs$std.error
    coefs$`Pr(>|z|)` <- 2 * stats::pnorm(-abs(coefs$z))
    coefs$fixed <- !(names(p) %in% object$ml$free)
    ll <- object$ml$loglik
    ic <- c(logLik = ll, df = object$npar, AIC = -2 * ll + 2 * object$npar,
            BIC = -2 * ll + log(object$N) * object$npar)
  }
  structure(list(call = object$call, model = object$model, method = object$method,
                 ml = if (ml) object$ml[c("optimizer", "convergence",
                                          "iterations", "boundary")],
                 ic = ic,
                 n_items = object$n_items, N = object$N,
                 coefficients = coefs, moments = object$moments,
                 fit_rule = object$fit_rule, reliability = object$reliability,
                 gof = object$gof, warnings = object$warnings),
            class = "summary.stst_fit")
}

#' @rdname stst_fit-methods
#' @export
print.summary.stst_fit <- function(x, digits = max(3L, getOption("digits") - 3L),
                                   ...) {
  cat("Strong true score model: ", x$model, "\n", sep = "")
  cat("Call: ", paste(deparse(x$call), collapse = " "), "\n", sep = "")
  cat(sprintf("N = %s, items = %d\n", format(x$N), x$n_items))
  if (identical(x$method, "ml")) {
    cat(sprintf("Maximum likelihood (%s): %s after %s iterations\n",
                x$ml$optimizer,
                if (x$ml$convergence == 0L) "converged" else "NOT converged",
                x$ml$iterations))
    cat(sprintf("logLik = %s (df = %d), AIC = %s, BIC = %s\n",
                format(x$ic[["logLik"]], digits = digits), x$ic[["df"]],
                format(x$ic[["AIC"]], digits = digits),
                format(x$ic[["BIC"]], digits = digits)))
    if (length(x$ml$boundary)) {
      cat("Boundary solution for:", paste(x$ml$boundary, collapse = ", "), "\n")
    }
  } else {
    cat(sprintf("Rule: %s (%d moments fitted)\n", x$fit_rule$rule,
                x$fit_rule$moments_fit))
  }
  cat("\nParameters:\n")
  cf <- x$coefficients
  if (!is.null(cf$fixed)) {
    cat("(std.error is NA for parameters held fixed or if the Hessian is not positive definite)\n")
    cf$fixed <- NULL
  }
  print(signif(cf, digits), na.print = "NA")
  cat("\nMoments (true mean and sd on the raw-score scale):\n")
  print(signif(x$moments, digits))
  r <- x$reliability
  cat("\nReliability:\n")
  rr <- c(input = if (is.null(r$input)) NA else r$input,
          KR20 = r$kr20, KR21 = r$kr21, `model-implied` = r$implied)
  print(signif(rr[!is.na(rr)], digits))
  cat(sprintf("(Lord's k: %s)\n", r$k_source))
  g <- x$gof
  cat("\nGoodness of fit:\n")
  print(signif(rbind(Pearson = g$pearson, LR = g$lr), digits))
  if (length(x$warnings)) {
    cat("\nNotes:\n")
    cat(paste0("  - ", x$warnings), sep = "\n")
  }
  invisible(x)
}

#' @rdname stst_fit-methods
#' @export
coef.stst_fit <- function(object, ...) object$params

#' @rdname stst_fit-methods
#' @export
fitted.stst_fit <- function(object, ...) {
  out <- object$fitted$freq
  names(out) <- 0:object$n_items
  out
}

#' @rdname stst_fit-methods
#' @export
residuals.stst_fit <- function(object, type = c("pearson", "response",
                                                "deviance"), ...) {
  type <- match.arg(type)
  o <- object$freq
  e <- fitted(object)
  out <- switch(type,
    response = o - e,
    pearson = ifelse(e > 0, (o - e) / sqrt(pmax(e, 0)), NA_real_),
    deviance = {
      dev <- ifelse(e > 0 & o > 0, 2 * (o * log(o / e) - (o - e)),
                    ifelse(e > 0, 2 * e, NA_real_))
      sign(o - e) * sqrt(pmax(dev, 0))
    })
  names(out) <- 0:object$n_items
  out
}

#' @rdname stst_fit-methods
#' @export
nobs.stst_fit <- function(object, ...) object$N

#' @rdname stst_fit-methods
#' @export
plot.stst_fit <- function(x, which = 1:2, main = NULL,
                          col = c("grey70", "#D55E00", "#0072B2"), ...) {
  col <- rep_len(col, 3L)
  which <- intersect(which, 1:2)
  if (!length(which)) stop("`which` must be 1 and/or 2.", call. = FALSE)
  if (length(which) == 2L) {
    op <- graphics::par(mfrow = c(1, 2))
    on.exit(graphics::par(op), add = TRUE)
  }
  ttl <- if (is.null(main)) c("Observed and fitted scores", "True-score density")
         else rep_len(main, 2L)
  sc <- 0:x$n_items
  if (1 %in% which) {
    e <- fitted(x)
    graphics::plot(sc, x$freq, type = "h", lwd = 3, col = col[1L],
                   xlab = "Number-correct score", ylab = "Frequency",
                   ylim = c(0, max(x$freq, e) * 1.05),
                   main = ttl[1L], ...)
    graphics::lines(sc, e, col = col[2L], lwd = 2)
    graphics::points(sc, e, col = col[2L], pch = 19, cex = 0.6)
    graphics::legend("topright", c("Observed", "Fitted"), col = col[1:2],
                     lty = 1, lwd = c(3, 2), bty = "n")
  }
  if (2 %in% which) {
    p <- x$params
    tau <- seq(p[["l"]], p[["u"]], length.out = 400L)
    # avoid infinite density at a limit when a shape parameter is below one
    eps <- (p[["u"]] - p[["l"]]) * 1e-4
    tau[1L] <- tau[1L] + eps
    tau[length(tau)] <- tau[length(tau)] - eps
    dens <- dbeta4(tau, p[["alpha"]], p[["beta"]], p[["l"]], p[["u"]])
    graphics::plot(tau, dens, type = "l", lwd = 2, xlim = c(0, 1), col = col[3L],
                   xlab = "Proportion-correct true score", ylab = "Density",
                   main = ttl[2L])
    graphics::abline(v = c(p[["l"]], p[["u"]]), lty = 3, col = "grey50")
  }
  invisible(NULL)
}
