#' Predicted distribution for a test of a different length
#'
#' Observed-score distribution and reliability of a test with `n_new` items
#' whose items are drawn like those of the fitted test, under the fitted
#' strong true score model.
#'
#' @section Assumptions:
#' The distribution of the proportion-correct true score `tau`
#' (`alpha`, `beta`, `l`, `u`) is the same for the new test. Lord's `k`
#' enters the error variance as `Var(X | tau) = n tau (1 - tau) - 2 k tau
#' (1 - tau)`, i.e. `n` times the variance of the item success probabilities
#' given `tau` equals `2 k tau (1 - tau)`; Lord's formula gives `k` as
#' proportional to `n` times the variance of the item difficulties. For items
#' with the same difficulty variance, `k / n` is therefore constant, and the
#' default is `k_new = k * n_new / n`. With this choice the model reliability
#' of the new test is exactly the Spearman-Brown prophecy of the model
#' reliability of the original test, for any `k`: the error variance is
#' multiplied by `n_new / n` and the true-score variance by
#' `(n_new / n)^2`. Keeping `k` unchanged is not appropriate for
#' parallel lengthening (it would make the items more homogeneous); use
#' `k_new` to override the default, e.g. `k_new = 0` for a binomial error
#' model, or `k_new = k` to see the sensitivity to this assumption.
#'
#' @param fit A fitted `"stst_fit"` object.
#' @param n_new Number of items of the new test (integer, at least 3 if
#'   `k_new > 0`).
#' @param k_new Lord's `k` of the new test; default `k * n_new / n`.
#' @return An object of class `"stst_lengthen"`: a list with `n_new`, `k_new`,
#'   `params` (the beta parameters, which do not change), `prob` (named
#'   probabilities of the new scores `0:n_new`), `mean`, `sd` (of the model
#'   distribution), `reliability` (model implied, `n_new^2 Var(tau)` over the
#'   variance of the new scores), `sem`, `reliability_original`,
#'   `reliability_sb` (Spearman-Brown prediction from the original model
#'   reliability) and `n`, `k` (original).
#' @references
#' Lord, F. M. (1965). A strong true-score theory, with applications.
#' *Psychometrika, 30*, 239-270.
#'
#' Lord, F. M., & Novick, M. R. (1968). *Statistical theories of mental test
#' scores*. Addison-Wesley.
#' @examples
#' d <- epqr[epqr$scale == "Extraversion" & epqr$sex == "M", c("score", "freq")]
#' fit <- stst_fit(d, n_items = 23, reliability = 0.72)
#' L <- lengthen(fit, n_new = 46)
#' L
#' lengthen(fit, n_new = 46, k_new = fit$params[["k"]])$reliability
#' @export
lengthen <- function(fit, n_new, k_new = NULL) {
  .check_fit(fit)
  n <- fit$n_items
  p <- fit$params
  if (!is.numeric(n_new) || length(n_new) != 1L || n_new != round(n_new) ||
      n_new < 2) {
    stop("`n_new` must be a single integer of at least 2.", call. = FALSE)
  }
  if (is.null(k_new)) k_new <- p[["k"]] * n_new / n
  if (!is.numeric(k_new) || length(k_new) != 1L || !is.finite(k_new) ||
      k_new < 0) {
    stop("`k_new` must be a single non-negative number.", call. = FALSE)
  }
  if (k_new > 0 && n_new < 3) stop("Lord's k needs at least 3 items.",
                                   call. = FALSE)
  pr <- dbetacbinom(n_new, p[["alpha"]], p[["beta"]], p[["l"]], p[["u"]],
                    k_new)
  tm <- .tau_moments(p)
  err <- (n_new - 2 * k_new) * (tm$mean - (tm$var + tm$mean^2))
  vt <- n_new^2 * tm$var
  rel0 <- reliability(fit)$raw$reliability_model
  m <- n_new / n
  mom <- .prob_moments(unname(pr))
  structure(list(n_new = n_new, k_new = k_new, params = p, prob = pr,
                 mean = mom$mean, sd = mom$sd,
                 reliability = vt / (vt + err), sem = sqrt(max(err, 0)),
                 reliability_original = rel0,
                 reliability_sb = m * rel0 / (1 + (m - 1) * rel0),
                 n = n, k = p[["k"]]),
            class = "stst_lengthen")
}

#' @export
print.stst_lengthen <- function(x, digits = max(3L, getOption("digits") - 3L),
                                ...) {
  cat(sprintf("Predicted test of %d items (original: %d), Lord's k = %s\n",
              x$n_new, x$n, format(x$k_new, digits = digits)))
  cat(sprintf("Observed scores: mean = %s, sd = %s\n",
              format(x$mean, digits = digits), format(x$sd, digits = digits)))
  cat(sprintf("Reliability = %s (original %s; Spearman-Brown %s), SEM = %s\n",
              format(x$reliability, digits = digits),
              format(x$reliability_original, digits = digits),
              format(x$reliability_sb, digits = digits),
              format(x$sem, digits = digits)))
  invisible(x)
}
