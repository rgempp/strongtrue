#' Fit a strong true score model
#'
#' Fits the two-parameter beta binomial (`"2PB"`), the four-parameter beta
#' binomial (`"4PB"`) or the four-parameter beta compound binomial
#' (`"4PCB"`) model to number-correct scores by the method of moments
#' (Hanson, 1991) or by maximum likelihood.
#'
#' @section Model:
#' The proportion-correct true score `tau` follows a beta distribution on
#' `[l, u]` with shape parameters `alpha` and `beta` (`l = 0`, `u = 1` for
#' `"2PB"`). Given `tau`, the number-correct score is binomial (`"2PB"`,
#' `"4PB"`) or follows Lord's (1965) two-term approximation to the compound
#' binomial with parameter `k` (`"4PCB"`; see [dcbinom2()]).
#'
#' @section Method of moments:
#' Lord's `k` is obtained from the reliability with [lord_k()] (negative
#' values are set to zero). The first four moments of `tau` follow from the
#' factorial moments of the observed scores through Lord's recursion
#' (Keats & Lord, 1962, when `k = 0`; Lord, 1965; Hanson, 1991). Then:
#' \itemize{
#'   \item `"4PCB"`/`"4PB"` with free limits: the four-parameter beta is fitted
#'     to the true-score mean, variance, skewness and kurtosis (four
#'     moments). If that solution does not exist or is inadmissible
#'     (`alpha <= 0`, `beta <= 0`, `l < 0` or `u > 1`), the first three
#'     moments are fitted and the lower limit is chosen so that the fitted
#'     true-score kurtosis is as close as possible to the one implied by the
#'     data: the boundary solutions `l = 0` and `u = 1` are compared first
#'     and a grid search over `l > 0` can replace them only if it gives a
#'     strictly smaller squared kurtosis difference (Hanson, 1991). If no
#'     admissible three-moment solution exists, two moments are fitted with
#'     `l = 0`, `u = 1`.
#'   \item `bounds`: if one limit is fixed, three moments are fitted
#'     with that limit; if both are fixed (or `model = "2PB"`), two moments.
#' }
#' The rule actually used is stored in the `fit_rule` component, and
#' reasons for fallbacks are reported as warnings.
#'
#' @section Maximum likelihood:
#' With `method = "ml"` the observed frequencies are multinomial with cell
#' probabilities `P(X = x)`, `x = 0, ..., n`, given by the model's marginal
#' distribution, computed exactly with [dbetacbinom()]. The log-likelihood
#' `sum(freq * log(prob))` is maximised over the unconstrained parameters
#' `log(alpha)`, `log(beta)` and, for the limits, `l = plogis(a)`,
#' `u = l + (1 - l) * plogis(b)` (so that `0 <= l < u <= 1`), with `stats::optim()`
#' (L-BFGS-B, with box constraints on the unconstrained parameters) and
#' `stats::nlminb()` as fallback. The start is the moment solution
#' (the defaults of an ordinary beta fit if the moment solution is not
#' available). Fixed `bounds` are respected (and the corresponding parameters
#' are not estimated); `"2PB"` fixes `l = 0`, `u = 1`.
#'
#' *Lord's k.* By default (`k = "lord"`) `k` is fixed at Lord's value computed
#' from the reliability exactly as for the method of moments, so ML is
#' conditional on that `k` and its sampling variability is ignored in
#' [vcov.stst_fit()]. With `k = "estimate"` (4PCB only) `k` is estimated by
#' ML in `[0, k_max]` (`k_max = 5` or twice the starting value if larger; see
#' `control`), started at Lord's `k` when a reliability is available (else
#' 0.5). Because `k` and the shape of the true-score distribution act on the
#' same features of the data (the variance of the observed scores beyond the
#' binomial), `k` is weakly identified: expect large standard errors, a
#' singular Hessian, or estimates at `0` or `k_max`. The two-term
#' approximation can give negative probabilities; they are floored at `1e-12`
#' in the likelihood and reported with a warning.
#'
#' *Boundaries.* If a free limit ends within `boundary_tol` (default `1e-3`)
#' of `0` (for `l`), of `1` (for `u`), or `k` of `0`, the model is refitted
#' with that value fixed; the final fit does not count it as an estimated
#' parameter and the `boundary` component of `ml` and the notes say so.
#'
#' Standard errors, intervals, the log-likelihood, model comparison and
#' simulation are described in [stst_fit-inference]. The `ml` component
#' of the result holds the optimiser (`optimizer`), `convergence` code (0 is
#' success), `iterations`, `loglik`, the Hessian and the free parameters.
#'
#' @section Conventions:
#' Sample moments use the divisor `N`; kurtosis is not excess kurtosis (a
#' normal distribution has kurtosis 3). The fitted observed-score
#' distribution is `N` times the model probabilities; with `k > 0` the
#' two-term approximation can produce negative fitted probabilities, which
#' are kept (as in the reference programs) and reported in a warning. In the
#' chi-square statistics cells with non-positive fitted frequency are
#' skipped (likelihood-ratio statistic) or pooled into one cell (Pearson
#' statistic); the degrees of freedom are the number of cells used minus 1
#' minus the number of moments fitted. The cells are not collapsed
#' otherwise, so fitted frequencies below 5 are not pooled.
#'
#' @param x Item response matrix or data.frame (0/1, persons in rows), vector
#'   of total scores, or frequency table of total scores (a data.frame with
#'   columns `score` and `freq`, or a one-dimensional `table`).
#' @param n_items Number of items; required unless `x` is an item matrix.
#' @param model One of `"4PCB"` (default), `"4PB"`, `"2PB"`.
#' @param method `"moments"` (Hanson, 1991) or `"ml"` (maximum likelihood).
#' @param k Lord's k for `model = "4PCB"`: `"lord"` to compute it from
#'   `reliability` with [lord_k()], or a number (`0` gives the 4PB model).
#'   `"estimate"` (only with `method = "ml"`) estimates `k` by maximum
#'   likelihood. Ignored (set to 0) for `"4PB"` and `"2PB"`.
#' @param reliability Reliability used to compute Lord's k. If `x` is an item
#'   matrix, KR-20 is used by default. Must be supplied for total scores and
#'   frequency tables when `k = "lord"` in the `"4PCB"` model.
#' @param bounds Optional fixed limits `c(l, u)` of the true-score
#'   distribution; `NA` means free. Not used with `"2PB"`.
#' @param control For `method = "ml"`, a list with `boundary_tol` (default
#'   `1e-3`), `k_max` (default 5, upper limit for estimated `k`) and `maxit`
#'   (default 500, optimiser iterations).
#' @param ... Reserved.
#' @return An object of class `"stst_fit"`: a list with components `call`,
#'   `model`, `method`, `n_items`, `N`, `freq` (observed frequencies over
#'   `0:n_items`), `params` (named vector `alpha`, `beta`, `l`, `u`, `k`),
#'   `moments` (matrix with rows mean, sd, skew, kurt and columns `raw`,
#'   `fitted`, `true`; the `true` mean and sd are on the raw-score scale,
#'   skewness and kurtosis are those of the proportion-correct true score),
#'   `fit_rule` (list with `moments_fit`, `rule`, `notes`), `fitted`
#'   (probabilities `prob` and expected frequencies `freq`), `reliability`
#'   (input value, KR-20/KR-21 if available, and the model-implied value
#'   `implied`, the ratio of the true-score variance to the observed
#'   variance), `gof` (list with Pearson and likelihood-ratio chi-square
#'   statistics, degrees of freedom and p-values), `npar` (number of free
#'   parameters), `warnings` and, for `method = "ml"`, `ml`. For maximum
#'   likelihood fits `moments_fit` in `fit_rule` is `NA` and the
#'   chi-square degrees of freedom subtract the number of free parameters;
#'   the `true` moments are those of the fitted beta distribution, and the
#'   implied reliability is the true-score variance over the variance of the
#'   fitted observed distribution.
#' @references
#' Hanson, B. A. (1991). *Method of moments estimates for the four-parameter
#' beta compound binomial model and the calculation of classification
#' consistency indexes* (ACT Research Report 91-5). American College Testing.
#'
#' Keats, J. A., & Lord, F. M. (1962). A theoretical distribution for mental
#' test scores. *Psychometrika, 27*(1), 59-72.
#'
#' Lord, F. M. (1965). A strong true-score theory, with applications.
#' *Psychometrika, 30*, 239-270.
#'
#' Lord, F. M., & Novick, M. R. (1968). *Statistical theories of mental test
#' scores*. Addison-Wesley.
#' @examples
#' set.seed(1)
#' tau <- rbeta4(500, 4, 3, 0.1, 0.95)
#' x <- rbinom(500, 30, tau)
#' fit <- stst_fit(x, n_items = 30, model = "4PB")
#' fit
#' coef(fit)
#' \donttest{
#' fit_ml <- stst_fit(x, n_items = 30, model = "4PB", method = "ml")
#' summary(fit_ml)
#' confint(fit_ml)
#' }
#' @export
stst_fit <- function(x, n_items = NULL, model = c("4PCB", "4PB", "2PB"),
                     method = c("moments", "ml"), k = "lord",
                     reliability = NULL, bounds = c(NA, NA),
                     control = list(), ...) {
  cl <- match.call()
  model <- match.arg(model)
  method <- match.arg(method)
  kmode <- "fixed"
  if (identical(k, "estimate")) {
    if (method != "ml") {
      stop("`k = \"estimate\"` requires `method = \"ml\"`.", call. = FALSE)
    }
    if (model == "4PCB") kmode <- "estimate"
  }
  d <- .stst_data(x, n_items)
  K <- d$n_items
  warn <- character()
  bounds <- as.numeric(bounds)
  refit <- list(model = model, method = method, k = k,
                reliability = reliability,
                bounds = if (model == "2PB") c(NA_real_, NA_real_) else bounds,
                control = control)
  if (length(bounds) != 2L) stop("`bounds` must be c(l, u).", call. = FALSE)
  if (model == "2PB") {
    if (!all(is.na(bounds))) {
      warning("`bounds` is ignored for the 2PB model.", call. = FALSE)
    }
    bounds <- c(0, 1)
  }
  if (!is.na(bounds[1]) && !is.na(bounds[2]) && !(bounds[1] < bounds[2])) {
    stop("`bounds` must satisfy l < u.", call. = FALSE)
  }
  if (any(!is.na(bounds) & (bounds < 0 | bounds > 1))) {
    stop("`bounds` must lie in [0, 1].", call. = FALSE)
  }

  # Lord's k ---------------------------------------------------------------
  rel_in <- reliability
  k_source <- "none (binomial errors)"
  kval <- 0
  if (model == "4PCB" && kmode == "estimate") {
    # starting value only: Lord's k when a reliability is available
    if (is.null(rel_in)) rel_in <- d$kr20
    kval <- 0.5
    k_source <- "estimated by maximum likelihood"
    if (!is.null(rel_in) && !is.na(rel_in) && rel_in > 0 && rel_in < 1) {
      kval <- max(lord_k(d$moments$mean, d$moments$var, K, rel_in,
                         truncate = FALSE), 0.05)
    }
  } else if (model == "4PCB") {
    if (is.character(k)) {
      if (!identical(k, "lord")) stop("`k` must be \"lord\" or a number.",
                                      call. = FALSE)
      if (is.null(rel_in)) rel_in <- d$kr20
      if (is.null(rel_in) || is.na(rel_in)) {
        stop("`reliability` is required to compute Lord's k when `x` is not ",
             "an item matrix (or use `k = 0`, or `model = \"4PB\"`).",
             call. = FALSE)
      }
      if (!(rel_in > 0 && rel_in < 1)) {
        stop("`reliability` must be in (0, 1).", call. = FALSE)
      }
      k_raw <- lord_k(d$moments$mean, d$moments$var, K, rel_in,
                      truncate = FALSE)
      kval <- max(k_raw, 0)
      k_source <- if (is.null(reliability)) "Lord's k from KR-20"
                  else "Lord's k from reliability"
      if (k_raw < 0) {
        warn <- c(warn, sprintf(
          "Lord's k was negative (%.4g) and was set to 0 (binomial errors).",
          k_raw))
      }
    } else {
      if (!is.numeric(k) || length(k) != 1L || !is.finite(k) || k < 0) {
        stop("`k` must be \"lord\" or a single non-negative number.",
             call. = FALSE)
      }
      kval <- k
      k_source <- "user supplied"
    }
  } else if (!identical(k, "lord") && !isTRUE(all(k == 0))) {
    warn <- c(warn, sprintf("`k` is ignored for the %s model.", model))
  }
  if (kval > 0 && K < 3) stop("Lord's k needs at least 3 items.",
                              call. = FALSE)

  if (method == "ml") {
    if (!is.list(control)) stop("`control` must be a list.", call. = FALSE)
    res <- .stst_fit_ml(d, K, model, bounds, kmode, kval, k_source, rel_in,
                        warn, control, cl)
    refit$reliability <- rel_in
    refit$reliability_input <- reliability
    res$refit <- refit
    res$items <- d$items
    res$lord_check <- .lord_negative(res$params, K)
    res$warnings <- c(res$warnings, .lord_note(res$lord_check))
    return(res)
  }

  # Moments and fit --------------------------------------------------------
  om <- d$moments
  if (!(om$var > 0)) stop("The observed scores have no variance.",
                          call. = FALSE)
  tm <- .true_moments(om$fact, K, kval)
  if (!is.finite(tm$var) || tm$var <= 0) {
    stop("The true-score variance estimate is not positive; ",
         "the model cannot be fitted by moments.", call. = FALSE)
  }
  ft <- .fit_true_dist(tm, bounds)
  warn <- c(warn, ft$notes)
  if (ft$moments_fit < 4L && model != "2PB" && all(is.na(bounds))) {
    warn <- c(warn, sprintf("Fitted with %d moments: %s.",
                            ft$moments_fit, ft$rule))
  }

  prob <- dbetacbinom(K, ft$alpha, ft$beta, ft$l, ft$u, kval)
  if (any(prob < 0)) {
    warn <- c(warn, sprintf(
      "Negative fitted probabilities (min = %.3g) kept as computed.",
      min(prob)))
  }
  efreq <- d$N * prob
  fm <- .prob_moments(prob)
  mom <- cbind(
    raw = c(om$mean, om$sd, om$skew, om$kurt),
    fitted = c(fm$mean, fm$sd, fm$skew, fm$kurt),
    true = c(K * tm$mean, K * sqrt(tm$var), tm$skew, tm$kurt))
  rownames(mom) <- c("mean", "sd", "skew", "kurt")
  params <- c(alpha = ft$alpha, beta = ft$beta, l = ft$l, u = ft$u,
              k = kval)
  rel <- list(input = rel_in, kr20 = d$kr20, kr21 = d$kr21,
              k_source = k_source,
              implied = K^2 * tm$var / om$var)
  refit$reliability <- rel_in
  refit$reliability_input <- reliability
  gof <- .gof_chisq(d$freq, efreq, ft$moments_fit)
  lchk <- .lord_negative(params, K)
  warn <- c(warn, .lord_note(lchk))

  structure(list(
    call = cl, model = model, method = method, n_items = K, N = d$N,
    freq = d$freq, params = params, moments = mom,
    fit_rule = list(moments_fit = ft$moments_fit, rule = ft$rule,
                    notes = ft$notes),
    fitted = list(prob = prob, freq = efreq),
    reliability = rel, gof = gof, warnings = warn,
    true_moments = tm, input_type = d$type, npar = ft$moments_fit,
    refit = refit, items = d$items, lord_check = lchk),
    class = "stst_fit")
}

# Moments of a distribution over 0:K given its probabilities (possibly with
# small negative entries, which are used as computed).
.prob_moments <- function(prob) {
  x <- seq_along(prob) - 1
  mu <- sum(prob * x)
  v <- sum(prob * (x - mu)^2)
  list(mean = mu, sd = sqrt(v),
       skew = sum(prob * (x - mu)^3) / v^1.5,
       kurt = sum(prob * (x - mu)^4) / v^2)
}

# Chi-square statistics. Likelihood ratio: 2 sum O log(O / E) over cells with
# O > 0 and E > 0, with n_items + 1 cells counted for the degrees of freedom.
# Pearson: cells with E > 0 are used as they are and the cells with E <= 0
# are pooled into one cell. Degrees of freedom: cells - 1 - moments fitted.
.gof_chisq <- function(obs, fit, moments_fit) {
  ok <- obs > 0 & fit > 0
  lr <- 2 * sum(obs[ok] * log(obs[ok] / fit[ok]))
  lr_df <- length(obs) - 1L - moments_fit
  pos <- fit > 0
  pe <- sum((obs[pos] - fit[pos])^2 / fit[pos])
  ncell <- sum(pos)
  if (any(!pos)) {
    pe <- pe + (sum(obs[!pos]) - sum(fit[!pos]))^2 / sum(fit[!pos])
    ncell <- ncell + 1L
  }
  pe_df <- ncell - 1L - moments_fit
  pv <- function(s, df) if (df >= 1) stats::pchisq(s, df, lower.tail = FALSE)
                        else NA_real_
  list(pearson = c(chisq = pe, df = pe_df, p = pv(pe, pe_df)),
       lr = c(chisq = lr, df = lr_df, p = pv(lr, lr_df)))
}
