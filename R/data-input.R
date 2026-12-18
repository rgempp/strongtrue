# Data input -----------------------------------------------------------------
#
# Internal constructor that turns the three supported input types into one
# standard list:
#   (a) a 0/1 item-response matrix or data.frame (persons in rows),
#   (b) a numeric vector of number-correct total scores (plus `n_items`),
#   (c) a frequency table: a data.frame with `score` and `freq` columns, or a
#       one-dimensional `table` whose names are the scores (plus `n_items`).
#
# Moment conventions (matching the reference programs used for validation):
# the sample moments use the divisor N (not N - 1), the skewness is
# m3 / m2^(3/2) and the kurtosis is m4 / m2^2 (a normal distribution has
# kurtosis 3, not 0).

.stst_data <- function(x, n_items = NULL) {
  kr <- list(kr20 = NA_real_, kr21 = NA_real_)
  items <- NULL
  if (is.data.frame(x) && all(c("score", "freq") %in% names(x))) {
    type <- "frequency table"
    freq <- .freq_from_table(x[["score"]], x[["freq"]], n_items)
  } else if (is.data.frame(x) || is.matrix(x)) {
    type <- "item matrix"
    m <- as.matrix(x)
    if (!is.numeric(m) && !is.logical(m)) {
      stop("An item matrix must be numeric (0/1).", call. = FALSE)
    }
    if (anyNA(m)) stop("Item matrix contains missing values.", call. = FALSE)
    if (!all(m %in% c(0, 1))) {
      stop("An item matrix must contain only 0/1 responses.", call. = FALSE)
    }
    if (!is.null(n_items) && n_items != ncol(m)) {
      stop("`n_items` does not match the number of columns of `x`.",
           call. = FALSE)
    }
    n_items <- ncol(m)
    total <- rowSums(m)
    freq <- tabulate(total + 1L, nbins = n_items + 1L)
    names(freq) <- 0:n_items
    kr <- .kr_from_items(m)
    items <- m
    storage.mode(items) <- "integer"
    dimnames(items) <- list(NULL, colnames(m))
  } else if (inherits(x, "table") && length(dim(x)) == 1L) {
    type <- "frequency table"
    freq <- .freq_from_table(as.numeric(names(x)), as.vector(x), n_items)
  } else if (is.numeric(x) && is.null(dim(x))) {
    type <- "total scores"
    if (anyNA(x)) stop("`x` contains missing values.", call. = FALSE)
    freq <- .freq_from_table(x, rep(1, length(x)), n_items)
  } else {
    stop("`x` must be an item matrix, a vector of total scores, ",
         "or a frequency table.", call. = FALSE)
  }
  n_items <- as.integer(length(freq) - 1L)
  N <- sum(freq)
  if (N <= 0) stop("No observations.", call. = FALSE)
  list(type = type, n_items = n_items, N = N, freq = freq,
       moments = .obs_moments(freq), kr20 = kr$kr20, kr21 = kr$kr21,
       items = items)
}

# Aggregates (score, freq) pairs into a frequency vector over 0:n_items.
.freq_from_table <- function(score, freq, n_items) {
  if (is.null(n_items)) {
    stop("`n_items` is required when `x` is a frequency table or a vector ",
         "of total scores.", call. = FALSE)
  }
  if (length(n_items) != 1L || !is.finite(n_items) || n_items < 3 ||
      n_items != round(n_items)) {
    stop("`n_items` must be a single integer >= 3.", call. = FALSE)
  }
  score <- as.numeric(score)
  freq <- as.numeric(freq)
  if (anyNA(score) || anyNA(freq) || any(freq < 0)) {
    stop("Scores and frequencies must be non-missing; frequencies >= 0.",
         call. = FALSE)
  }
  if (any(score != round(score)) || any(score < 0) || any(score > n_items)) {
    stop("Scores must be integers in 0:n_items.", call. = FALSE)
  }
  out <- numeric(n_items + 1L)
  agg <- tapply(freq, score, sum)
  out[as.integer(names(agg)) + 1L] <- as.vector(agg)
  names(out) <- 0:n_items
  out
}

# KR-20 and KR-21 from a 0/1 matrix (all divisors N: the ratios do not depend
# on the divisor as long as it is the same for numerator and denominator).
.kr_from_items <- function(m) {
  K <- ncol(m)
  total <- rowSums(m)
  v <- mean((total - mean(total))^2)
  mu <- mean(total)
  p <- colMeans(m)
  if (v <= 0) return(list(kr20 = NA_real_, kr21 = NA_real_))
  list(kr20 = K / (K - 1) * (1 - sum(p * (1 - p)) / v),
       kr21 = K / (K - 1) * (1 - mu * (K - mu) / (K * v)))
}

# Sample moments of a frequency distribution over 0:K: mean, variance and
# standard deviation (divisor N), skewness and kurtosis (not excess), and the
# first four factorial moments E[X(X-1)...(X-i+1)].
.obs_moments <- function(freq) {
  K <- length(freq) - 1L
  x <- 0:K
  p <- freq / sum(freq)
  mu <- sum(p * x)
  m2 <- sum(p * (x - mu)^2)
  m3 <- sum(p * (x - mu)^3)
  m4 <- sum(p * (x - mu)^4)
  fact <- vapply(1:4, function(i) {
    sum(p * vapply(x, function(v) prod(v - seq_len(i) + 1), numeric(1)))
  }, numeric(1))
  list(mean = mu, var = m2, sd = sqrt(m2),
       skew = if (m2 > 0) m3 / m2^1.5 else NA_real_,
       kurt = if (m2 > 0) m4 / m2^2 else NA_real_,
       fact = fact)
}
