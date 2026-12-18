# Gauss-Legendre nodes and weights on [a, b] (Golub-Welsch).
.gauss_legendre <- function(m, a = 0, b = 1) {
  i <- seq_len(m - 1L)
  beta <- i / sqrt(4 * i^2 - 1)
  J <- matrix(0, m, m)
  J[cbind(i, i + 1L)] <- beta
  J[cbind(i + 1L, i)] <- beta
  e <- eigen(J, symmetric = TRUE)
  x <- e$values
  w <- 2 * e$vectors[1L, ]^2
  o <- order(x)
  list(nodes = (b - a) / 2 * x[o] + (a + b) / 2,
       weights = (b - a) / 2 * w[o])
}

# Gauss-Jacobi rule for the beta(alpha, beta) probability measure on [0, 1]:
# nodes t_j and weights w_j (sum 1) such that
#   sum_j w_j f(t_j) = E f(T),  T ~ Beta(alpha, beta),
# exactly for every polynomial f of degree <= 2 m - 1. The nodes are the
# eigenvalues of the Jacobi matrix of the monic orthogonal polynomials for
# the weight t^(alpha-1) (1-t)^(beta-1) (Golub and Welsch, 1969), whose
# recurrence coefficients are the classical closed forms for Jacobi
# polynomials with parameters (a, b) = (beta - 1, alpha - 1) on [-1, 1],
# mapped to [0, 1]. Unlike Gauss-Legendre, the rule integrates the beta
# density itself, so it is accurate when alpha < 1 or beta < 1 (integrable
# singularities at the limits). The beta density is not evaluated.
.gauss_jacobi_beta <- function(m, alpha, beta) {
  a <- beta - 1
  b <- alpha - 1
  j <- 0:(m - 1L)
  s <- 2 * j + a + b
  diag_x <- numeric(m)
  diag_x[1L] <- (b - a) / (a + b + 2)
  if (m > 1L) {
    jj <- j[-1L]
    sj <- s[-1L]
    diag_x[-1L] <- (b^2 - a^2) / (sj * (sj + 2))
  }
  off <- numeric(0)
  if (m > 1L) {
    n <- seq_len(m - 1L)
    sn <- 2 * n + a + b
    # (n + a + b) / (2n + a + b - 1) equals 1 for n = 1 (0/0 if a + b = -1)
    ratio <- (n + a + b) / (sn - 1)
    ratio[1L] <- 1
    off2 <- 4 * n * (n + a) * (n + b) * ratio / (sn^2 * (sn + 1))
    off <- sqrt(off2)
  }
  J <- diag(diag_x, m)
  if (m > 1L) {
    J[cbind(seq_len(m - 1L), 2:m)] <- off
    J[cbind(2:m, seq_len(m - 1L))] <- off
  }
  e <- eigen(J, symmetric = TRUE)
  o <- order(e$values)
  x <- e$values[o]
  w <- e$vectors[1L, o]^2
  list(nodes = (1 + x) / 2, weights = w / sum(w))
}
