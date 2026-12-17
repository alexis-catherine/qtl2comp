# Dense multivariate normal calculations for checking the fast code on
# small data. vec(Z) stacks the columns of Z, so Cov(vec(Z)) = G (x) K +
# E (x) I.
dense_loglik <- function(Z, C, K, G, E) {
  n <- nrow(Z)
  k <- ncol(Z)
  V <- kronecker(G, K) + kronecker(E, diag(n))
  X <- kronecker(diag(k), C)
  Vi <- solve(V)
  y <- as.vector(Z)
  b <- solve(t(X) %*% Vi %*% X, t(X) %*% Vi %*% y)
  r <- y - X %*% b
  -0.5 * (n * k * log(2 * pi) + as.numeric(determinant(V)$modulus) +
            drop(t(r) %*% Vi %*% r))
}

# Generalised residual sum of squares with G and E fixed.
dense_rss <- function(Z, X, K, G, E) {
  n <- nrow(Z)
  k <- ncol(Z)
  V <- kronecker(G, K) + kronecker(E, diag(n))
  XX <- kronecker(diag(k), X)
  Vi <- solve(V)
  y <- as.vector(Z)
  b <- qr.solve(t(XX) %*% Vi %*% XX, t(XX) %*% Vi %*% y)
  r <- y - XX %*% b
  drop(t(r) %*% Vi %*% r)
}

sim_small <- function(n = 40, seed = 1, ...) {
  sim_comp_cross(n = n, n_chr = 2, n_markers = 10, seed = seed, ...)
}
