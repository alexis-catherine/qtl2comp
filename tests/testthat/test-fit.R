test_that("the EM fit reaches the maximum of the dense likelihood", {
  sim <- sim_small(n = 40, parts = c(a = 0.5, b = 0.3, c = 0.2))
  K <- sim$kinship[["1"]]
  vc <- est_comp_vc(sim$pheno, K, reml = FALSE, tol = 1e-12,
                    max_iter = 20000)
  expect_true(vc$converged)
  Z <- unclass(compcore::comp_ilr(sim$pheno, vc$basis))
  C <- matrix(1, nrow(Z), 1)
  ll <- dense_loglik(Z, C, K, vc$G, vc$E)
  expect_equal(vc$loglik, ll, tolerance = 1e-8)

  # No nearby G and E does better.
  par_of <- function(G, E) c(chol(G)[upper.tri(G, TRUE)],
                             chol(E)[upper.tri(E, TRUE)])
  mat_of <- function(p) {
    U <- matrix(0, 2, 2); U[upper.tri(U, TRUE)] <- p
    crossprod(U)
  }
  negll <- function(p) -dense_loglik(Z, C, K, mat_of(p[1:3]), mat_of(p[4:6]))
  best <- stats::optim(par_of(vc$G, vc$E), negll, method = "BFGS",
                       control = list(reltol = 1e-12))
  expect_lt(-best$value - vc$loglik, 1e-4)
})

test_that("the fit is equivariant: another basis gives Q' G Q", {
  sim <- sim_small(n = 50)
  K <- sim$kinship[["1"]]
  partition <- cbind(c(1, -1, -1, -1), c(0, 1, 1, -1), c(0, 1, -1, 0))
  rownames(partition) <- colnames(sim$pheno)
  B2 <- compcore::comp_sbp_basis(partition)
  a <- est_comp_vc(sim$pheno, K, tol = 1e-12, max_iter = 20000)
  b <- est_comp_vc(sim$pheno, K, basis = B2, tol = 1e-12, max_iter = 20000)
  Q <- crossprod(a$basis, B2)
  expect_equal(b$loglik, a$loglik, tolerance = 1e-8)
  expect_equal(unname(b$G), unname(t(Q) %*% a$G %*% Q), tolerance = 1e-4)
  expect_equal(compcore::variation_matrix(a$G, a$basis),
               compcore::variation_matrix(b$G, b$basis),
               tolerance = 1e-4)
})

test_that("the REML fit reaches the maximum of the dense REML likelihood", {
  sim <- sim_small(n = 40, parts = c(a = 0.5, b = 0.3, c = 0.2))
  K <- sim$kinship[["1"]]
  sex <- matrix(rep(0:1, 20), dimnames = list(rownames(sim$pheno), "sex"))
  vc <- est_comp_vc(sim$pheno, K, addcovar = sex, tol = 1e-12,
                    max_iter = 20000)
  expect_true(vc$reml)
  Z <- unclass(compcore::comp_ilr(sim$pheno, vc$basis))
  C <- cbind(1, sex)
  expect_equal(vc$loglik, dense_loglik(Z, C, K, vc$G, vc$E, reml = TRUE),
               tolerance = 1e-8)
  par_of <- function(G, E) c(chol(G)[upper.tri(G, TRUE)],
                             chol(E)[upper.tri(E, TRUE)])
  mat_of <- function(p) {
    U <- matrix(0, 2, 2); U[upper.tri(U, TRUE)] <- p
    crossprod(U)
  }
  negll <- function(p) -dense_loglik(Z, C, K, mat_of(p[1:3]), mat_of(p[4:6]),
                                     reml = TRUE)
  best <- stats::optim(par_of(vc$G, vc$E), negll, method = "BFGS",
                       control = list(reltol = 1e-12))
  expect_lt(-best$value - vc$loglik, 1e-4)
  # REML variances are larger than ML ones
  ml <- est_comp_vc(sim$pheno, K, addcovar = sex, reml = FALSE, tol = 1e-12,
                    max_iter = 20000)
  expect_gt(sum(diag(vc$E)), sum(diag(ml$E)))
})

test_that("with two parts the fit matches qtl2's heritability", {
  skip_if_not("est_herit" %in% getNamespaceExports("qtl2"))
  sim <- sim_small(n = 60, parts = c(a = 0.7, b = 0.3), qtl_effect = NULL)
  K <- sim$kinship[["1"]]
  z <- compcore::comp_ilr(sim$pheno)
  y <- matrix(z, dimnames = list(rownames(z), "z"))
  for (reml in c(FALSE, TRUE)) {
    vc <- est_comp_vc(sim$pheno, K, reml = reml, tol = 1e-12,
                      max_iter = 20000)
    h2 <- qtl2::est_herit(y, K, reml = reml)
    expect_equal(as.numeric(vc$G / (vc$G + vc$E)), as.numeric(h2),
                 tolerance = 1e-3)
  }
})

test_that("covariates enter as fixed effects", {
  sim <- sim_small(n = 50)
  K <- sim$kinship[["1"]]
  sex <- matrix(rep(0:1, 25), dimnames = list(rownames(sim$pheno), "sex"))
  vc <- est_comp_vc(sim$pheno, K, addcovar = sex, reml = FALSE,
                    tol = 1e-12, max_iter = 20000)
  Z <- unclass(compcore::comp_ilr(sim$pheno, vc$basis))
  expect_equal(vc$loglik, dense_loglik(Z, cbind(1, sex), K, vc$G, vc$E),
               tolerance = 1e-8)
  expect_equal(rownames(vc$B), c("intercept", "sex"))
})
