# The heritability from summary() against a simulated truth. This must not
# reuse the formula in summary.comp_vc(): a test that repeats the formula
# passes whether or not the formula is right.

# Strains or outbred animals with known genetic values. The truth is the
# share of the variance among the animals that is genetic, counted from the
# simulated values themselves.
sim_known_h2 <- function(seed, n = 150, n_founders = 2, inbred = TRUE,
                         n_loci = 100, h2 = 0.5) {
  withr::local_seed(seed)
  ids <- paste0("i", seq_len(n))
  draw <- function() matrix(sample.int(n_founders, n * n_loci, TRUE), n)
  hap1 <- draw()
  hap2 <- if (inbred) hap1 else draw()
  K <- matrix(0, n, n, dimnames = list(ids, ids))
  g <- matrix(0, n, 2)
  for (l in seq_len(n_loci)) {
    P <- (diag(n_founders)[hap1[, l], ] + diag(n_founders)[hap2[, l], ]) / 2
    K <- K + tcrossprod(P) / n_loci
    g <- g + P %*% matrix(stats::rnorm(n_founders * 2), n_founders)
  }
  total <- function(x) sum(apply(x, 2, stats::var))
  g <- g * sqrt(2 * h2 / total(g))
  e <- matrix(stats::rnorm(n * 2, sd = sqrt(1 - h2)), n)
  pheno <- compcore::comp_ilr_inv(
    g + e, compcore::comp_ilr_basis(3, parts = c("a", "b", "c")))
  rownames(pheno) <- ids
  list(pheno = pheno, K = K, truth = total(g) / (total(g) + total(e)))
}

# Average error of the reported heritability over 20 data sets, because one
# estimate is noisy (its standard deviation is about 0.05 here).
h2_bias <- function(...) {
  mean(vapply(1:20, function(seed) {
    sim <- sim_known_h2(seed, ...)
    summary(est_comp_vc(sim$pheno, sim$K))[["h2_trace"]] - sim$truth
  }, numeric(1)))
}

test_that("summary() gives the simulated h2 in two-founder inbred strains", {
  skip_on_cran()
  expect_lt(abs(h2_bias(n_founders = 2, inbred = TRUE)), 0.05)    # like BXD
})

test_that("summary() gives the simulated h2 in a two-founder outbred cross", {
  skip_on_cran()
  expect_lt(abs(h2_bias(n_founders = 2, inbred = FALSE)), 0.05)   # like an F2
})
