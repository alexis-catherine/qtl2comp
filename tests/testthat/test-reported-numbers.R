# The numbers users read, checked against answers that do not come from the
# package: a simulated truth, a textbook formula, or qtl2 and base R.

# ---- heritability

test_that("G and E match the analysis of variance of replicated strains", {
  # Unrelated strains with r mice each: the balanced one-way layout, where
  # REML has a closed form. E is the mean square within strains and the
  # variance between strains, 2 G for inbred strains, is (MSB - MSW) / r.
  n_strains <- 30
  r <- 4
  strain <- rep(seq_len(n_strains), each = r)
  ids <- paste0("m", seq_along(strain))
  B <- compcore::comp_ilr_basis(3, parts = c("a", "b", "c"))
  Z <- withr::with_seed(1, {
    between <- matrix(stats::rnorm(n_strains * 2), n_strains)
    between[strain, ] + matrix(stats::rnorm(length(strain) * 2), ncol = 2)
  })
  pheno <- compcore::comp_ilr_inv(Z, B)
  K <- outer(strain, strain, "==") * 1
  rownames(pheno) <- ids
  dimnames(K) <- list(ids, ids)

  strain_means <- rowsum(Z, strain) / r
  MSB <- r * stats::cov(strain_means)
  MSW <- crossprod(Z - strain_means[strain, ]) / (length(strain) - n_strains)

  vc <- est_comp_vc(pheno, K, tol = 1e-13, max_iter = 20000)
  expect_equal(unname(vc$E), MSW, tolerance = 1e-4)
  expect_equal(unname(2 * vc$G), (MSB - MSW) / r, tolerance = 1e-4)
})

# ---- genome scans

test_that("the joint test matches MANOVA when mice are unrelated", {
  # With unrelated mice the mixed model is ordinary multivariate
  # regression, and the statistic is Pillai's trace times the residual
  # degrees of freedom of the null model.
  sim <- sim_small(n = 80, seed = 3)
  ids <- rownames(sim$pheno)
  K <- diag(0.5, length(ids))
  dimnames(K) <- list(ids, ids)
  sex <- matrix(rep(0:1, 40), dimnames = list(ids, "sex"))
  out <- scan1comp(sim$genoprobs, sim$pheno, K, addcovar = sex,
                   tol = 1e-13)
  Z <- unclass(compcore::comp_ilr(sim$pheno))
  for (marker in c("c1m2", "c1m5", "c2m7")) {
    P <- sim$genoprobs[[substr(marker, 2, 2)]][, -1, marker]
    fit <- stats::manova(Z ~ sex + P)
    pillai <- summary(fit, test = "Pillai")$stats["P", "Pillai"]
    p <- stats::pchisq((80 - 2) * pillai, 7 * 3, lower.tail = FALSE)
    expect_equal(out[marker, 1], -log10(p), tolerance = 1e-5)
  }
})

# Two correlated liver and spleen weights with a shared remainder, as a
# three-part composition, in the F2 mice that ship with qtl2.
iron_data <- function() {
  iron <- qtl2::read_cross2(system.file("extdata", "iron.zip",
                                        package = "qtl2"))
  iron <- iron[, c("2", "7", "8", "16")]
  probs <- qtl2::calc_genoprob(iron, error_prob = 0.002)
  ids <- rownames(iron$pheno)
  sex <- matrix(as.numeric(iron$covar[ids, "sex"] == "m"),
                dimnames = list(ids, "sex"))
  pheno <- cbind(iron$pheno, rest = 400)
  list(probs = probs, kinship = qtl2::calc_kinship(probs, "loco"),
       sex = sex, pheno = pheno / rowSums(pheno))
}

test_that("log-ratio scans match qtl2::scan1() on qtl2's iron data", {
  x <- iron_data()
  lr <- c("liver/rest", "spleen/rest", "liver/spleen")
  Y <- with(as.data.frame(x$pheno), cbind(
    log(liver / rest), log(spleen / rest), log(liver / spleen)))
  dimnames(Y) <- list(rownames(x$pheno), lr)
  ours <- scan1comp_lr(x$probs, x$pheno, x$kinship, logratios = lr,
                       addcovar = x$sex, tol = 1e-12, max_iter = 20000)
  lod <- qtl2::scan1(x$probs, Y, x$kinship, addcovar = x$sex, reml = TRUE)
  # scan1() re-estimates the residual variance at each marker, and we hold
  # it at the null value, RSS0 / (n - 2). The LOD gives RSS1 / RSS0, so one
  # statistic follows exactly from the other. An F2 has 3 genotypes: 2 df.
  n <- nrow(Y)
  stat <- (n - 2) * (1 - 10^(-2 * unclass(lod) / n))
  expected <- -stats::pchisq(stat, 2, lower.tail = FALSE, log.p = TRUE) /
    log(10)
  expect_equal(dim(ours), dim(expected))
  expect_gt(max(expected), 5)               # there is a peak to get right
  expect_lt(max(abs(unclass(ours)[rownames(expected), lr] - expected)), 0.01)
})

# ---- founder effects

test_that("two-part allele effects match qtl2::scan1coef()", {
  sim <- sim_small(n = 100, parts = c(a = 0.7, b = 0.3), seed = 2,
                   qtl_effect = matrix(c(1, 1, 0, 0, 0, 0, 0, 0)))
  ours <- scan1comp_coef(sim$genoprobs, sim$pheno, sim$kinship, sim$qtl,
                         tol = 1e-13, max_iter = 20000)
  y <- log(sim$pheno[, "a", drop = FALSE] / sim$pheno[, "b"])
  theirs <- qtl2::scan1coef(sim$genoprobs[, "1"], y, sim$kinship[["1"]],
                            reml = TRUE)[sim$qtl, LETTERS[1:8]]
  expect_equal(ours$clr[, "a"] - ours$clr[, "b"], theirs - mean(theirs),
               tolerance = 1e-3)
})

test_that("allele effects recover the simulated effects", {
  # Founders move different log-ratios by different amounts. `effect` is per
  # allele copy; the reported effects are for two copies.
  effect <- rbind(A = c(1, 0, 0), B = c(0, 1, 0), C = c(0, 0, -1),
                  D = c(0, 0, 0))
  # Averaged over data sets, because one estimate is noisy.
  runs <- lapply(1:6, function(seed) {
    sim <- sim_comp_cross(n = 300, n_chr = 2, n_markers = 20, h2 = 0.05,
                          n_founders = 4, qtl_effect = effect, seed = seed)
    est <- scan1comp_coef(sim$genoprobs, sim$pheno, sim$kinship, sim$qtl)
    list(est = est$clr, basis = sim$basis)
  })
  est <- Reduce(`+`, lapply(runs, `[[`, "est")) / length(runs)
  truth <- 2 * scale(effect, scale = FALSE) %*% t(runs[[1]]$basis)
  expect_lt(max(abs(est - truth)), 0.25)
})
