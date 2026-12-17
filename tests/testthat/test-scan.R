test_that("the scan does not depend on the ilr basis", {
  sim <- sim_small(n = 60)
  partition <- cbind(c(1, -1, -1, -1), c(0, 1, 1, -1), c(0, 1, -1, 0))
  rownames(partition) <- colnames(sim$pheno)
  balance <- compcore::comp_sbp_basis(partition)
  Q <- qr.Q(qr(matrix(c(2, 1, 0, 1, 3, 1, 0, 1, 4), 3)))
  rotated <- compcore::comp_ilr_basis(4, rotation = Q,
                                      parts = colnames(sim$pheno))
  pivot <- scan1comp(sim$genoprobs, sim$pheno, sim$kinship, tol = 1e-10,
                     max_iter = 20000)
  b <- scan1comp(sim$genoprobs, sim$pheno, sim$kinship, basis = balance,
                 tol = 1e-10, max_iter = 20000)
  r <- scan1comp(sim$genoprobs, sim$pheno, sim$kinship, basis = rotated,
                 tol = 1e-10, max_iter = 20000)
  expect_equal(unclass(b)[, 1], unclass(pivot)[, 1], tolerance = 1e-5)
  expect_equal(unclass(r)[, 1], unclass(pivot)[, 1], tolerance = 1e-5)
  # so is the order of the parts
  shuffled <- sim$pheno[, c(3, 1, 4, 2)]
  s <- scan1comp(sim$genoprobs, shuffled, sim$kinship, tol = 1e-10,
                 max_iter = 20000)
  expect_equal(unclass(s)[, 1], unclass(pivot)[, 1], tolerance = 1e-5)
})

test_that("the statistic is the drop in generalised RSS with G and E fixed", {
  sim <- sim_small(n = 30, parts = c(a = 0.5, b = 0.3, c = 0.2))
  out <- scan1comp(chr_subset(sim$genoprobs, "1"), sim$pheno, sim$kinship)
  vc <- attr(out, "vc")[["1"]]
  K <- sim$kinship[["1"]]
  Z <- unclass(compcore::comp_ilr(sim$pheno, attr(out, "basis")))
  marker <- dimnames(sim$genoprobs[["1"]])[[3]][4]
  P <- sim$genoprobs[["1"]][, , marker]
  C <- matrix(1, nrow(Z), 1)
  stat <- dense_rss(Z, C, 2 * K, vc$G, vc$E) -
    dense_rss(Z, cbind(C, P[, -1]), 2 * K, vc$G, vc$E)
  df <- attr(out, "df")[[marker]]
  expect_equal(df, 7 * 2)
  expect_equal(unclass(out)[marker, 1],
               -stats::pchisq(stat, df, lower.tail = FALSE, log.p = TRUE) /
                 log(10), tolerance = 1e-6)
})

test_that("the scan finds a simulated QTL", {
  sim <- sim_comp_cross(n = 200, n_chr = 2, n_markers = 30, seed = 3)
  out <- scan1comp(sim$genoprobs, sim$pheno, sim$kinship)
  expect_s3_class(out, "scan1")
  expect_equal(nrow(out), 60)
  top <- rownames(out)[which.max(out)]
  expect_equal(sub("m.*", "", top), "c1")
  expect_gt(max(out), 5)
  expect_equal(attr(out, "sample_size"), c(pheno = 200))
})

test_that("one kinship matrix is fitted once and used everywhere", {
  sim <- sim_small(n = 40)
  K <- sim$kinship[["1"]]
  out <- scan1comp(sim$genoprobs, sim$pheno, K)
  vc <- attr(out, "vc")
  expect_identical(vc[["1"]], vc[["2"]])
})

test_that("p-values are close to uniform without a QTL", {
  skip_on_cran()
  p <- numeric(0)
  for (s in 1:6) {
    sim <- sim_comp_cross(n = 80, n_chr = 2, n_markers = 5, seed = s,
                          qtl_effect = NULL)
    # With LOCO kinship and only two simulated chromosomes, half the
    # polygenic variance sits on the scanned chromosome and shows up as
    # signal, so use the overall kinship here.
    K <- overall_kinship(sim$genoprobs)
    out <- scan1comp(sim$genoprobs, sim$pheno, K)
    p <- c(p, 10^-unclass(out)[, 1])
  }
  # 60 tests; the mean of uniform p-values is 1/2
  expect_gt(mean(p), 0.35)
  expect_lt(mean(p), 0.65)
})

test_that("bad inputs give clear errors", {
  sim <- sim_small(n = 30)
  zeros <- sim$pheno
  zeros[1:2, "Immune"] <- 0
  expect_error(scan1comp(sim$genoprobs, zeros, sim$kinship),
               "2 zero\\(s\\): Immune \\(2\\).*comp_replace_zeros")
  bad_ids <- sim$pheno
  rownames(bad_ids) <- paste0("x", seq_len(nrow(bad_ids)))
  expect_error(scan1comp(sim$genoprobs, bad_ids, sim$kinship), "ids match")
  expect_error(scan1comp(sim$genoprobs, sim$pheno, sim$kinship["1"]),
               "no matrix for chromosome\\(s\\) 2")
  expect_message(scan1comp(sim$genoprobs, sim$pheno[-1, ], sim$kinship),
                 NA)
  extra <- rbind(sim$pheno, extra = c(0.25, 0.25, 0.25, 0.25))
  expect_message(scan1comp(sim$genoprobs, extra, sim$kinship),
                 "Using 30 of 31 individuals")
})

test_that("Xcovar enters the model on the X chromosome only", {
  sim <- sim_small(n = 40)
  gp <- sim$genoprobs
  attr(gp, "is_x_chr") <- c(`1` = FALSE, `2` = TRUE)
  sex <- matrix(rep(0:1, 20), dimnames = list(rownames(sim$pheno), "sex"))
  out <- scan1comp(gp, sim$pheno, sim$kinship, Xcovar = sex)
  auto <- scan1comp(sim$genoprobs, sim$pheno, sim$kinship)
  with_sex <- scan1comp(sim$genoprobs, sim$pheno, sim$kinship,
                        addcovar = sex)
  on_1 <- grepl("^c1m", rownames(out))
  expect_equal(unclass(out)[on_1, 1], unclass(auto)[on_1, 1])
  expect_equal(unclass(out)[!on_1, 1], unclass(with_sex)[!on_1, 1])
  # sex in both addcovar and Xcovar is dropped once, not an error
  both <- scan1comp(gp, sim$pheno, sim$kinship, addcovar = sex, Xcovar = sex)
  expect_equal(unclass(both)[!on_1, 1], unclass(with_sex)[!on_1, 1])
  expect_message(scan1comp(gp, sim$pheno, sim$kinship), "get_x_covar")
})

test_that("ML and REML scans are both basis-invariant", {
  sim <- sim_small(n = 50)
  partition <- cbind(c(1, -1, -1, -1), c(0, 1, 1, -1), c(0, 1, -1, 0))
  rownames(partition) <- colnames(sim$pheno)
  balance <- compcore::comp_sbp_basis(partition)
  for (reml in c(FALSE, TRUE)) {
    a <- scan1comp(sim$genoprobs, sim$pheno, sim$kinship, reml = reml,
                   tol = 1e-10, max_iter = 20000)
    b <- scan1comp(sim$genoprobs, sim$pheno, sim$kinship, basis = balance,
                   reml = reml, tol = 1e-10, max_iter = 20000)
    # agreement is limited by EM convergence, not by the model
    expect_equal(unclass(a)[, 1], unclass(b)[, 1], tolerance = 1e-4)
  }
})
