# Changes from the composition QTL rerun feedback (Dec 2026).

test_that("the all-marker solver matches qr() marker by marker", {
  set.seed(11)
  n <- 40
  n_markers <- 30
  probs <- array(stats::rgamma(n * 8 * n_markers, 0.3), c(n, 8, n_markers))
  probs[, 3, 1:5] <- 0                         # allele absent
  probs[, 5, 6:10] <- probs[, 4, 6:10]         # two alleles always together
  probs <- sweep(probs, c(1, 3), apply(probs, c(1, 3), sum), "/")
  dimnames(probs) <- list(paste0("i", 1:n), LETTERS[1:8],
                          paste0("m", 1:n_markers))
  probs[, , 11:12] <- 0
  probs[, 4, 11:12] <- 1                       # every individual carries D
  K <- tcrossprod(matrix(probs, n)) / n_markers + diag(0.05, n)
  Z <- matrix(stats::rnorm(n * 3), n)
  C <- cbind(1, stats::rnorm(n))
  eig <- eigen_kinship(K)
  fit <- fit_null(Z, C, eig, TRUE, 200, 1e-8)
  prep <- prepare_rotation(Z, C, eig, fit$G, fit$E)
  fast <- scan_markers(prep, probs)
  slow_stat <- numeric(n_markers)
  slow_rank <- integer(n_markers)
  for (m in seq_len(n_markers)) {
    Ug <- prep$Ut %*% probs[, -1, m]
    for (tr in prep$traits) {
      r <- project_qr(Ug, tr)
      slow_stat[m] <- slow_stat[m] + r$ss
      slow_rank[m] <- r$rank
    }
  }
  expect_equal(unname(fast$stat), slow_stat, tolerance = 1e-10)
  expect_equal(unname(fast$df), slow_rank * 3)
  expect_equal(unname(fast$df[1:12]), c(rep(18, 10), 0, 0))
  expect_equal(unname(fast$neglog10p[11:12]), c(0, 0))
})

test_that("scans record convergence and give the same result on 2 cores", {
  skip_on_os("windows")
  sim <- sim_comp_cross(n = 60, n_chr = 2, seed = 4)
  one <- scan1comp(sim$genoprobs, sim$pheno, sim$kinship)
  conv <- attr(one, "converged")
  expect_type(conv, "logical")
  expect_named(conv, names(sim$genoprobs))
  expect_true(is.numeric(attr(one, "vc")[[1]]$rel_change))
  two <- scan1comp(sim$genoprobs, sim$pheno, sim$kinship, cores = 2)
  expect_identical(unclass(one), unclass(two))
  lr <- scan1comp_lr(sim$genoprobs, sim$pheno, sim$kinship)
  expect_equal(dim(attr(lr, "converged")),
               c(length(sim$genoprobs), ncol(lr)))
  lr2 <- scan1comp_lr(sim$genoprobs, sim$pheno, sim$kinship, cores = 2)
  expect_identical(unclass(lr), unclass(lr2))
  warnings <- capture_warnings(
    short <- scan1comp(sim$genoprobs, sim$pheno, sim$kinship, max_iter = 2))
  expect_length(warnings, 2)
  expect_match(warnings, "relative change in log-likelihood")
  expect_false(any(attr(short, "converged")))
  expect_error(scan1comp(sim$genoprobs, sim$pheno, sim$kinship, cores = -1),
               "whole number")
})

test_that("permutations do not depend on cores, and chunks combine", {
  skip_on_os("windows")
  sim <- sim_comp_cross(n = 40, n_chr = 2, seed = 5)
  a <- scan1comp_perm(sim$genoprobs, sim$pheno, sim$kinship, n_perm = 6,
                      seed = 9)
  b <- scan1comp_perm(sim$genoprobs, sim$pheno, sim$kinship, n_perm = 6,
                      seed = 9, cores = 2)
  expect_identical(a, b)
  c1 <- scan1comp_perm(sim$genoprobs, sim$pheno, sim$kinship, n_perm = 3,
                       seed = 35001)
  c2 <- scan1comp_perm(sim$genoprobs, sim$pheno, sim$kinship, n_perm = 3,
                       seed = 35002)
  both <- rbind(c1, c2)
  expect_s3_class(both, "scan1perm")
  expect_equal(dim(both), c(6, 1))
  expect_equal(unname(both[, 1]), c(c1[, 1], c2[, 1]))
  expect_true(is.finite(summary(both, alpha = 0.2)[1, 1]))
  l1 <- scan1comp_lr_perm(sim$genoprobs, sim$pheno, sim$kinship, n_perm = 3,
                          seed = 2)
  l2 <- scan1comp_lr_perm(sim$genoprobs, sim$pheno, sim$kinship, n_perm = 3,
                          seed = 2, cores = 2)
  expect_identical(l1, l2)
})

test_that("summary() of est_comp_vc() rescales G by the kinship diagonal", {
  sim <- sim_comp_cross(n = 80, n_chr = 1, seed = 1)
  K <- sim$kinship[["1"]]
  vc <- est_comp_vc(sim$pheno, K)
  expect_equal(vc$kinship_scale, mean(diag(2 * K)))
  expect_equal(dim(vc$fitted), c(80, ncol(sim$pheno) - 1))
  # The default leaves out shared relatedness; the flag turns that off.
  expect_equal(vc$kinship_shared, mean((2 * K)[upper.tri(K)]))
  centred <- vc$G * (vc$kinship_scale - vc$kinship_shared)
  expect_equal(unname(summary(vc)["h2_trace"]),
               sum(diag(centred)) / sum(diag(centred + vc$E)))
  s <- summary(vc, subtract_shared = FALSE)
  s1 <- summary(vc, sample_scale = FALSE)
  expect_equal(s1, summary(vc, sample_scale = FALSE, subtract_shared = FALSE))
  G <- vc$G * vc$kinship_scale
  expect_equal(unname(s["h2_trace"]),
               sum(diag(G)) / sum(diag(G + vc$E)))
  expect_equal(unname(s1["h2_trace"]),
               sum(diag(vc$G)) / sum(diag(vc$G + vc$E)))
  expect_equal(s1[grep("^h2_logratio", names(s1))][[1]],
               {
                 Tg <- compcore::variation_matrix(vc$G, vc$basis)
                 Tp <- compcore::variation_matrix(vc$G + vc$E, vc$basis)
                 Tg[1, 2] / Tp[1, 2]
               })
  sp <- summary(vc, proportions = TRUE, n_mc = 2000, seed = 1)
  expect_length(grep("^h2_prop", names(sp)), ncol(sim$pheno))
})

test_that("find_marker_genes() keeps every qualifying gene with n_top = Inf", {
  signature <- rbind(g1 = c(a = 10, b = 0.1), g2 = c(8, 0.2), g3 = c(3, 1),
                     g4 = c(1, 1))
  m <- find_marker_genes(signature, n_top = Inf)
  expect_equal(m$a, c("g1", "g2", "g3"))
  expect_equal(find_marker_genes(signature, n_top = Inf, min_lfc = 2)$a,
               c("g1", "g2"))
})
