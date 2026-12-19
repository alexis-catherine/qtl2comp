test_that("each log-ratio's statistic is the drop in generalised RSS", {
  sim <- sim_small(n = 30, parts = c(a = 0.5, b = 0.3, c = 0.2))
  out <- scan1comp_lr(chr_subset(sim$genoprobs, "1"), sim$pheno,
                      sim$kinship, logratios = c("a/b+c", "b/c"))
  K <- sim$kinship[["1"]]
  marker <- dimnames(sim$genoprobs[["1"]])[[3]][4]
  P <- sim$genoprobs[["1"]][, , marker]
  C <- matrix(1, nrow(sim$pheno), 1)
  for (lab in c("a/b+c", "b/c")) {
    vc <- attr(out, "vc")[[lab]][["1"]]
    y <- attr(out, "logratios")[, lab, drop = FALSE]
    stat <- dense_rss(y, C, 2 * K, vc$G, vc$E) -
      dense_rss(y, cbind(C, P[, -1]), 2 * K, vc$G, vc$E)
    expect_equal(attr(out, "df")[marker, lab], 7)
    expect_equal(unclass(out)[marker, lab],
                 -stats::pchisq(stat, 7, lower.tail = FALSE, log.p = TRUE) /
                   log(10), tolerance = 1e-6)
  }
})

test_that("log-ratio values and weights are as documented", {
  sim <- sim_small(n = 30, parts = c(a = 0.5, b = 0.3, c = 0.2))
  Y <- sim$pheno
  out <- scan1comp_lr(sim$genoprobs, Y, sim$kinship)
  expect_equal(colnames(out), c("a/rest", "b/rest", "c/rest"))
  expect_equal(attr(out, "logratios")[, "a/rest"],
               log(Y[, "a"] / sqrt(Y[, "b"] * Y[, "c"])))
  bal <- scan1comp_lr(sim$genoprobs, Y, sim$kinship, logratios = "a+b/c")
  expect_equal(attr(bal, "logratios")[, "a+b/c"],
               log(sqrt(Y[, "a"] * Y[, "b"]) / Y[, "c"]))
  sbp <- compcore::comp_sbp_basis(cbind(c(a = 1, b = 1, c = -1),
                                        c(1, -1, 0)))
  co <- scan1comp_lr(sim$genoprobs, Y, sim$kinship, logratios = "coords",
                     basis = sbp)
  expect_equal(colnames(co), c("a+b/c", "a/b"))
  expect_equal(unname(attr(co, "weights")), unname(unclass(sbp)[, 1:2]),
               ignore_attr = TRUE)
})

test_that("the scan does not depend on the scale of a log-ratio", {
  sim <- sim_small(n = 30, parts = c(a = 0.5, b = 0.3, c = 0.2))
  W <- cbind(ab = c(a = 1, b = -1, c = 0))
  go <- function(lr) {
    scan1comp_lr(sim$genoprobs, sim$pheno, sim$kinship, logratios = lr,
                 tol = 1e-12, max_iter = 20000)
  }
  one <- go(W)
  three <- go(3 * W)
  chr <- go("a/b")
  expect_equal(unclass(one)[, 1], unclass(three)[, 1], tolerance = 1e-5)
  expect_equal(unclass(one)[, 1], unclass(chr)[, 1], tolerance = 1e-5)
})

test_that("with two parts it is the joint scan", {
  sim <- sim_small(n = 40, parts = c(a = 0.6, b = 0.4))
  joint <- scan1comp(sim$genoprobs, sim$pheno, sim$kinship)
  lr <- scan1comp_lr(sim$genoprobs, sim$pheno, sim$kinship,
                     logratios = "a/b")
  expect_equal(unclass(lr)[, 1], unclass(joint)[, 1], tolerance = 1e-5)
})

test_that("a locus on one log-ratio scores higher than in the joint test", {
  sim <- sim_comp_cross(n = 200, n_chr = 2, n_markers = 30, seed = 1)
  joint <- scan1comp(sim$genoprobs, sim$pheno, sim$kinship)
  lr <- scan1comp_lr(sim$genoprobs, sim$pheno, sim$kinship,
                     logratios = "coords")
  # The simulated QTL acts on the first pivot coordinate alone.
  expect_gt(max(lr[, 1]), max(joint))
  expect_equal(names(which.max(lr[, 1])), names(which.max(joint[, 1])))
})

test_that("permutations cover every log-ratio and are reproducible", {
  sim <- sim_small(n = 30)
  set.seed(5)
  before <- .Random.seed
  a <- scan1comp_lr_perm(sim$genoprobs, sim$pheno, sim$kinship, n_perm = 5)
  expect_identical(.Random.seed, before)
  b <- scan1comp_lr_perm(sim$genoprobs, sim$pheno, sim$kinship, n_perm = 5,
                         seed = attr(a, "seed"))
  expect_identical(a, b)
  expect_s3_class(a, "scan1perm")
  expect_equal(colnames(a), c(paste0(colnames(sim$pheno), "/rest"), "max"))
  expect_equal(unname(a[, "max"]), unname(apply(a[, 1:4], 1, max)))
  # The same permutation for every log-ratio: each column matches a scan of
  # that log-ratio alone with the same seed.
  one <- scan1comp_lr_perm(sim$genoprobs, sim$pheno, sim$kinship,
                           logratios = "CM/Fib+Endo+Immune", n_perm = 5,
                           seed = attr(a, "seed"))
  expect_equal(unname(one[, 1]), unname(a[, 1]))
  thr <- summary(a, alpha = 0.2)
  expect_true(all(thr[, "max"] >= thr[, 1:4]))
})

test_that("bad log-ratios give clear errors", {
  sim <- sim_small(n = 30, parts = c(a = 0.5, b = 0.3, c = 0.2))
  go <- function(lr) scan1comp_lr(sim$genoprobs, sim$pheno, sim$kinship,
                                  logratios = lr)
  expect_error(go("a/z"), "Unknown part")
  expect_error(go(cbind(x = c(a = 1, b = 1, c = 0))), "sum to zero")
  expect_error(go(cbind(x = c(a = 1, b = -1))), "one row per part")
  expect_error(go(1), "must be")
  Y <- sim$pheno
  Y[, "b"] <- Y[, "a"] / 2
  Y <- Y / rowSums(Y)
  expect_error(scan1comp_lr(sim$genoprobs, Y, sim$kinship,
                            logratios = c("a/b", "a/c")),
               "do not vary.*a/b")
})
