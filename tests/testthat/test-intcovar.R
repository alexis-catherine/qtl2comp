# Interactive covariates in scan1comp() and scan1comp_perm().

group_covar <- function(ids, seed = 2) {
  g <- withr::with_seed(seed, sample(rep(0:1, length.out = length(ids))))
  matrix(g, dimnames = list(ids, "group"))
}

test_that("full and interaction statistics are drops in generalised RSS", {
  sim <- sim_small(n = 40, parts = c(a = 0.5, b = 0.3, c = 0.2))
  grp <- group_covar(rownames(sim$pheno))
  probs <- chr_subset(sim$genoprobs, "1")
  full <- scan1comp(probs, sim$pheno, sim$kinship, intcovar = grp)
  int <- scan1comp(probs, sim$pheno, sim$kinship, intcovar = grp,
                   test = "interaction")
  vc <- attr(full, "vc")[["1"]]
  expect_identical(vc, attr(int, "vc")[["1"]])
  K <- sim$kinship[["1"]]
  Z <- unclass(compcore::comp_ilr(sim$pheno, attr(full, "basis")))
  marker <- dimnames(probs[["1"]])[[3]][5]
  P <- probs[["1"]][, -1, marker]
  C <- cbind(1, grp[rownames(Z), ])
  rss0 <- dense_rss(Z, C, 2 * K, vc$G, vc$E)
  rss_add <- dense_rss(Z, cbind(C, P), 2 * K, vc$G, vc$E)
  rss_full <- dense_rss(Z, cbind(C, P, C[, 2] * P), 2 * K, vc$G, vc$E)
  neglog10p <- function(stat, df) {
    -stats::pchisq(stat, df, lower.tail = FALSE, log.p = TRUE) / log(10)
  }
  expect_equal(attr(full, "df")[[marker]], 2 * 7 * 2)
  expect_equal(attr(int, "df")[[marker]], 7 * 2)
  expect_equal(unclass(full)[marker, 1],
               neglog10p(rss0 - rss_full, 28), tolerance = 1e-6)
  expect_equal(unclass(int)[marker, 1],
               neglog10p(rss_add - rss_full, 14), tolerance = 1e-6)
  expect_equal(attr(int, "intcovar"), "group")
  expect_equal(attr(int, "test"), "interaction")
})

test_that("intcovar joins the null model and matches addcovar given twice", {
  sim <- sim_small(n = 40)
  grp <- group_covar(rownames(sim$pheno))
  a <- scan1comp(sim$genoprobs, sim$pheno, sim$kinship, intcovar = grp)
  b <- scan1comp(sim$genoprobs, sim$pheno, sim$kinship, addcovar = grp,
                 intcovar = grp)
  expect_equal(unclass(a)[, 1], unclass(b)[, 1])
  null <- scan1comp(sim$genoprobs, sim$pheno, sim$kinship, addcovar = grp)
  expect_equal(attr(a, "vc"), attr(null, "vc"))
})

test_that("the interaction test is basis-invariant", {
  sim <- sim_small(n = 40, parts = c(a = 0.4, b = 0.3, c = 0.2, d = 0.1))
  grp <- group_covar(rownames(sim$pheno))
  s1 <- scan1comp(sim$genoprobs, sim$pheno, sim$kinship, intcovar = grp,
                  test = "interaction", tol = 1e-10, max_iter = 20000)
  Q <- qr.Q(qr(matrix(c(2, 1, 0, 1, 3, 1, 0, 1, 4), 3)))
  basis2 <- compcore::comp_ilr_basis(4, rotation = Q,
                                     parts = colnames(sim$pheno))
  s2 <- scan1comp(sim$genoprobs, sim$pheno, sim$kinship, intcovar = grp,
                  test = "interaction", basis = basis2, tol = 1e-10,
                  max_iter = 20000)
  expect_equal(unclass(s1)[, 1], unclass(s2)[, 1], tolerance = 1e-5)
})

test_that("the interaction test finds a group-specific QTL, not an additive one", {
  sim <- sim_comp_cross(n = 300, n_chr = 2, n_markers = 20, seed = 4,
                        parts = c(a = 0.4, b = 0.3, c = 0.3),
                        qtl_effect = NULL)
  ids <- rownames(sim$pheno)
  grp <- group_covar(ids, seed = 5)
  probs <- sim$genoprobs[["1"]][, , 10]
  # A QTL that shifts part a against part b in group 1 only.
  shift <- 1.5 * (probs[, 1] - probs[, 2]) * grp[ids, 1]
  pheno_int <- sim$pheno * cbind(exp(shift), exp(-shift), 1)
  pheno_int <- pheno_int / rowSums(pheno_int)
  int <- scan1comp(sim$genoprobs, pheno_int, sim$kinship, intcovar = grp,
                   test = "interaction")
  expect_equal(rownames(int)[which.max(int)], rownames(int)[10])
  expect_gt(max(int), 4)
  # The same shift in both groups is additive, not an interaction.
  add <- 1.2 * (probs[, 1] - probs[, 2])
  pheno_add <- sim$pheno * cbind(exp(add), exp(-add), 1)
  pheno_add <- pheno_add / rowSums(pheno_add)
  int_add <- scan1comp(sim$genoprobs, pheno_add, sim$kinship,
                       intcovar = grp, test = "interaction")
  full_add <- scan1comp(sim$genoprobs, pheno_add, sim$kinship,
                        intcovar = grp)
  expect_lt(unclass(int_add)[10, 1], 3)
  expect_gt(unclass(full_add)[10, 1], 4)
})

test_that("interaction p-values are close to uniform without a QTL", {
  sim <- sim_comp_cross(n = 200, n_chr = 3, n_markers = 30, seed = 7,
                        qtl_effect = NULL)
  grp <- group_covar(rownames(sim$pheno))
  out <- scan1comp(sim$genoprobs, sim$pheno, sim$kinship, intcovar = grp,
                   test = "interaction")
  p <- 10^(-unclass(out)[, 1])
  expect_gt(mean(p), 0.3)
  expect_lt(mean(p), 0.7)
})

test_that("permutations take intcovar and the interaction test", {
  sim <- sim_small(n = 40)
  grp <- group_covar(rownames(sim$pheno))
  strata <- setNames(as.character(grp[, 1]), rownames(grp))
  perm <- scan1comp_perm(sim$genoprobs, sim$pheno, sim$kinship,
                         intcovar = grp, test = "interaction", n_perm = 5,
                         perm_strata = strata, seed = 1)
  expect_s3_class(perm, "scan1perm")
  expect_equal(nrow(perm), 5)
  expect_true(all(perm > 0))
})

test_that("bad interaction inputs give clear errors", {
  sim <- sim_small(n = 30)
  expect_error(scan1comp(sim$genoprobs, sim$pheno, sim$kinship,
                         test = "interaction"), "needs `intcovar`")
  const <- matrix(1, nrow(sim$pheno),
                  dimnames = list(rownames(sim$pheno), "k"))
  expect_error(scan1comp(sim$genoprobs, sim$pheno, sim$kinship,
                         intcovar = const), "must vary")
  expect_error(scan1comp(sim$genoprobs, sim$pheno, sim$kinship,
                         intcovar = matrix(0:1, 30)), "row names")
})

test_that("comp_strain_response is the Aitchison difference of strain means", {
  ids <- paste0("m", 1:12)
  p <- withr::with_seed(1, matrix(stats::runif(36, 0.1, 1), 12, 3,
                                  dimnames = list(ids, c("a", "b", "c"))))
  p <- p / rowSums(p)
  strain <- setNames(rep(c("s1", "s2", "s3"), each = 4), ids)
  diet <- setNames(rep(c("chow", "chow", "hfd", "hfd"), 3), ids)
  r <- comp_strain_response(p, strain, diet)
  expect_equal(rownames(r), c("s1", "s2", "s3"))
  expect_equal(unname(rowSums(r)), rep(1, 3))
  ilr <- function(x) unclass(compcore::comp_ilr(x))
  z <- ilr(p)
  want <- colMeans(z[c("m3", "m4"), ]) - colMeans(z[c("m1", "m2"), ])
  expect_equal(unname(ilr(r)["s1", ]), unname(want), tolerance = 1e-10)
  expect_equal(unname(attr(r, "n")["s2", ]), c(2, 2))
  diet["m1"] <- diet["m2"] <- "hfd"
  expect_message(r2 <- comp_strain_response(p, strain, diet), "only one")
  expect_equal(rownames(r2), c("s2", "s3"))
  expect_error(comp_strain_response(p, strain, setNames(rep(1:3, 4), ids)),
               "exactly two")
})

test_that("splitting strain replicates over intcovar gives a warning", {
  sim <- sim_small(n = 20)
  ids <- rownames(sim$pheno)
  rep_ids <- paste0(rep(ids, 2), rep(c("_a", "_b"), each = 20))
  probs <- lapply(sim$genoprobs, function(p) {
    q <- p[rep(ids, 2), , , drop = FALSE]
    dimnames(q)[[1]] <- rep_ids
    q
  })
  attributes(probs) <- attributes(sim$genoprobs)
  pheno <- withr::with_seed(3, compcore::closure(
    matrix(stats::runif(40 * 4, 0.1, 1), 40, 4,
           dimnames = list(rep_ids, colnames(sim$pheno)))))
  K <- qtl2::calc_kinship(probs)
  grp <- matrix(rep(0:1, each = 20), dimnames = list(rep_ids, "diet"))
  expect_warning(scan1comp(probs, pheno, K, intcovar = grp,
                           test = "interaction"), "identical genotypes")
  expect_no_warning(scan1comp(sim$genoprobs, sim$pheno, sim$kinship,
                              intcovar = group_covar(ids)))
})
