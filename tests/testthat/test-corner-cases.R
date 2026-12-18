# Corner cases: degenerate compositions, genotypes, covariates and kinship.

sim <- sim_small(n = 60)

test_that("compositions with no variation are errors, not silent fits", {
  P <- sim$pheno
  P[] <- 0.25
  expect_error(est_comp_vc(P, sim$kinship[["1"]]), "same composition")
  expect_error(scan1comp(sim$genoprobs, P, sim$kinship), "same composition")
  P[] <- 1
  expect_error(suppressWarnings(scan1comp(sim$genoprobs, P, sim$kinship)),
               "same composition")
  P <- sim$pheno
  P[] <- rep(P[1, ], each = nrow(P))
  expect_error(est_comp_vc(P, sim$kinship[["1"]]), "same composition")
  P <- sim$pheno
  P[, "Fib"] <- P[, "CM"] / 2
  expect_error(suppressWarnings(est_comp_vc(P, sim$kinship[["1"]])),
               "do not vary: CM/Fib")
})

test_that("all-zero and non-finite phenotypes are errors", {
  P <- sim$pheno
  P[] <- 0
  expect_error(scan1comp(sim$genoprobs, P, sim$kinship), "zero")
  P <- sim$pheno
  P[5, 1] <- Inf
  expect_error(scan1comp(sim$genoprobs, P, sim$kinship), "infinite")
})

test_that("duplicated ids are errors", {
  P <- sim$pheno[c(1, 1:59), ]
  expect_error(scan1comp(sim$genoprobs, P, sim$kinship), "Duplicated")
})

test_that("covariates collinear with the intercept are dropped", {
  sex <- rep(0:1, 30)
  cov <- cbind(female = sex, male = 1 - sex)
  rownames(cov) <- rownames(sim$pheno)
  expect_message(
    out <- scan1comp(sim$genoprobs, sim$pheno, sim$kinship, addcovar = cov),
    "Dropping column.*male")
  ref <- scan1comp(sim$genoprobs, sim$pheno, sim$kinship,
                   addcovar = cov[, "female", drop = FALSE])
  expect_equal(unclass(out)[, 1], unclass(ref)[, 1])
  cov2 <- cbind(a = seq_len(60), b = 2 * seq_len(60))
  rownames(cov2) <- rownames(sim$pheno)
  expect_message(est_comp_vc(sim$pheno, sim$kinship[["1"]], addcovar = cov2),
                 "Dropping column.*b")
})

test_that("a marker where every individual has one allele scores 0", {
  for (founder in c(1, 2, 8)) {
    G <- sim$genoprobs
    G[["1"]][, , 5] <- 0
    G[["1"]][, founder, 5] <- 1
    out <- scan1comp(G, sim$pheno, sim$kinship)
    expect_equal(unclass(out)[5, 1], 0)
    expect_equal(unname(attr(out, "df")[5]), 0)
  }
  G <- sim$genoprobs
  G[["1"]][, , ] <- 1 / 8
  out <- scan1comp(G, sim$pheno, sim$kinship)
  expect_true(all(unclass(out)[1:10, 1] == 0))
})

test_that("genotype probabilities and kinship are checked", {
  G <- sim$genoprobs
  G[["1"]][1, 1, 1] <- NA
  expect_error(scan1comp(G, sim$pheno, sim$kinship), "missing or infinite")
  K <- sim$kinship[["1"]]
  ids <- rownames(sim$pheno)
  expect_error(est_comp_vc(sim$pheno, K * 0), "all zero")
  K2 <- K
  K2[1, 2] <- NA
  expect_error(est_comp_vc(sim$pheno, K2), "missing or infinite")
  K2 <- K
  K2[1, 2] <- 5
  expect_error(est_comp_vc(sim$pheno, K2), "not symmetric")
  K2 <- K
  K2[1, 2] <- K2[2, 1] <- 5
  expect_warning(est_comp_vc(sim$pheno, K2), "positive semi-definite")
})

test_that("a two-part composition scans", {
  P <- sim$pheno[, 1:2]
  out <- suppressWarnings(scan1comp(sim$genoprobs, P, sim$kinship))
  expect_false(anyNA(out))
  expect_equal(max(attr(out, "df")), 7)
})

test_that("find_marker_genes() drops genes expressed alike in every type", {
  signature <- rbind(Myh6 = c(CM = 50, Fib = 0.1, Endo = 0.2),
                     Col1a1 = c(1, 80, 0.5),
                     Pecam1 = c(0.3, 0.2, 40),
                     Actb = c(30, 30, 30))
  m <- find_marker_genes(signature, n_top = 2)
  expect_false("Actb" %in% unlist(m))
  expect_equal(m$CM, "Myh6")
  m0 <- find_marker_genes(signature, n_top = 2, min_lfc = -Inf)
  expect_true("Actb" %in% m0$CM)
})
