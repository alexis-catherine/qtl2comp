test_that("clr effects sum to zero, are basis-free and find the QTL alleles", {
  sim <- sim_comp_cross(n = 150, n_chr = 1, n_markers = 20, seed = 4)
  partition <- cbind(c(1, -1, -1, -1), c(0, 1, 1, -1), c(0, 1, -1, 0))
  rownames(partition) <- colnames(sim$pheno)
  balance <- compcore::comp_sbp_basis(partition)
  a <- scan1comp_coef(sim$genoprobs, sim$pheno, sim$kinship, sim$qtl,
                      tol = 1e-12, max_iter = 20000)
  b <- scan1comp_coef(sim$genoprobs, sim$pheno, sim$kinship, sim$qtl,
                      basis = balance, tol = 1e-12, max_iter = 20000)
  expect_equal(unname(rowSums(a$clr)), rep(0, 8))
  expect_equal(unname(colSums(a$clr)), rep(0, 4))
  expect_equal(a$clr, b$clr, tolerance = 1e-5)
  # The default QTL raises the first pivot coordinate (CM against the rest)
  # for founders A and B.
  expect_true(all(a$clr[c("A", "B"), "CM"] > 0))
  expect_equal(names(a$carriers), LETTERS[1:8])
  expect_error(scan1comp_coef(sim$genoprobs, sim$pheno, sim$kinship, "nope"),
               "not in `genoprobs`")
})

test_that("chr_subset() keeps one chromosome and its attributes", {
  sim <- sim_small(n = 20)
  one <- chr_subset(sim$genoprobs, "2")
  expect_named(one, "2")
  expect_s3_class(one, "calc_genoprob")
  expect_equal(attr(one, "is_x_chr"), c(`2` = FALSE))
})
