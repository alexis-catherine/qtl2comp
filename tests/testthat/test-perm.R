test_that("permutations are reproducible and leave the session's RNG alone", {
  sim <- sim_small(n = 30)
  set.seed(5)
  before <- .Random.seed
  a <- scan1comp_perm(sim$genoprobs, sim$pheno, sim$kinship, n_perm = 5)
  expect_identical(.Random.seed, before)
  b <- scan1comp_perm(sim$genoprobs, sim$pheno, sim$kinship, n_perm = 5,
                      seed = attr(a, "seed"))
  expect_identical(a, b)
  expect_s3_class(a, "scan1perm")
  expect_equal(dim(a), c(5, 1))
})

test_that("strata and blocks permute as documented", {
  strata <- rep(c("f", "m"), each = 5)
  withr::with_seed(1, o <- permute_ids(10, strata = strata))
  expect_setequal(o[1:5], 1:5)
  expect_setequal(o[6:10], 6:10)
  blocks <- rep(c("s1", "s2", "s3"), c(2, 3, 1))
  withr::with_seed(2, o <- permute_ids(6, blocks = blocks))
  # every individual of a block takes the same donor
  expect_equal(length(unique(o[1:2])), 1)
  expect_equal(length(unique(o[3:5])), 1)
  sim <- sim_small(n = 30)
  expect_error(scan1comp_perm(sim$genoprobs, sim$pheno, sim$kinship,
                              n_perm = 2, perm_strata = c(a = 1)),
               "named by individual")
})
