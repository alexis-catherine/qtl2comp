# Regression tests on real BXD data: the baseline 12 h dark-period sleep
# composition (wake, NREM, REM) of 33 BXD lines from Diessler et al. (2018).
# The fixture is built by data-raw/bxd_sleep_fixture.R. The reference
# values come from the full GeneNetwork marker grid; the fixture keeps one
# marker per run of identical allele probabilities, which leaves the scan
# unchanged, and the kinship matrices from the full grid.

bxd_sleep <- function() {
  f <- readRDS(test_path("fixtures", "bxd_sleep.rds"))
  f$pheno <- compcore::closure(f$pheno)
  f
}

test_that("the BXD sleep fixture is what the tests expect", {
  f <- bxd_sleep()
  expect_equal(dim(f$pheno), c(33, 3))
  expect_equal(colnames(f$pheno), c("Wake", "NREM", "REM"))
  expect_equal(names(f$genoprobs), c(1:19, "X"))
  expect_equal(names(f$kinship), names(f$genoprobs))
  expect_identical(rownames(f$genoprobs[["7"]]), rownames(f$pheno))
  expect_equal(unname(rowSums(f$pheno)), rep(1, 33))
})

test_that("the BXD baseline sleep chr 7 composition QTL is recovered", {
  skip_on_cran()
  f <- bxd_sleep()
  out <- suppressMessages(scan1comp(f$genoprobs, f$pheno, f$kinship))
  expect_equal(attr(out, "sample_size"), c(pheno = 33))
  top <- rownames(out)[which.max(out)]
  expect_equal(top, "rs31799039")
  expect_equal(f$pmap[["7"]][[top]], 105.55182, tolerance = 1e-6)
  expect_equal(max(unclass(out)), 3.6619, tolerance = 1e-4)
  # with 2 alleles and 3 parts, the test has 2 df
  expect_equal(attr(out, "df")[[top]], 2)
  # nothing else in the genome comes close
  peaks <- qtl2::find_peaks(out, f$pmap, threshold = 3)
  expect_equal(as.character(peaks$chr), "7")

  cf <- suppressMessages(scan1comp_coef(f$genoprobs, f$pheno, f$kinship,
                                        marker = top))
  # The DBA/2J allele moves time from wake to REM sleep.
  expect_equal(unname(cf$clr["D", c("Wake", "NREM", "REM")]),
               c(-0.188, 0.023, 0.165), tolerance = 0.01)
  expect_equal(unname(cf$carriers), c(9, 24))
})

test_that("BXD sleep permutation maxima match the reference values", {
  skip_on_cran()
  f <- bxd_sleep()
  perm <- suppressMessages(scan1comp_perm(f$genoprobs, f$pheno, f$kinship,
                                          n_perm = 20, seed = 20181212))
  expect_equal(as.numeric(perm),
               c(2.4861, 2.3267, 3.1131, 2.7943, 2.7028, 2.55, 2.1803,
                 2.0434, 2.5061, 1.9716, 2.3898, 2.8696, 2.4247, 2.4252,
                 2.2376, 2.137, 2.3883, 2.7455, 3.2363, 2.7021),
               tolerance = 1e-4)
  # The chr 7 peak (3.66) is above the 5% threshold. From 500 permutations
  # (seed 1) the threshold is 3.14; 20 give a rougher 3.12.
  expect_equal(unname(summary(perm, alpha = 0.05)[1, 1]), 3.12,
               tolerance = 0.005)
})
