test_that("qtl2's CCcolors are the colour-blind-friendly founder set", {
  # qtl2 >= 0.28 (the version required in DESCRIPTION) uses this set,
  # derived from Wong (2011); CCaltcolors and CCorigcolors are the old ones.
  expect_equal(qtl2::CCcolors,
               c(AJ = "#F0E442", B6 = "#555555", `129` = "#E69F00",
                 NOD = "#0072B2", NZO = "#56B4E9", CAST = "#009E73",
                 PWK = "#D55E00", WSB = "#CC79A7"))
})
