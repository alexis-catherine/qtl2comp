test_that("find_marker_genes() ranks genes by specificity", {
  signature <- rbind(Myh6 = c(CM = 50, Fib = 0.1, Endo = 0.2),
                     Tnnt2 = c(20, 0.5, 0.5),
                     Col1a1 = c(1, 80, 0.5),
                     Pecam1 = c(0.3, 0.2, 40),
                     Actb = c(30, 30, 30),
                     Rare = c(0.4, 0, 0))
  m <- find_marker_genes(signature, n_top = 2)
  expect_named(m, c("CM", "Fib", "Endo"))
  expect_equal(m$CM, c("Myh6", "Tnnt2"))
  expect_equal(m$Fib[1], "Col1a1")
  expect_false("Rare" %in% m$CM)   # below min_expr
  expect_error(find_marker_genes(matrix(1, 2, 2)), "named rows")
})

test_that("screen_marker_eqtl() flags cis and trans marker eQTL near peaks", {
  peaks <- data.frame(chr = c("2", "11", "5"), pos = c(114, 70, 10))
  eqtl <- data.frame(gene = c("Acta2", "Myh6", "Pecam1", "Gsn", "Other"),
                     chr = c("2", "14", "11", "11", "5"),
                     pos = c(113.5, 55, 72, 69, 10), lod = c(9.1, 12, 7, 3, 20))
  gene_pos <- data.frame(gene = c("Acta2", "Myh6", "Pecam1", "Gsn"),
                         chr = c("19", "14", "11", "2"),
                         pos = c(34, 55, 75, 35))
  markers <- list(CM = "Myh6", Mural = "Acta2", Endo = c("Pecam1", "Gsn"))
  out <- screen_marker_eqtl(peaks, eqtl, markers, gene_pos)
  expect_equal(out$flagged, c(TRUE, TRUE, FALSE))
  expect_equal(out$marker_eqtl_trans[1], "Acta2 (Mural; LOD 9.1)")
  expect_equal(out$marker_eqtl_cis[2], "Pecam1 (Endo; LOD 7.0)")
  expect_equal(out$marker_eqtl_trans[2], "Gsn (Endo; LOD 3.0)")
  # min_lod and types narrow the screen
  out2 <- screen_marker_eqtl(peaks, eqtl, markers, gene_pos, min_lod = 5,
                             types = c("CM", "Endo"))
  expect_equal(out2$flagged, c(FALSE, TRUE, FALSE))
  expect_equal(out2$n_marker_eqtl_trans[2], 0)
  # without gene positions every flag counts as trans
  out3 <- screen_marker_eqtl(peaks, eqtl, markers)
  expect_equal(out3$n_marker_eqtl_cis, c(0, 0, 0))
  expect_error(screen_marker_eqtl(peaks, eqtl[, -4], markers), "lod")
  expect_error(screen_marker_eqtl(peaks, eqtl, markers, types = "Hep"),
               "No markers")
})

test_that("a gene marking two types is labelled with both", {
  expect_equal(marker_lookup(list(a = c("g1", "g2"), b = "g2")),
               c(g1 = "a", g2 = "a/b"))
})
