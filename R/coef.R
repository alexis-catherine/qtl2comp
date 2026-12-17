# Founder allele effects at one marker.

#' Founder allele effects on a composition
#'
#' Estimates the effect of each founder allele at one marker on every ilr
#' coordinate by generalised least squares, under the null fit of `G` and
#' `E` for that chromosome, and maps them to centred log-ratio (clr)
#' effects. Effects are centred over founders.
#'
#' The clr effects `V beta`, where `V` is the basis, do not depend on the
#' basis. The clr effect of an allele on part `i` is its effect on
#' `log(y_i)` relative to the geometric mean of all parts, and the
#' difference of two clr effects is the effect on that pairwise log-ratio.
#'
#' @inheritParams scan1comp
#' @param marker Name of the marker.
#' @return A list of class `comp_coef` with `clr` (founders x parts),
#'   `ilr` (founders x coordinates), `carriers` (number of individuals whose
#'   probability for each founder allele is at least 0.5; for strains with
#'   two copies, the number of carrier strains), and `chr`, `marker` and
#'   `basis`.
#' @family scans
#' @export
#' @examples
#' sim <- sim_comp_cross(n = 100, n_chr = 1, seed = 1)
#' out <- scan1comp(sim$genoprobs, sim$pheno, sim$kinship)
#' top <- rownames(out)[which.max(out)]
#' scan1comp_coef(sim$genoprobs, sim$pheno, sim$kinship, marker = top)
scan1comp_coef <- function(genoprobs, pheno, kinship, marker,
                           addcovar = NULL, Xcovar = NULL, basis = NULL,
                           reml = TRUE, max_iter = 2000, tol = 1e-8) {
  genoprobs <- check_genoprobs(genoprobs)
  chr <- NA_character_
  for (c in names(genoprobs)) {
    if (marker %in% dimnames(genoprobs[[c]])[[3]]) chr <- c
  }
  if (is.na(chr)) {
    stop("Marker \"", marker, "\" is not in `genoprobs`.", call. = FALSE)
  }
  if (is.list(kinship) && !is.matrix(kinship)) {
    kinship <- check_kinship(kinship, chr)
  }
  setup <- setup_scan(chr_subset(genoprobs, chr), pheno, kinship, addcovar,
                      basis, reml, Xcovar, max_iter, tol)
  ids <- setup$ids
  probs <- setup$genoprobs[[chr]][ids, , marker]
  eig <- eigen_kinship(if (is.matrix(kinship)) kinship[ids, ids] else
    kinship[[chr]][ids, ids])
  vc <- setup$vc[[chr]]

  # GLS on each transformed trait, then back to the ilr coordinates. The
  # probabilities sum to 1, so they replace the intercept.
  rot <- diagonalise(vc$G, vc$E)
  Zt <- crossprod(eig$U, setup$Z) %*% t(rot$T)
  X <- cbind(setup$covariates[[chr]][, -1, drop = FALSE], probs)
  Xr <- crossprod(eig$U, X)
  Bt <- matrix(0, ncol(X), length(rot$lambda),
               dimnames = list(colnames(X), NULL))
  for (j in seq_along(rot$lambda)) {
    w <- 1 / sqrt(eig$d * rot$lambda[j] + 1)
    Bt[, j] <- qr.coef(qr(w * Xr), w * Zt[, j])
  }
  B <- Bt %*% t(solve(rot$T))
  founders <- colnames(probs)
  ilr <- B[founders, , drop = FALSE]
  ilr <- sweep(ilr, 2, colMeans(ilr, na.rm = TRUE))
  colnames(ilr) <- colnames(setup$basis)
  clr <- ilr %*% t(setup$basis)
  out <- list(clr = clr, ilr = ilr, carriers = colSums(probs >= 0.5),
              chr = chr, marker = marker, basis = setup$basis)
  class(out) <- "comp_coef"
  out
}

#' @export
print.comp_coef <- function(x, ...) {
  cat("Founder effects on the clr scale at", x$marker, "on chromosome",
      x$chr, "\n")
  print(round(cbind(x$clr, carriers = x$carriers), 3))
  invisible(x)
}

#' Plot founder effects on a composition
#'
#' Bar chart of the clr effect of each founder allele on each part. With
#' eight founders the bars use qtl2's colour-blind-friendly
#' [qtl2::CCcolors].
#'
#' @param x Output of [scan1comp_coef()].
#' @param col Colours, one per founder. Defaults to [qtl2::CCcolors] with
#'   eight founders and Paul Tol's muted palette otherwise.
#' @param ... Passed to [graphics::barplot()].
#' @return Nothing; draws a plot.
#' @family scans
#' @export
plot.comp_coef <- function(x, col = NULL, ...) {
  n_founders <- nrow(x$clr)
  if (is.null(col)) {
    col <- if (n_founders == 8) unname(qtl2::CCcolors) else
      rep_len(tol_muted, n_founders)
  }
  old <- graphics::par(mar = c(4, 4.5, 2, 1), las = 1)
  on.exit(graphics::par(old))
  graphics::barplot(x$clr, beside = TRUE, col = col, border = NA,
                    ylab = "clr effect", legend.text = rownames(x$clr),
                    args.legend = list(bty = "n", ncol = 2), ...)
  graphics::abline(h = 0, col = "grey60")
  graphics::title(main = paste0(x$marker, " (chr ", x$chr, ")"),
                  adj = 0, font.main = 2)
  invisible(NULL)
}

# Paul Tol's muted palette, for anything that is not a CC founder.
tol_muted <- c("#332288", "#88CCEE", "#44AA99", "#117733", "#999933",
               "#DDCC77", "#CC6677", "#882255", "#AA4499")
