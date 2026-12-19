# Joint genome scan of all ilr coordinates of a composition.

#' Genome scan of a composition
#'
#' Scans a composition jointly: at each marker, a likelihood-ratio test of
#' the founder allele effects on all `D - 1` ilr coordinates at once, in the
#' multivariate linear mixed model of [est_comp_vc()]. The genetic and
#' residual covariance matrices `G` and `E` are fitted once per chromosome
#' under the null model (with that chromosome's LOCO kinship, if given) and
#' held fixed across markers, as in GEMMA (Zhou and Stephens 2014).
#'
#' With `G` and `E` fixed, the statistic is chi-square with
#' `(alleles - 1) (D - 1)` degrees of freedom under the null. Results are
#' `-log10 p`, not LOD, so they compare across compositions with different
#' numbers of parts. LOD thresholds from qtl2 scans of single traits do not
#' apply: with 8 founders and 4 parts (21 degrees of freedom), `-log10 p`
#' of 4 matches a LOD of about 11.7. Use [scan1comp_perm()] for thresholds.
#' The test does not depend on the ilr basis: any two
#' bases give the same values.
#'
#' Zeros in `pheno` are an error; replace them first with
#' [compcore::comp_replace_zeros()]. Multiplicative replacement works row by
#' row, so it does not matter which individuals the scan later drops.
#'
#' On the X chromosome, give `Xcovar` from [qtl2::get_x_covar()]; its
#' columns are added to the covariates for X only, and the null model is
#' refitted with them, as in [qtl2::scan1()]. Use genotype probabilities
#' (or allele probabilities from [qtl2::genoprob_to_alleleprob()]) as for
#' the autosomes; columns that are not identifiable are dropped from the
#' test, and the degrees of freedom follow.
#'
#' @inheritParams est_comp_vc
#' @param genoprobs Genotype or allele probabilities from
#'   [qtl2::calc_genoprob()] or [qtl2::genoprob_to_alleleprob()].
#' @param kinship Kinship matrix, or a list of LOCO kinship matrices named
#'   by chromosome, as from [qtl2::calc_kinship()].
#' @param Xcovar Additive covariates for the X chromosome only, from
#'   [qtl2::get_x_covar()].
#' @return A matrix with one row per marker and one column, `-log10 p`, of
#'   class `scan1comp` and `scan1`, so that [qtl2::find_peaks()] and
#'   [plot()][plot.scan1comp] work on it. `find_peaks()` still calls the
#'   values `lod`, and its `drop` and `prob` intervals treat them as LOD,
#'   so read those intervals as rough. Attributes: `sample_size`, `df`
#'   (degrees of freedom by marker), `basis` and `vc`, the null fit for each
#'   chromosome.
#' @references
#' Zhou X, Stephens M (2014). Efficient multivariate linear mixed model
#' algorithms for genome-wide association studies. Nature Methods
#' 11:407-409. \doi{10.1038/nmeth.2848}
#' @family scans
#' @export
#' @examples
#' sim <- sim_comp_cross(n = 100, n_chr = 2, seed = 1)
#' out <- scan1comp(sim$genoprobs, sim$pheno, sim$kinship)
#' qtl2::find_peaks(out, sim$map, threshold = 3)
#' plot(out, sim$map)
scan1comp <- function(genoprobs, pheno, kinship, addcovar = NULL,
                      Xcovar = NULL, basis = NULL, reml = TRUE,
                      max_iter = 2000, tol = 1e-8) {
  setup <- setup_scan(genoprobs, pheno, kinship, addcovar, basis, reml,
                      Xcovar, max_iter, tol)
  results <- vector("list", length(setup$chrs))
  df <- results
  for (i in seq_along(setup$chrs)) {
    chr <- setup$chrs[i]
    probs <- setup$genoprobs[[chr]][setup$ids, , , drop = FALSE]
    res <- scan_markers(setup$prepared[[chr]], probs)
    results[[i]] <- res$neglog10p
    df[[i]] <- res$df
  }
  out <- matrix(unlist(results), ncol = 1,
                dimnames = list(unlist(lapply(results, names)), "pheno"))
  attr(out, "sample_size") <- c(pheno = length(setup$ids))
  attr(out, "df") <- unlist(df)
  attr(out, "basis") <- setup$basis
  attr(out, "vc") <- setup$vc
  class(out) <- c("scan1comp", "scan1", "matrix")
  out
}

#' Plot a composition scan
#'
#' Plots `-log10 p` along the genome with [qtl2::plot_scan1()].
#'
#' @param x Output of [scan1comp()].
#' @param map Marker map, as used by qtl2.
#' @param col Line colour.
#' @param ylab Axis label.
#' @param ... Passed to [qtl2::plot_scan1()].
#' @return Nothing; draws a plot.
#' @family scans
#' @export
plot.scan1comp <- function(x, map, col = "#332288",
                           ylab = expression(-log[10]~italic(p)), ...) {
  qtl2::plot_scan1(x, map, col = col, ylab = ylab, ...)
}

# ---- internal helpers

# Everything a scan needs before looping over markers: checked inputs, the
# ilr coordinates, and the null fit and rotated data for each chromosome.
# On the X chromosome, `Xcovar` joins the covariates, as in qtl2::scan1().
setup_scan <- function(genoprobs, pheno, kinship, addcovar, basis, reml,
                       Xcovar, max_iter, tol) {
  inputs <- setup_inputs(genoprobs, pheno, kinship, addcovar, Xcovar)
  Z <- compcore::comp_ilr(inputs$pheno[inputs$ids, , drop = FALSE], basis)
  basis <- attr(Z, "basis")
  Z <- unclass(Z)
  attr(Z, "basis") <- NULL
  check_z_rank(Z, inputs$C_auto, basis)
  fits <- null_fits(Z, inputs, reml, max_iter, tol)
  c(inputs[c("genoprobs", "chrs", "ids")],
    list(basis = basis, Z = Z), fits)
}

# Checked inputs shared by every scan: genotype probabilities, kinship by
# chromosome, the individuals in common, and the covariate matrices for
# the autosomes and for X.
setup_inputs <- function(genoprobs, pheno, kinship, addcovar, Xcovar) {
  genoprobs <- check_genoprobs(genoprobs)
  chrs <- names(genoprobs)
  is_x <- x_chromosomes(genoprobs)
  single_kinship <- is.matrix(kinship)
  kinship <- check_kinship(kinship, chrs)
  addcovar <- check_covar(addcovar)
  Xcovar <- if (any(is_x)) check_covar(Xcovar, "Xcovar") else NULL
  if (any(is_x) && is.null(Xcovar)) {
    message("Scanning the X chromosome without `Xcovar`; see ",
            "qtl2::get_x_covar().")
  }
  pheno <- check_pheno(pheno)
  id_sets <- c(list(rownames(genoprobs[[1]])), lapply(kinship, rownames))
  if (!is.null(Xcovar)) id_sets <- c(id_sets, list(rownames(Xcovar)))
  ids <- check_ids(pheno, id_sets, addcovar)
  C_auto <- covariate_matrix(addcovar, ids)
  C_x <- if (is.null(Xcovar)) C_auto else
    drop_dependent(cbind(C_auto, Xcovar[ids, , drop = FALSE]))
  list(genoprobs = genoprobs, chrs = chrs, is_x = is_x,
       single_kinship = single_kinship, kinship = kinship, pheno = pheno,
       ids = ids, C_auto = C_auto, C_x = C_x)
}

# The null fit and rotated data on each chromosome for traits `Z` (one or
# more columns). With one kinship matrix, the fit is shared by every
# chromosome with the same covariates. `what` names the traits in the
# warning when a fit does not converge.
null_fits <- function(Z, inputs, reml, max_iter, tol, what = NULL) {
  vc <- list()
  prepared <- list()
  covariates <- list()
  first_of_kind <- list()
  for (chr in inputs$chrs) {
    kind <- if (inputs$is_x[[chr]]) "X" else "A"
    C <- if (inputs$is_x[[chr]]) inputs$C_x else inputs$C_auto
    covariates[[chr]] <- C
    if (inputs$single_kinship && !is.null(first_of_kind[[kind]])) {
      # One kinship matrix: the null fit is the same on every chromosome
      # with the same covariates.
      vc[[chr]] <- vc[[first_of_kind[[kind]]]]
      prepared[[chr]] <- prepared[[first_of_kind[[kind]]]]
      next
    }
    first_of_kind[[kind]] <- chr
    ids <- inputs$ids
    eig <- eigen_kinship(inputs$kinship[[chr]][ids, ids])
    fit <- fit_null(Z, C, eig, reml, max_iter, tol)
    if (!fit$converged) {
      warning("The null model ", if (!is.null(what)) paste0("of ", what, " "),
              "for chromosome ", chr, " did not converge in ", max_iter,
              " iterations.", call. = FALSE)
    }
    vc[[chr]] <- fit[c("G", "E", "loglik", "n_iter", "converged", "reml")]
    prepared[[chr]] <- prepare_rotation(Z, C, eig, fit$G, fit$E)
  }
  list(covariates = covariates, vc = vc, prepared = prepared)
}

# Rotate individuals by the kinship eigenvectors and traits by the
# simultaneous diagonalisation of G and E, weight each transformed trait by
# its inverse standard deviation, and project out the covariates. Returns
# one entry per transformed trait.
prepare_rotation <- function(Z, C, eig, G, E) {
  rot <- diagonalise(G, E)
  Zt <- crossprod(eig$U, Z) %*% t(rot$T)
  Cr <- crossprod(eig$U, C)
  out <- vector("list", length(rot$lambda))
  for (j in seq_along(rot$lambda)) {
    w <- 1 / sqrt(eig$d * rot$lambda[j] + 1)
    Qc <- qr.Q(qr(w * Cr))
    y <- w * Zt[, j]
    out[[j]] <- list(R = w * t(eig$U), Qc = Qc,
                     y = drop(y - Qc %*% crossprod(Qc, y)))
  }
  out
}

# -log10 p at every marker of one chromosome. The transformed traits are
# independent with unit variance after weighting, so the likelihood-ratio
# statistic is the sum over traits of the squared length of each trait's
# projection onto the genotype columns.
scan_markers <- function(prepared, probs) {
  n <- dim(probs)[1]
  n_markers <- dim(probs)[3]
  # Probabilities sum to 1 and the intercept is in the null model, so one
  # allele column is dropped.
  n_cols <- dim(probs)[2] - 1
  geno <- matrix(probs[, -1, , drop = FALSE], n)
  stat <- numeric(n_markers)
  rank <- integer(n_markers)
  for (trait in prepared) {
    Gr <- trait$R %*% geno
    before <- sqrt(colSums(Gr^2))
    Gr <- Gr - trait$Qc %*% crossprod(trait$Qc, Gr)
    # A column that the covariates explain, such as an allele every
    # individual carries, leaves only rounding error; qr() would judge that
    # against its own tiny norm and count it, so zero it first.
    Gr[, sqrt(colSums(Gr^2)) <= 1e-8 * before] <- 0
    for (m in seq_len(n_markers)) {
      cols <- (m - 1) * n_cols + seq_len(n_cols)
      q <- qr(Gr[, cols, drop = FALSE])
      if (q$rank == 0) next
      stat[m] <- stat[m] + sum(qr.qty(q, trait$y)[seq_len(q$rank)]^2)
      rank[m] <- q$rank
    }
  }
  df <- rank * length(prepared)
  neglog10p <- ifelse(df > 0, -stats::pchisq(stat, pmax(df, 1),
                                              lower.tail = FALSE,
                                              log.p = TRUE) / log(10), 0)
  names(neglog10p) <- names(df) <- dimnames(probs)[[3]]
  list(neglog10p = neglog10p, df = df, stat = stat)
}
