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
#' numbers of parts. The test does not depend on the ilr basis: any two
#' bases give the same values.
#'
#' Zeros in `pheno` are an error; replace them first with
#' [compcore::comp_replace_zeros()]. Multiplicative replacement works row by
#' row, so it does not matter which individuals the scan later drops.
#'
#' With `intcovar`, the scan adds QTL-by-covariate terms (the genotype
#' columns times each interactive covariate), as in [qtl2::scan1()]. `G`
#' and `E` are still fitted once under the null and shared by all
#' individuals, so the test assumes the same residual covariance in every
#' group. When a group, such as a high-fat diet, inflates the variance of
#' the composition, check the result with separate scans in each group.
#'
#' The model also has no genotype-by-covariate random effect, so
#' polygenic interaction (strains, or genetically similar individuals,
#' responding differently to the covariate across the genome) inflates the
#' interaction test. This is severe when replicates of inbred strains are
#' spread over both levels of the covariate, and the scan warns then: in
#' BXD mice on two diets the median interaction statistic was five times
#' its null expectation. There, either set thresholds with
#' [scan1comp_perm()] and `perm_blocks` by strain, which keeps that
#' structure, or scan each strain's response from
#' [comp_strain_response()]. In outbred samples, check the calibration of
#' the interaction scan (for example, the median statistic) before reading
#' its p-values.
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
#' @param intcovar Optional numeric matrix, with individual ids as row
#'   names, of covariates that interact with the QTL, such as a 0/1 column
#'   for diet or sex. Columns not already in `addcovar` (by name) are added
#'   to it, so the null model always contains them.
#' @param test With `intcovar`, which test to report. `"full"`, as in
#'   [qtl2::scan1()], tests the QTL and its interaction with `intcovar`
#'   together against the null model, with
#'   `(alleles - 1) (1 + m) (D - 1)` degrees of freedom for `m` interactive
#'   columns. `"interaction"` tests only the QTL-by-covariate terms, against
#'   the model with an additive QTL, with `(alleles - 1) m (D - 1)` degrees
#'   of freedom: it asks whether the allele effects on the composition
#'   differ between, say, diets. Ignored without `intcovar`.
#' @return A matrix with one row per marker and one column, `-log10 p`, of
#'   class `scan1comp` and `scan1`, so that [qtl2::find_peaks()] and
#'   [plot()][plot.scan1comp] work on it. Attributes: `sample_size`, `df`
#'   (degrees of freedom by marker), `basis` and `vc`, the null fit for each
#'   chromosome; with `intcovar`, also `intcovar` (its column names) and
#'   `test`.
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
#'
#' # A QTL-by-group interaction test
#' group <- matrix(rep(0:1, 50), dimnames = list(rownames(sim$pheno), "group"))
#' int <- scan1comp(sim$genoprobs, sim$pheno, sim$kinship, intcovar = group,
#'                  test = "interaction")
scan1comp <- function(genoprobs, pheno, kinship, addcovar = NULL,
                      Xcovar = NULL, intcovar = NULL,
                      test = c("full", "interaction"), basis = NULL,
                      reml = TRUE, max_iter = 2000, tol = 1e-8) {
  test <- match.arg(test)
  setup <- setup_scan(genoprobs, pheno, kinship, addcovar, basis, reml,
                      Xcovar, max_iter, tol, intcovar)
  check_test(test, setup$intcovar)
  results <- vector("list", length(setup$chrs))
  df <- results
  for (i in seq_along(setup$chrs)) {
    chr <- setup$chrs[i]
    probs <- setup$genoprobs[[chr]][setup$ids, , , drop = FALSE]
    res <- scan_markers(setup$prepared[[chr]], probs, setup$intcovar, test)
    results[[i]] <- res$neglog10p
    df[[i]] <- res$df
  }
  out <- matrix(unlist(results), ncol = 1,
                dimnames = list(unlist(lapply(results, names)), "pheno"))
  attr(out, "sample_size") <- c(pheno = length(setup$ids))
  attr(out, "df") <- unlist(df)
  attr(out, "basis") <- setup$basis
  attr(out, "vc") <- setup$vc
  if (!is.null(setup$intcovar)) {
    attr(out, "intcovar") <- colnames(setup$intcovar)
    attr(out, "test") <- test
  }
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
                       Xcovar, max_iter, tol, intcovar = NULL) {
  intcovar <- check_covar(intcovar, "intcovar")
  addcovar <- add_intcovar(check_covar(addcovar), intcovar)
  inputs <- setup_inputs(genoprobs, pheno, kinship, addcovar, Xcovar)
  Z <- compcore::comp_ilr(inputs$pheno[inputs$ids, , drop = FALSE], basis)
  basis <- attr(Z, "basis")
  Z <- unclass(Z)
  attr(Z, "basis") <- NULL
  check_z_rank(Z, inputs$C_auto, basis)
  fits <- null_fits(Z, inputs, reml, max_iter, tol)
  if (!is.null(intcovar)) {
    intcovar <- intcovar[inputs$ids, , drop = FALSE]
    warn_split_replicates(inputs$kinship[[1]][inputs$ids, inputs$ids],
                          intcovar)
  }
  c(inputs[c("genoprobs", "chrs", "ids")],
    list(basis = basis, Z = Z, intcovar = intcovar), fits)
}

# `addcovar` with the columns of `intcovar` that it lacks, by name, so that
# the interactive covariates are always in the null model.
add_intcovar <- function(addcovar, intcovar) {
  if (is.null(intcovar)) return(addcovar)
  if (is.null(colnames(intcovar))) {
    colnames(intcovar) <- paste0("intcovar", seq_len(ncol(intcovar)))
  }
  if (is.null(addcovar)) return(intcovar)
  missing_ids <- setdiff(rownames(addcovar), rownames(intcovar))
  if (length(missing_ids)) {
    stop("`intcovar` lacks individuals that are in `addcovar`: ",
         paste(utils::head(missing_ids, 5), collapse = ", "),
         if (length(missing_ids) > 5) ", ...", ".", call. = FALSE)
  }
  new <- setdiff(colnames(intcovar), colnames(addcovar))
  if (!length(new)) return(addcovar)
  cbind(addcovar, intcovar[rownames(addcovar), new, drop = FALSE])
}

# Warn when individuals with identical genotypes (replicates of an inbred
# strain: equal rows of the kinship matrix) differ in `intcovar`; polygenic
# interaction then inflates the interaction test.
warn_split_replicates <- function(K, intcovar) {
  key <- apply(round(K, 8), 1, paste, collapse = ",")
  groups <- split(seq_along(key), key)
  groups <- groups[lengths(groups) > 1]
  split_reps <- vapply(groups, function(i) {
    any(apply(intcovar[i, , drop = FALSE], 2, function(x) length(unique(x)) > 1))
  }, logical(1))
  if (any(split_reps)) {
    warning(sum(split_reps), " group(s) of individuals with identical ",
            "genotypes (replicates of a strain) differ in `intcovar`. The ",
            "model has no genotype-by-covariate random effect, so polygenic ",
            "interaction inflates the interaction test; use perm_blocks by ",
            "strain in scan1comp_perm(), or scan comp_strain_response().",
            call. = FALSE)
  }
  invisible(any(split_reps))
}

# An interaction test needs interactive covariates that vary.
check_test <- function(test, intcovar) {
  if (test == "interaction" && is.null(intcovar)) {
    stop("`test = \"interaction\"` needs `intcovar`.", call. = FALSE)
  }
  if (!is.null(intcovar) &&
      any(apply(intcovar, 2, stats::sd) == 0)) {
    stop("Every column of `intcovar` must vary among the individuals ",
         "scanned.", call. = FALSE)
  }
  invisible(TRUE)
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
# projection onto the genotype columns. With `intcovar`, the genotype
# columns times each interactive covariate join the design; the "full"
# test projects onto all of them, and the "interaction" test takes the
# extra length that the interaction columns add to the additive ones.
scan_markers <- function(prepared, probs, intcovar = NULL, test = "full") {
  n <- dim(probs)[1]
  n_markers <- dim(probs)[3]
  # Probabilities sum to 1 and the intercept is in the null model, so one
  # allele column is dropped. Interactive covariates are in the null model
  # too, so the same column is dropped from each interaction block.
  n_cols <- dim(probs)[2] - 1
  n_int <- if (is.null(intcovar)) 0L else ncol(intcovar)
  geno <- matrix(probs[, -1, , drop = FALSE], n)
  blocks <- list(geno)
  for (k in seq_len(n_int)) blocks[[k + 1]] <- intcovar[, k] * geno
  stat <- numeric(n_markers)
  rank <- integer(n_markers)
  for (trait in prepared) {
    Gr <- lapply(blocks, function(B) {
      Br <- trait$R %*% B
      before <- sqrt(colSums(Br^2))
      Br <- Br - trait$Qc %*% crossprod(trait$Qc, Br)
      # A column that the covariates explain, such as an allele every
      # individual carries, leaves only rounding error; qr() would judge
      # that against its own tiny norm and count it, so zero it first.
      Br[, sqrt(colSums(Br^2)) <= 1e-8 * before] <- 0
      Br
    })
    for (m in seq_len(n_markers)) {
      cols <- (m - 1) * n_cols + seq_len(n_cols)
      X <- do.call(cbind, lapply(Gr, function(B) B[, cols, drop = FALSE]))
      q <- qr(X)
      if (q$rank == 0) next
      ss <- sum(qr.qty(q, trait$y)[seq_len(q$rank)]^2)
      r <- q$rank
      if (test == "interaction") {
        q0 <- qr(Gr[[1]][, cols, drop = FALSE])
        if (q0$rank > 0) {
          ss <- ss - sum(qr.qty(q0, trait$y)[seq_len(q0$rank)]^2)
          r <- r - q0$rank
        }
      }
      stat[m] <- stat[m] + max(ss, 0)
      rank[m] <- r
    }
  }
  df <- rank * length(prepared)
  neglog10p <- ifelse(df > 0, -stats::pchisq(stat, pmax(df, 1),
                                              lower.tail = FALSE,
                                              log.p = TRUE) / log(10), 0)
  names(neglog10p) <- names(df) <- dimnames(probs)[[3]]
  list(neglog10p = neglog10p, df = df, stat = stat)
}
