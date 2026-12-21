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
#' With `intcovar`, the scan adds QTL-by-covariate terms (the genotype
#' columns times each interactive covariate), as in [qtl2::scan1()]. `G`
#' and `E` are still fitted once under the null and shared by all
#' individuals, so the test assumes the same residual covariance in every
#' group. When a group, such as a high-fat diet, changes the variance of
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
#' The X chromosome is scanned whenever `genoprobs` includes it. To keep
#' to the autosomes, as is usual alongside univariate qtl2 scans, drop it
#' first, for example `genoprobs[, setdiff(names(genoprobs), "X")]`. On
#' the X chromosome, give `Xcovar` from [qtl2::get_x_covar()]; its columns
#' are added to the covariates for X only, and the null model is
#' refitted with them, as in [qtl2::scan1()]. Use genotype probabilities
#' (or allele probabilities from [qtl2::genoprob_to_alleleprob()]) as for
#' the autosomes; columns that are not identifiable are dropped from the
#' test, and the degrees of freedom follow.
#'
#' @section Which null fit: With LOCO kinship, `G` and `E` are refitted on
#'   every chromosome under that chromosome's LOCO matrix, as
#'   [qtl2::scan1()] refits the variance components for each chromosome.
#'   Some implementations fit `G` and `E` once with the
#'   whole-genome kinship and keep them while scanning each chromosome with
#'   its LOCO matrix. That shortcut mixes two kinship matrices, and in
#'   recombinant inbred panels such as the BXD, where one chromosome's
#'   share of the kinship is large, it raised `-log10 p` by up to 0.7 at
#'   a peak. The per-chromosome refit here is the consistent choice, and
#'   [scan1comp_perm()] reuses the same fits, so thresholds and scans
#'   match. Expect some loci from a fit-once scan to fall just under the
#'   threshold. LOCO kinship itself matters in inbred panels: with one
#'   whole-genome kinship, the chromosome carrying a QTL is partly
#'   explained by the kinship and its peak shrinks.
#'
#' @section REML or ML: `reml = TRUE` (the default) fits `G` and `E` by
#'   restricted maximum likelihood, as [qtl2::scan1()] and
#'   [qtl2::est_herit()] do. ML estimates of `G` and `E` are biased
#'   downward by the covariates, and the bias grows with the number of
#'   covariates relative to the number of individuals. The test at each
#'   marker is the same likelihood-ratio statistic either way; only the
#'   `G` and `E` it is computed under change. In practice REML gives
#'   slightly lower `-log10 p` (about 0.05 on average and 0.15 at a peak in
#'   58 CC strains), but [scan1comp_perm()] thresholds move by about as
#'   much, so calls rarely change. Use the same `reml` for scans and
#'   permutations. For heritability, where the choice changes the estimate
#'   more, see [est_comp_vc()].
#'
#' @section Convergence: The EM fit of the null model stops when the
#'   relative change in log-likelihood falls below `tol`, or after
#'   `max_iter` iterations. A fit that stops at `max_iter` gives a warning
#'   that reports its last relative change; the scan goes on with the last
#'   iterate. The `converged` attribute of the result records the status of
#'   each chromosome, and `attr(x, "vc")[[chr]]$rel_change` the last change.
#'   A change within a few times `tol` makes no visible difference; if it
#'   is much larger, raise `max_iter`.
#'
#' @section Speed: The null model is fitted once per chromosome (once in
#'   all with a single kinship matrix). The test at every marker is then a
#'   few matrix products shared across markers, so scans and permutations
#'   are dominated by multiplying genotype probabilities by the kinship
#'   eigenvectors. An optimised BLAS (OpenBLAS, Apple Accelerate or MKL)
#'   makes that several times faster than R's reference BLAS. `cores`
#'   spreads the chromosomes over several processes; set the BLAS to one
#'   thread when you do (for OpenBLAS, `OPENBLAS_NUM_THREADS=1`).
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
#' @param cores Number of cores to run chromosomes on; 0 means all. Uses
#'   forked processes on Linux and macOS and a socket cluster on Windows.
#'   Results do not depend on it.
#' @return A matrix with one row per marker and one column, `-log10 p`, of
#'   class `scan1comp` and `scan1`, so that [qtl2::find_peaks()] and
#'   [plot()][plot.scan1comp] work on it. `find_peaks()` still calls the
#'   values `lod`, and its `drop` and `prob` intervals treat them as LOD,
#'   so read those intervals as rough. Attributes: `sample_size`, `df`
#'   (degrees of freedom by marker), `basis`, `vc` (the null fit for each
#'   chromosome) and `converged` (a logical vector named by chromosome:
#'   whether each null fit converged); with `intcovar`, also `intcovar`
#'   (its column names) and `test`.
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
                      reml = TRUE, max_iter = 2000, tol = 1e-8, cores = 1) {
  test <- match.arg(test)
  cores <- check_cores(cores)
  setup <- setup_scan(genoprobs, pheno, kinship, addcovar, basis, reml,
                      Xcovar, max_iter, tol, cores, intcovar)
  check_test(test, setup$intcovar)
  results <- par_lapply(setup$chrs, function(chr) {
    probs <- setup$genoprobs[[chr]][setup$ids, , , drop = FALSE]
    scan_markers(setup$prepared[[chr]], probs, setup$intcovar, test)
  }, cores)
  neglog10p <- lapply(results, `[[`, "neglog10p")
  out <- matrix(unlist(neglog10p), ncol = 1,
                dimnames = list(unlist(lapply(neglog10p, names)), "pheno"))
  attr(out, "sample_size") <- c(pheno = length(setup$ids))
  attr(out, "df") <- unlist(lapply(results, `[[`, "df"))
  attr(out, "basis") <- setup$basis
  attr(out, "vc") <- setup$vc
  attr(out, "converged") <- vapply(setup$vc, `[[`, logical(1), "converged")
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
#' @param col Line colour. Defaults to dark grey, so the joint test never
#'   shares a colour with a part or a founder in figures that also show those.
#' @param ylab Axis label.
#' @param ... Passed to [qtl2::plot_scan1()], for example `bgcolor` for the
#'   panel background (qtl2's default is `"gray90"`; use `"white"` for a plain
#'   background) and `xlab`. Positions are in the units of `map`, so label
#'   the axis with them, such as `xlab = "Chr 1 position (Mb)"` for a
#'   physical map.
#' @return Nothing; draws a plot.
#' @family scans
#' @export
plot.scan1comp <- function(x, map, col = "#333333",
                           ylab = expression(-log[10]~italic(p)), ...) {
  qtl2::plot_scan1(x, map, col = col, ylab = ylab, ...)
}

# ---- internal helpers

# Everything a scan needs before looping over markers: checked inputs, the
# ilr coordinates, and the null fit and rotated data for each chromosome.
# On the X chromosome, `Xcovar` joins the covariates, as in qtl2::scan1().
setup_scan <- function(genoprobs, pheno, kinship, addcovar, basis, reml,
                       Xcovar, max_iter, tol, cores = 1, intcovar = NULL) {
  intcovar <- check_covar(intcovar, "intcovar")
  addcovar <- add_intcovar(check_covar(addcovar), intcovar)
  inputs <- setup_inputs(genoprobs, pheno, kinship, addcovar, Xcovar)
  Z <- compcore::comp_ilr(inputs$pheno[inputs$ids, , drop = FALSE], basis)
  basis <- attr(Z, "basis")
  Z <- unclass(Z)
  attr(Z, "basis") <- NULL
  check_z_rank(Z, inputs$C_auto, basis)
  fits <- null_fits(Z, inputs, reml, max_iter, tol, cores = cores)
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
    any(apply(intcovar[i, , drop = FALSE], 2,
              function(x) length(unique(x)) > 1))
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
# warning when a fit does not converge. The fits run on `cores` cores.
null_fits <- function(Z, inputs, reml, max_iter, tol, what = NULL,
                      cores = 1) {
  chrs <- inputs$chrs
  kind <- ifelse(inputs$is_x[chrs], "X", "A")
  # With one kinship matrix, the first chromosome of each kind is fitted
  # and the others share its fit.
  source <- if (inputs$single_kinship) {
    chrs[match(kind, kind)]
  } else {
    chrs
  }
  names(source) <- chrs
  covariates <- lapply(stats::setNames(chrs, chrs), function(chr)
    if (inputs$is_x[[chr]]) inputs$C_x else inputs$C_auto)
  to_fit <- unique(source)
  ids <- inputs$ids
  fitted <- par_lapply(to_fit, function(chr) {
    C <- covariates[[chr]]
    eig <- eigen_kinship(inputs$kinship[[chr]][ids, ids])
    fit <- fit_null(Z, C, eig, reml, max_iter, tol)
    list(vc = fit[c("G", "E", "loglik", "n_iter", "converged", "rel_change",
                    "reml")],
         prepared = prepare_rotation(Z, C, eig, fit$G, fit$E))
  }, cores)
  names(fitted) <- to_fit
  for (chr in to_fit) {
    vc <- fitted[[chr]]$vc
    if (!vc$converged) {
      warning("The null model ", if (!is.null(what)) paste0("of ", what, " "),
              "for chromosome ", chr, " did not converge in ", max_iter,
              " iterations; the relative change in log-likelihood at the ",
              "last iteration was ", signif(vc$rel_change, 2), " (`tol` is ",
              tol, "). The last iterate is used. If that change is much ",
              "larger than `tol`, rerun with a larger `max_iter`.",
              call. = FALSE)
    }
  }
  list(covariates = covariates,
       vc = lapply(source, function(chr) fitted[[chr]]$vc),
       prepared = lapply(source, function(chr) fitted[[chr]]$prepared))
}

# Rotate individuals by the kinship eigenvectors and traits by the
# simultaneous diagonalisation of G and E, weight each transformed trait by
# its inverse standard deviation, and project out the covariates. The
# kinship rotation `Ut` is shared by every transformed trait, so genotypes
# are rotated once per chromosome; each trait keeps its weights `w`.
prepare_rotation <- function(Z, C, eig, G, E) {
  rot <- diagonalise(G, E)
  Zt <- crossprod(eig$U, Z) %*% t(rot$T)
  Cr <- crossprod(eig$U, C)
  traits <- vector("list", length(rot$lambda))
  for (j in seq_along(rot$lambda)) {
    w <- 1 / sqrt(eig$d * rot$lambda[j] + 1)
    Qc <- qr.Q(qr(w * Cr))
    y <- w * Zt[, j]
    traits[[j]] <- list(w = w, Qc = Qc,
                        y = drop(y - Qc %*% crossprod(Qc, y)))
  }
  list(Ut = t(eig$U), traits = traits)
}

# -log10 p at every marker of one chromosome. The transformed traits are
# independent with unit variance after weighting, so the likelihood-ratio
# statistic is the sum over traits of the squared length of each trait's
# projection onto the genotype columns.
#
# With `intcovar`, each marker's genotype columns are followed by those
# columns times each interactive covariate (the covariates are in the null
# model, so the same allele column is dropped from every block). The "full"
# test projects onto all of them; the "interaction" test takes the extra
# length that the interaction columns add to the additive ones.
scan_markers <- function(prepared, probs, intcovar = NULL, test = "full") {
  if (is.null(intcovar)) return(scan_markers_multi(list(prepared), probs)[[1]])
  d <- dim(probs)
  geno <- probs[, -1, , drop = FALSE]
  blocks <- c(list(geno), lapply(seq_len(ncol(intcovar)),
                                 function(k) intcovar[, k] * geno))
  # Stack the blocks along the allele dimension, so each marker's columns
  # stay together; a dummy first column stands for the one that
  # scan_markers_multi() drops.
  full <- array(0, c(d[1], 1 + (d[2] - 1) * length(blocks), d[3]),
                list(dimnames(probs)[[1]], NULL, dimnames(probs)[[3]]))
  for (k in seq_along(blocks)) {
    full[, 1 + (k - 1) * (d[2] - 1) + seq_len(d[2] - 1), ] <- blocks[[k]]
  }
  res <- scan_markers_multi(list(prepared), full)[[1]]
  if (test == "full") return(res)
  add <- scan_markers_multi(list(prepared), probs)[[1]]
  stat <- pmax(res$stat - add$stat, 0)
  df <- res$df - add$df
  neglog10p <- ifelse(df > 0, -stats::pchisq(stat, pmax(df, 1),
                                              lower.tail = FALSE,
                                              log.p = TRUE) / log(10), 0)
  names(neglog10p) <- names(df) <- names(stat) <- dimnames(probs)[[3]]
  list(neglog10p = neglog10p, df = df, stat = stat)
}

# scan_markers() for several null fits that share the kinship rotation,
# such as the log-ratios of scan1comp_lr() on one chromosome: genotypes are
# rotated once for all of them. Markers go in blocks to bound memory.
scan_markers_multi <- function(prepared_list, probs) {
  n <- dim(probs)[1]
  n_markers <- dim(probs)[3]
  # Probabilities sum to 1 and the intercept is in the null model, so one
  # allele column is dropped.
  n_cols <- dim(probs)[2] - 1
  Ut <- prepared_list[[1]]$Ut
  traits <- unlist(lapply(prepared_list, `[[`, "traits"), recursive = FALSE)
  owner <- rep(seq_along(prepared_list),
               vapply(prepared_list, function(x) length(x$traits), 1L))
  stat <- matrix(0, n_markers, length(prepared_list))
  rank <- matrix(0L, n_markers, length(prepared_list))
  block <- max(1L, floor(2e6 / (n * max(n_cols, 1))))
  for (first in seq(1, n_markers, by = block)) {
    idx <- first:min(n_markers, first + block - 1)
    geno <- matrix(probs[, -1, idx, drop = FALSE], n)
    res <- project_markers(Ut %*% geno, traits, n_cols)
    for (t in seq_along(traits)) {
      stat[idx, owner[t]] <- stat[idx, owner[t]] + res$ss[, t]
      rank[idx, owner[t]] <- res$rank[, t]
    }
  }
  lapply(seq_along(prepared_list), function(i) {
    df <- rank[, i] * length(prepared_list[[i]]$traits)
    st <- stat[, i]
    neglog10p <- ifelse(df > 0, -stats::pchisq(st, pmax(df, 1),
                                                lower.tail = FALSE,
                                                log.p = TRUE) / log(10), 0)
    names(neglog10p) <- names(df) <- names(st) <- dimnames(probs)[[3]]
    list(neglog10p = neglog10p, df = df, stat = st)
  })
}

# For every marker and transformed trait: the squared length of the
# projection of the trait onto the marker's genotype columns, after the
# covariates, and the rank of those columns. `Ug` holds the genotypes
# rotated by the kinship eigenvectors, `n_cols` columns per marker; each
# trait weights them by its own `w` and projects out its own covariates.
#
# Rather than one qr() per marker, this forms every marker's small
# cross-product matrix A = G'G and vector b = G'y at once (the products of
# genotype columns are shared by all traits, and the weighting is a matrix
# product) and solves A by a Cholesky factorisation run on all markers
# together. Where a genotype column is nearly explained by the covariates
# or by the other columns, cross-products lose too much precision, so those
# markers are redone with qr(), whose rule for dropping columns this
# follows.
project_markers <- function(Ug, traits, n_cols) {
  n <- nrow(Ug)
  n_markers <- ncol(Ug) / n_cols
  n_traits <- length(traits)
  cols <- lapply(seq_len(n_cols), function(a)
    seq(a, by = n_cols, length.out = n_markers))
  W <- vapply(traits, `[[`, numeric(n), "w")
  W <- matrix(W, n)
  Wy <- matrix(vapply(traits, function(tr) tr$w * tr$y, numeric(n)), n)
  b <- crossprod(Ug, Wy)
  # The covariate part of each trait's cross-products: H = Qc' (w * Ug).
  H <- lapply(traits, function(tr) crossprod(tr$Qc * tr$w, Ug))
  A <- before <- vector("list", n_cols)
  for (a in seq_len(n_cols)) {
    A[[a]] <- vector("list", n_cols)
    for (c in seq(a, n_cols)) {
      Aac <- crossprod(W^2, Ug[, cols[[a]], drop = FALSE] *
                         Ug[, cols[[c]], drop = FALSE])
      if (c == a) before[[a]] <- Aac
      for (t in seq_len(n_traits)) {
        Aac[t, ] <- Aac[t, ] - colSums(H[[t]][, cols[[a]], drop = FALSE] *
                                         H[[t]][, cols[[c]], drop = FALSE])
      }
      A[[a]][[c]] <- Aac
    }
  }
  ss <- matrix(0, n_markers, n_traits)
  rank <- matrix(0L, n_markers, n_traits)
  for (t in seq_len(n_traits)) {
    L <- rep(list(vector("list", n_cols)), n_cols)
    z <- vector("list", n_cols)
    redo <- logical(n_markers)
    r <- integer(n_markers)
    s <- numeric(n_markers)
    for (j in seq_len(n_cols)) {
      Ajj <- A[[j]][[j]][t, ]
      d <- Ajj
      bj <- b[cols[[j]], t]
      for (k in seq_len(j - 1)) {
        d <- d - L[[j]][[k]]^2
        bj <- bj - L[[j]][[k]] * z[[k]]
      }
      # Near the qr() cut-offs (1e-8 of the norm before the covariates,
      # 1e-7 of the norm after them), redo with qr().
      redo <- redo | Ajj < 1e-8 * before[[j]][t, ] | d < 1e-6 * Ajj
      keep <- !redo & d > 0
      Ljj <- sqrt(ifelse(keep, d, 1))
      z[[j]] <- ifelse(keep, bj / Ljj, 0)
      s <- s + z[[j]]^2
      r <- r + keep
      for (i in seq(j + 1, length.out = n_cols - j)) {
        x <- A[[j]][[i]][t, ]
        for (k in seq_len(j - 1)) x <- x - L[[i]][[k]] * L[[j]][[k]]
        L[[i]][[j]] <- ifelse(keep, x / Ljj, 0)
      }
    }
    for (m in which(redo)) {
      exact <- project_qr(Ug[, (m - 1) * n_cols + seq_len(n_cols),
                             drop = FALSE], traits[[t]])
      s[m] <- exact$ss
      r[m] <- exact$rank
    }
    ss[, t] <- s
    rank[, t] <- r
  }
  list(ss = ss, rank = rank)
}

# The same for one marker, with qr().
project_qr <- function(Ug, trait) {
  Gr <- trait$w * Ug
  before <- sqrt(colSums(Gr^2))
  Gr <- Gr - trait$Qc %*% crossprod(trait$Qc, Gr)
  # A column that the covariates explain, such as an allele every
  # individual carries, leaves only rounding error; qr() would judge that
  # against its own tiny norm and count it, so zero it first.
  Gr[, sqrt(colSums(Gr^2)) <= 1e-8 * before] <- 0
  q <- qr(Gr)
  if (q$rank == 0) return(list(ss = 0, rank = 0L))
  list(ss = sum(qr.qty(q, trait$y)[seq_len(q$rank)]^2), rank = q$rank)
}
