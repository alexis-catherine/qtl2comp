# Scans of single log-ratios: each part against the rest, each ilr
# coordinate of a basis, or log-ratios chosen in advance.

#' Genome scans of single log-ratios of a composition
#'
#' Scans log-ratios of a composition one at a time, to run alongside the
#' joint test of [scan1comp()]. The joint test spends `(alleles - 1)
#' (D - 1)` degrees of freedom at every marker. That is the right test for
#' a locus that shifts the whole composition. It loses power, though, for a
#' locus that moves a single log-ratio, because the other coordinates then
#' add degrees of freedom but no signal. A scan of that one log-ratio tests
#' it with `alleles - 1` degrees of freedom.
#'
#' `logratios` chooses what to scan:
#' * `"parts"` (the default): each part against the geometric mean of all
#'   the others, `log(x_j / g(rest))`, one scan per part. These are the
#'   centred log-ratios, rescaled. Unlike a scan of each proportion, they
#'   do not share a common denominator that closure forces to move.
#' * `"coords"`: each ilr coordinate of `basis`. With a balance basis from
#'   [compcore::comp_sbp_basis()], each coordinate is a split of the parts
#'   chosen for its meaning, such as myeloid against lymphoid cells.
#' * A character vector of log-ratios, such as
#'   `c("periphery/center+corner", "center/corner")`, parsed by
#'   [compcore::parse_logratios()]: `log(g(numerator) / g(denominator))`.
#' * A numeric matrix of clr weights with one row per part (named after the
#'   parts) and one column per log-ratio. Each column must sum to zero.
#'
#' Each log-ratio is its own trait: a univariate linear mixed model, with
#' its own genetic and residual variances fitted by REML (or ML) on each
#' chromosome under the null, as [qtl2::scan1()] does for a single
#' phenotype. The statistic at each marker is a likelihood-ratio test with
#' the variances held fixed, chi-square with `alleles - 1` degrees of
#' freedom, reported as `-log10 p` as in [scan1comp()].
#'
#' These scans are several tests at every marker, and the log-ratios are
#' correlated, so a genome-wide threshold has to cover all of them at once.
#' [scan1comp_lr_perm()] gives it: the `max` column of its result is the
#' largest `-log10 p` over every log-ratio and the whole genome in each
#' permutation. Choose the log-ratios before looking at the scans; a
#' log-ratio picked because it peaks is not covered by any threshold.
#'
#' Unlike the joint test, scans of `"coords"` depend on the basis, and a
#' locus whose effect lies between coordinates is split over them. Report
#' them as a complement to [scan1comp()], not instead of it.
#'
#' @inheritParams scan1comp
#' @param logratios What to scan: `"parts"`, `"coords"`, a character vector
#'   of log-ratios, or a matrix of clr weights. See Details.
#' @param basis ilr basis for `logratios = "coords"`, from
#'   [compcore::comp_ilr_basis()] or [compcore::comp_sbp_basis()].
#'   Defaults to the pivot basis. Ignored otherwise.
#' @return A matrix with one row per marker and one column of `-log10 p`
#'   per log-ratio, of class `scan1comp` and `scan1`, so that
#'   [qtl2::find_peaks()] and [plot()][plot.scan1comp] (with `lodcolumn`)
#'   work on it; as for [scan1comp()], the values are not LOD scores.
#'   Attributes: `sample_size`, `df` (a matrix of degrees of
#'   freedom by marker and log-ratio), `weights` (the clr weights of each
#'   log-ratio), `logratios` (the log-ratio values used, one column per
#'   log-ratio, for follow-up with [qtl2::scan1coef()] or
#'   [qtl2::est_herit()]), `vc`, the null fit of each log-ratio on each
#'   chromosome, and `converged`, a logical matrix (chromosomes by
#'   log-ratios) of whether each null fit converged.
#' @family scans
#' @export
#' @examples
#' sim <- sim_comp_cross(n = 100, n_chr = 2, seed = 1)
#' # each part against the rest
#' out <- scan1comp_lr(sim$genoprobs, sim$pheno, sim$kinship)
#' qtl2::find_peaks(out, sim$map, threshold = 3)
#' # one balance chosen in advance
#' bal <- scan1comp_lr(sim$genoprobs, sim$pheno, sim$kinship,
#'                     logratios = "CM/Fib+Endo+Immune")
#' plot(bal, sim$map)
scan1comp_lr <- function(genoprobs, pheno, kinship, logratios = "parts",
                         addcovar = NULL, Xcovar = NULL, basis = NULL,
                         reml = TRUE, max_iter = 2000, tol = 1e-8,
                         cores = 1) {
  cores <- check_cores(cores)
  setup <- setup_lr(genoprobs, pheno, kinship, logratios, addcovar, Xcovar,
                    basis, reml, max_iter, tol, cores)
  labels <- colnames(setup$W)
  by_chr <- par_lapply(setup$chrs, function(chr) {
    probs <- setup$genoprobs[[chr]][setup$ids, , , drop = FALSE]
    results <- scan_markers_multi(lapply(setup$fits, function(f)
      f$prepared[[chr]]), probs)
    list(neglog10p = vapply(results, `[[`, numeric(dim(probs)[3]),
                            "neglog10p"),
         df = vapply(results, `[[`, numeric(dim(probs)[3]), "df"),
         markers = dimnames(probs)[[3]])
  }, cores)
  out <- do.call(rbind, lapply(by_chr, function(x)
    matrix(x$neglog10p, ncol = length(labels))))
  df <- do.call(rbind, lapply(by_chr, function(x)
    matrix(x$df, ncol = length(labels))))
  colnames(out) <- colnames(df) <- labels
  rownames(out) <- rownames(df) <- unlist(lapply(by_chr, `[[`, "markers"))
  attr(out, "sample_size") <- stats::setNames(rep(length(setup$ids),
                                                  length(labels)), labels)
  attr(out, "df") <- df
  attr(out, "weights") <- setup$W
  attr(out, "logratios") <- setup$Y
  attr(out, "vc") <- stats::setNames(lapply(setup$fits, `[[`, "vc"), labels)
  attr(out, "converged") <- vapply(setup$fits, function(f)
    vapply(f$vc, `[[`, logical(1), "converged"),
    logical(length(setup$chrs)))
  if (!is.matrix(attr(out, "converged"))) {
    attr(out, "converged") <- matrix(attr(out, "converged"),
                                     nrow = length(setup$chrs))
  }
  dimnames(attr(out, "converged")) <- list(setup$chrs, labels)
  class(out) <- c("scan1comp", "scan1", "matrix")
  out
}

#' Permutation test for scans of single log-ratios
#'
#' Genome-wide thresholds for [scan1comp_lr()] that cover every log-ratio
#' scanned. In each permutation the rows of the genotype probabilities are
#' shuffled once and every log-ratio is scanned with the same shuffle, so
#' the correlation among log-ratios is kept. The null models are fitted
#' once, as in the scan.
#'
#' The result has one column per log-ratio, the genome-wide maximum of that
#' log-ratio alone, and a last column, `max`, the maximum over all of them.
#' Use the `max` threshold when you report every log-ratio scanned: it
#' controls the chance of any false peak across the genome and all the
#' log-ratios together. A per-log-ratio column is the threshold for a
#' single log-ratio chosen before the scan.
#'
#' The notes on related samples, `perm_strata` and `perm_blocks` in
#' [scan1comp_perm()] apply here too.
#'
#' @inheritParams scan1comp_lr
#' @inheritParams scan1comp_perm
#' @return A matrix of class `scan1perm` with `n_perm` rows and one column
#'   per log-ratio plus `max`, so that [qtl2::summary_scan1perm()] gives
#'   thresholds. The seed is in `attr(x, "seed")`.
#' @family scans
#' @export
#' @examples
#' sim <- sim_comp_cross(n = 60, n_chr = 2, seed = 1)
#' perm <- scan1comp_lr_perm(sim$genoprobs, sim$pheno, sim$kinship,
#'                           n_perm = 20, seed = 1)
#' summary(perm, alpha = 0.2)
scan1comp_lr_perm <- function(genoprobs, pheno, kinship, logratios = "parts",
                              addcovar = NULL, Xcovar = NULL, basis = NULL,
                              reml = TRUE, n_perm = 1000,
                              perm_strata = NULL, perm_blocks = NULL,
                              seed = NULL, max_iter = 2000, tol = 1e-8,
                              cores = 1) {
  if (!is.null(perm_strata) && !is.null(perm_blocks)) {
    stop("Give `perm_strata` or `perm_blocks`, not both.", call. = FALSE)
  }
  cores <- check_cores(cores)
  setup <- setup_lr(genoprobs, pheno, kinship, logratios, addcovar, Xcovar,
                    basis, reml, max_iter, tol, cores)
  ids <- setup$ids
  labels <- colnames(setup$W)
  strata <- check_perm_groups(perm_strata, ids, "perm_strata")
  blocks <- check_perm_groups(perm_blocks, ids, "perm_blocks")
  if (is.null(seed)) {
    seed <- withr::with_preserve_seed(sample.int(.Machine$integer.max, 1))
  }
  orders <- withr::with_seed(seed, lapply(seq_len(n_perm), function(p)
    permute_ids(length(ids), strata, blocks)))
  maxima <- par_lapply(orders, function(order) {
    best <- numeric(length(labels))
    for (chr in setup$chrs) {
      probs <- setup$genoprobs[[chr]][ids[order], , , drop = FALSE]
      results <- scan_markers_multi(lapply(setup$fits, function(f)
        f$prepared[[chr]]), probs)
      for (j in seq_along(labels)) {
        best[j] <- max(best[j], results[[j]]$neglog10p)
      }
    }
    best
  }, cores)
  maxima <- matrix(unlist(maxima), ncol = length(labels), byrow = TRUE)
  out <- cbind(maxima, apply(maxima, 1, max))
  colnames(out) <- c(labels, "max")
  attr(out, "seed") <- seed
  class(out) <- c("scan1perm", "matrix")
  out
}

# ---- internal helpers

# Checked inputs, the log-ratio values and weights, and a univariate null
# fit of each log-ratio on each chromosome.
setup_lr <- function(genoprobs, pheno, kinship, logratios, addcovar, Xcovar,
                     basis, reml, max_iter, tol, cores = 1) {
  inputs <- setup_inputs(genoprobs, pheno, kinship, addcovar, Xcovar)
  Y <- inputs$pheno[inputs$ids, , drop = FALSE]
  # comp_ilr() runs compcore's composition checks (negative values and so
  # on); the coordinates themselves are not needed unless scanning them.
  Z <- compcore::comp_ilr(Y, if (identical(logratios, "coords")) basis)
  W <- logratio_matrix(logratios, colnames(Y), attr(Z, "basis"))
  L <- log(Y) %*% W
  colnames(L) <- colnames(W)
  check_lr_variation(L, inputs$C_auto)
  fits <- lapply(colnames(L), function(lab) {
    null_fits(L[, lab, drop = FALSE], inputs, reml, max_iter, tol,
              what = paste0("`", lab, "`"), cores = cores)
  })
  c(inputs[c("genoprobs", "chrs", "ids")], list(W = W, Y = L, fits = fits))
}

# Clr weights, one column per log-ratio, named by log-ratio.
logratio_matrix <- function(logratios, parts, basis) {
  if (is.character(logratios) && identical(logratios, "parts")) {
    W <- vapply(parts, function(p) {
      w <- stats::setNames(rep(-1 / (length(parts) - 1), length(parts)),
                           parts)
      w[p] <- 1
      w
    }, numeric(length(parts)))
    colnames(W) <- paste0(parts, "/rest")
    return(W)
  }
  if (is.character(logratios) && identical(logratios, "coords")) {
    W <- unclass(basis)
    attributes(W) <- list(dim = dim(basis), dimnames = list(parts, NULL))
    colnames(W) <- gsub(" ", "", compcore::contrast_labels(W))
    if (anyDuplicated(colnames(W))) colnames(W) <- colnames(basis)
    return(W)
  }
  if (is.character(logratios)) {
    return(compcore::parse_logratios(logratios, parts))
  }
  if (is.numeric(logratios) && is.matrix(logratios)) {
    if (is.null(rownames(logratios)) ||
        !setequal(rownames(logratios), parts) ||
        anyDuplicated(rownames(logratios))) {
      stop("A weight matrix in `logratios` needs one row per part, named ",
           "after the parts: ", paste(parts, collapse = ", "), ".",
           call. = FALSE)
    }
    W <- logratios[parts, , drop = FALSE]
    if (any(!is.finite(W))) {
      stop("The weights in `logratios` must be finite.", call. = FALSE)
    }
    if (any(abs(colSums(W)) > 1e-8 * pmax(colSums(abs(W)), 1)) ||
        any(colSums(abs(W)) == 0)) {
      stop("Each column of weights in `logratios` must be nonzero and sum ",
           "to zero, so that it is a log-ratio.", call. = FALSE)
    }
    if (is.null(colnames(W))) colnames(W) <- paste0("lr", seq_len(ncol(W)))
    if (anyDuplicated(colnames(W))) {
      stop("The columns of `logratios` need distinct names.", call. = FALSE)
    }
    return(W)
  }
  stop('`logratios` must be "parts", "coords", a character vector of ',
       'log-ratios such as "a/b+c", or a matrix of clr weights.',
       call. = FALSE)
}

# Stop when a log-ratio does not vary once the covariates are taken out.
check_lr_variation <- function(L, C) {
  R <- qr.resid(qr(C), L)
  ss <- colSums(R^2)
  flat <- ss <= 1e-10 * pmax(colSums(L^2), 1)
  if (any(flat)) {
    stop("These log-ratios do not vary (after covariates): ",
         paste(colnames(L)[flat], collapse = ", "), ".", call. = FALSE)
  }
  invisible(TRUE)
}
