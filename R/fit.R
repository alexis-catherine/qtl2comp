# Null model: Z = C B + u + e, with u ~ N(0, 2K (x) G) and e ~ N(0, I (x) E),
# for the n x k matrix Z of ilr coordinates. G and E are unstructured
# k x k genetic and residual covariance matrices, fitted by maximum
# likelihood with an EM algorithm on the eigen-rotated data.

#' Fit genetic and residual covariance matrices of a composition
#'
#' Fits the multivariate linear mixed model `Z = C B + u + e` to the ilr
#' coordinates `Z` of a composition, with `u ~ N(0, 2K (x) G)` and
#' `e ~ N(0, I (x) E)`, where `K` is the kinship matrix and `G` and `E` are
#' unstructured covariance matrices among the coordinates. Fitted by
#' restricted maximum likelihood (REML, the default) or maximum likelihood
#' with an EM algorithm. This is the null model that [scan1comp()] fits on
#' each chromosome.
#'
#' Because `G` and `E` are unstructured, the fit is equivariant: under
#' another basis the estimates are `Q' G Q` and `Q' E Q`, and the
#' log-likelihood is unchanged. Basis-free summaries such as the
#' heritability of each pairwise log-ratio follow from
#' [compcore::variation_matrix()].
#'
#' As in [qtl2::est_herit()], the genetic covariance is `2K (x) G`: qtl2's
#' kinship is a coancestry, and twice it is the additive relationship
#' matrix. With two parts, `G / (G + E)` is the heritability
#' `qtl2::est_herit()` gives for the single log-ratio.
#'
#' @section REML or ML: ML estimates of `G` and `E` are biased downward by
#'   the fixed effects, because ML does not count the degrees of freedom the
#'   covariates use. The bias grows with the number of covariates relative
#'   to the number of individuals, as with DO generation or batch. REML
#'   removes it, as in [qtl2::est_herit()], and is the default. The two
#'   can differ noticeably for heritability: in about 185 DO mice with
#'   several covariates, `h2_trace` was 0.18 by ML
#'   and 0.22 by REML for the same data. When comparing with ML estimates
#'   from other software, or when the analysis plan fixes one, set `reml`
#'   to match, and consider reporting both.
#'
#' @section Heritability summaries: `G` is per unit of `2K`, so the
#'   genetic covariance among the individuals measured is `G` times the
#'   mean of `diag(2K)` minus the mean of the off-diagonal of `2K`.
#'   Relatedness that all individuals share moves them together, so it adds
#'   no variance among them. The factor depends on the population: about 1
#'   in BXD strains, 1.75 in the CC, 0.9 in the DO and 0.4 to 0.5 in an F2.
#'   [summary()][summary.comp_vc] applies that scaling by default and
#'   returns the trace heritability `h2_trace`, its range over
#'   log-contrasts, the leading genetic direction g_max, and pairwise log-ratio
#'   heritabilities and genetic correlations, from
#'   [compcore::comp_vc_summary()].
#'
#' @param pheno Matrix of proportions, one row per individual (ids as row
#'   names) and one column per part. Rows are closed to sum to 1. Zeros are
#'   an error: replace them first with [compcore::comp_replace_zeros()].
#' @param kinship Kinship matrix, as from [qtl2::calc_kinship()].
#' @param addcovar Optional numeric matrix of additive covariates with ids
#'   as row names. An intercept is always included.
#' @param basis ilr basis from [compcore::comp_ilr_basis()] or
#'   [compcore::comp_sbp_basis()]. Defaults to the pivot basis.
#' @param reml If `TRUE` (default), fit by REML; otherwise by ML.
#' @param max_iter,tol Maximum EM iterations, and the relative change in
#'   log-likelihood that counts as converged.
#' @references
#' Varadhan R, Roland C (2008). Simple and globally convergent methods for
#' accelerating the convergence of any EM algorithm. Scandinavian Journal
#' of Statistics 35:335-353. \doi{10.1111/j.1467-9469.2007.00585.x}
#' @return An object of class `comp_vc`: a list with `G`, `E` (ilr scale),
#'   `B` (fixed effects), `loglik` (restricted with REML), `n_iter`,
#'   `converged`, `rel_change` (the relative change in log-likelihood at
#'   the last iteration, to compare with `tol`), `reml`, `basis`, `ids`,
#'   `fitted` (the fixed-effect prediction of each individual on the ilr
#'   scale), `kinship_scale` (the mean of `diag(2K)`) and `kinship_shared`
#'   (the mean of the off-diagonal of `2K`).
#' @family scans
#' @export
#' @examples
#' sim <- sim_comp_cross(n = 80, n_chr = 1, seed = 1)
#' vc <- est_comp_vc(sim$pheno, sim$kinship[["1"]])
#' vc
#' # heritability of every pairwise log-ratio
#' compcore::variation_matrix(vc$G, vc$basis) /
#'   compcore::variation_matrix(vc$G + vc$E, vc$basis)
est_comp_vc <- function(pheno, kinship, addcovar = NULL, basis = NULL,
                        reml = TRUE, max_iter = 2000, tol = 1e-8) {
  pheno <- check_pheno(pheno)
  if (!is.matrix(kinship)) {
    stop("`kinship` must be a single matrix here.", call. = FALSE)
  }
  addcovar <- check_covar(addcovar)
  ids <- check_ids(pheno, list(rownames(kinship)), addcovar)
  Z <- compcore::comp_ilr(pheno[ids, , drop = FALSE], basis)
  basis <- attr(Z, "basis")
  C <- covariate_matrix(addcovar, ids)
  check_z_rank(unclass(Z), C, basis)
  fit <- fit_null(unclass(Z), C, eigen_kinship(kinship[ids, ids]), reml,
                  max_iter, tol)
  fit$basis <- basis
  fit$ids <- ids
  fit$fitted <- C %*% fit$B
  A <- 2 * kinship[ids, ids]
  fit$kinship_scale <- mean(diag(A))
  # Relatedness that all individuals share, which adds no variance among them.
  fit$kinship_shared <- mean(A[upper.tri(A)])
  
  class(fit) <- "comp_vc"
  fit
}

#' Heritability summaries of a composition
#'
#' Summaries of the genetic and residual covariance from [est_comp_vc()]:
#' the trace heritability `h2_trace`, its range over log-contrasts, the
#' leading genetic direction g_max, and the heritability of every pairwise
#' log-ratio with the genetic correlations among them. See
#' [compcore::comp_vc_summary()] for each summary.
#'
#' `h2_trace` is `tr(G) / tr(G + E)`. The trace of an ilr-scale covariance
#' is the sum of the clr variances, the total variance of the composition,
#' so `h2_trace` is the share of that total that is genetic: one number
#' for the whole composition, not the heritability of any one log-ratio.
#' It does not depend on the ilr basis and always lies between `h2_min`
#' and `h2_max`, the lowest and highest heritability of any log-contrast.
#'
#' `G` is per unit of `2K`. By default it is first multiplied by the mean
#' of `diag(2K)` minus the mean of the off-diagonal of `2K`
#' (`object$kinship_scale - object$kinship_shared`), which puts it on the
#' scale of the genetic variance among the individuals measured.
#' Heritabilities are then the share of the variance in the sample that is
#' genetic. The off-diagonal matters because qtl2's kinship is well above
#' zero even between unrelated mice, which share founder alleles by chance.
#' The factor is about 1 in BXD strains, 1.75 in the CC, 0.9 in the DO and
#' 0.4 to 0.5 in an F2.
#'
#' With `subtract_shared = FALSE`, `G` is multiplied by the mean of
#' `diag(2K)` alone, as this function did before the option was added: 2 in
#' inbred strains and about 1 in outbred mice. This counts the relatedness
#' that all individuals share as variance among them, so it overstates the
#' genetic share of the variance in the sample. Use it to reproduce
#' earlier results.
#'
#' With `sample_scale = FALSE`, `G` is used as fitted, and the
#' heritability of a log-ratio is `G / (G + E)`, as in `print()` and in
#' [qtl2::est_herit()] for a single trait.
#'
#' @param object Output of [est_comp_vc()].
#' @param sample_scale If `TRUE` (default), put `G` on the scale of the
#'   sample first; see Details.
#' @param proportions If `TRUE`, add heritabilities and genetic
#'   correlations of the proportions, by [compcore::comp_to_proportion()]
#'   over the fitted means of the individuals.
#' @param subtract_shared If `TRUE` (default), leave out the relatedness
#'   that all individuals share when scaling `G`. `FALSE` gives the scaling
#'   used before this option was added. Ignored with `sample_scale = FALSE`.
#' @param ... Passed to [compcore::comp_vc_summary()], such as `n_mc`,
#'   `seed` or `gmax_ref`.
#' @return A named numeric vector: `h2_trace` (trace heritability, the
#'   genetic share of the total variance of the composition), `h2_min`, `h2_max`, `gmax_share`, `gmax[part]`,
#'   `h2_logratio[a/b]`, `rG_logratio[a/b ~ c/d]` and, with `proportions`,
#'   `h2_prop[part]` and `rG_prop[a/b]`.
#' @family scans
#' @export
#' @examples
#' sim <- sim_comp_cross(n = 80, n_chr = 1, seed = 1)
#' vc <- est_comp_vc(sim$pheno, sim$kinship[["1"]])
#' s <- summary(vc)
#' s[c("h2_trace", "h2_min", "h2_max")]
#' # as fitted, per unit of 2K
#' summary(vc, sample_scale = FALSE)["h2_trace"]
summary.comp_vc <- function(object, sample_scale = TRUE,
                            proportions = FALSE, subtract_shared = TRUE,
                            ...) {
  scale <- 1
  if (sample_scale) {
    scale <- object$kinship_scale
    if (subtract_shared) scale <- scale - object$kinship_shared
  }
  if (length(scale) == 0) {
    stop("`object` lacks the kinship scale; refit it with this version of ",
         "est_comp_vc().", call. = FALSE)
  }
  compcore::comp_vc_summary(object$G * scale, object$E, object$basis,
                            mu = if (proportions) object$fitted, ...)
}

#' @export
print.comp_vc <- function(x, ...) {
  cat("Genetic and residual covariance of", ncol(x$G) + 1, "parts,",
      length(x$ids), "individuals;", if (x$reml) "REML" else "ML",
      "log-likelihood", round(x$loglik, 2),
      "after", x$n_iter, "EM iterations",
      if (!x$converged) paste0("(not converged; last relative change ",
                               signif(x$rel_change, 2), ")"), "\n")
  Tg <- compcore::variation_matrix(x$G, x$basis)
  Tp <- compcore::variation_matrix(x$G + x$E, x$basis)
  pr <- which(upper.tri(Tg), arr.ind = TRUE)
  h2 <- Tg[pr] / Tp[pr]
  names(h2) <- paste0(rownames(Tg)[pr[, 1]], "/", colnames(Tg)[pr[, 2]])
  cat("Heritability of pairwise log-ratios, G / (G + E) as in ",
      "qtl2::est_herit() (summary() rescales G to the sample):\n", sep = "")
  print(round(h2, 3))
  invisible(x)
}

# ---- internal helpers

# Intercept plus covariates for the individuals in `ids`, dropping
# covariate columns that are constant there or that are linear combinations
# of the intercept and earlier columns, such as one 0/1 column per sex.
covariate_matrix <- function(addcovar, ids, arg = "addcovar") {
  C <- matrix(1, length(ids), 1, dimnames = list(ids, "intercept"))
  if (is.null(addcovar)) return(C)
  X <- addcovar[ids, , drop = FALSE]
  if (is.null(colnames(X))) colnames(X) <- paste0("covar", seq_len(ncol(X)))
  X <- X[, apply(X, 2, stats::sd) > 0, drop = FALSE]
  drop_dependent(cbind(C, X), arg)
}

# Drop covariate columns that are linear combinations of earlier ones, as
# when Xcovar repeats sex from addcovar. With `arg`, a message names them.
drop_dependent <- function(C, arg = NULL) {
  q <- qr(C)
  keep <- sort(q$pivot[seq_len(q$rank)])
  dropped <- setdiff(seq_len(ncol(C)), keep)
  if (length(dropped) && !is.null(arg) && !is.null(colnames(C))) {
    message("Dropping column(s) of `", arg, "` that are linear ",
            "combinations of the intercept or of other columns: ",
            paste(colnames(C)[dropped], collapse = ", "), ".")
  }
  C[, keep, drop = FALSE]
}

# Stop when some log-ratio does not vary once the covariates are taken out,
# as when every individual has the same composition or two parts are in a
# fixed ratio. The likelihood then has no maximum and the fit would be
# meaningless.
check_z_rank <- function(Z, C, basis) {
  S <- crossprod(qr.resid(qr(C), Z))
  ev <- eigen((S + t(S)) / 2, symmetric = TRUE, only.values = TRUE)$values
  if (min(ev) > 1e-10 * max(ev)) return(invisible(TRUE))
  # Compare with the size of Z itself: rounding leaves tiny variation even
  # when every row is the same.
  if (max(ev) <= 1e-10 * max(sum(Z^2), 1)) {
    stop("Every individual has the same composition (after covariates), ",
         "so there is no variation to fit.", call. = FALSE)
  }
  Tv <- compcore::variation_matrix(S, basis)
  pr <- which(upper.tri(Tv) & Tv <= 1e-10 * max(Tv), arr.ind = TRUE)
  what <- if (nrow(pr)) {
    paste0("these log-ratios do not vary: ",
           paste(rownames(Tv)[pr[, 1]], colnames(Tv)[pr[, 2]], sep = "/",
                 collapse = ", "))
  } else {
    "some log-ratio contrast does not vary"
  }
  stop("The composition has no variation in some direction (after ",
       "covariates): ", what, ". Drop or merge those parts, or check for ",
       "fewer individuals than parts plus covariates.", call. = FALSE)
}

# Eigen-decomposition of twice the kinship matrix, the rotation that makes
# individuals independent: U'u ~ N(0, diag(d) (x) G). qtl2's kinship is a
# probability of sharing an allele (a coancestry); twice it is the additive
# relationship matrix, which qtl2::est_herit() and qtl2::scan1() use too.
eigen_kinship <- function(K) {
  if (!is.numeric(K) || any(!is.finite(K))) {
    stop("`kinship` contains missing or infinite values.", call. = FALSE)
  }
  if (!isSymmetric(unname(K), tol = 1e-8)) {
    stop("`kinship` is not symmetric.", call. = FALSE)
  }
  if (all(K == 0)) {
    stop("`kinship` is all zero.", call. = FALSE)
  }
  e <- eigen(2 * K, symmetric = TRUE)
  if (min(e$values) < -1e-6 * max(abs(e$values))) {
    warning("`kinship` is not positive semi-definite (smallest eigenvalue ",
            signif(min(e$values) / 2, 3), "); negative eigenvalues are set ",
            "to 0.", call. = FALSE)
  }
  list(U = e$vectors, d = pmax(e$values, 0))
}

inverse_sqrt <- function(M) {
  e <- eigen((M + t(M)) / 2, symmetric = TRUE)
  e$vectors %*% diag(1 / sqrt(pmax(e$values, 1e-10)), nrow(M)) %*%
    t(e$vectors)
}

# Simultaneous diagonalisation: T E T' = I and T G T' = diag(lambda). After
# rotating individuals by U and traits by T, every value is independent
# with variance d_i lambda_k + 1.
diagonalise <- function(G, E) {
  E_isqrt <- inverse_sqrt(E)
  e <- eigen(E_isqrt %*% G %*% E_isqrt, symmetric = TRUE)
  list(T = t(e$vectors) %*% E_isqrt, lambda = pmax(e$values, 0))
}

# EM for G and E, accelerated with SQUAREM (Varadhan and Roland 2008),
# since plain EM crawls when G is near the boundary. Each EM step also
# re-estimates the fixed effects by GLS.
fit_null <- function(Z, C, eig, reml = TRUE, max_iter = 2000, tol = 1e-8) {
  n <- nrow(Z)
  data <- list(Zr = crossprod(eig$U, Z), Cr = crossprod(eig$U, C),
               d = eig$d, n = n, k = ncol(Z), reml = reml)

  # Start with the OLS residual covariance split evenly.
  P0 <- crossprod(qr.resid(qr(C), Z)) / n
  current <- list(G = P0 / 2 / mean(eig$d), E = P0 / 2)
  step <- em_step(current, data)
  loglik_old <- step$loglik
  converged <- FALSE
  n_iter <- 0
  rel_change <- NA_real_
  while (n_iter < max_iter) {
    # Two EM steps, then a step along the extrapolated path; fall back to
    # the second EM step if the extrapolation is worse or not positive
    # definite.
    first <- step$next_par
    second_step <- em_step(first, data)
    second <- second_step$next_par
    n_iter <- n_iter + 2
    r <- pack(first) - pack(current)
    v <- pack(second) - pack(first) - r
    alpha <- -sqrt(sum(r^2)) / max(sqrt(sum(v^2)), 1e-300)
    alpha <- min(alpha, -1)
    jump <- unpack(pack(current) - 2 * alpha * r + alpha^2 * v, data$k)
    proposal <- second
    if (is_pd(jump$G, allow_zero = TRUE) && is_pd(jump$E)) {
      jump_step <- em_step(jump, data)
      n_iter <- n_iter + 1
      if (jump_step$loglik >= second_step$loglik) {
        proposal <- jump_step$next_par
      }
    }
    current <- proposal
    step <- em_step(current, data)
    rel_change <- abs(step$loglik - loglik_old) / abs(step$loglik)
    if (rel_change < tol) {
      converged <- TRUE
      break
    }
    loglik_old <- step$loglik
  }
  G <- current$G
  E <- current$E
  B <- step$B
  dimnames(G) <- dimnames(E) <- list(colnames(Z), colnames(Z))
  dimnames(B) <- list(colnames(C), colnames(Z))
  list(G = G, E = E, B = B, loglik = step$loglik, n_iter = n_iter,
       converged = converged, rel_change = rel_change, reml = reml)
}

# One EM step from G and E: the log-likelihood at G and E, the GLS fixed
# effects, and the updated G and E. With `data$reml`, the E step also
# integrates over the fixed effects (flat prior), which adds a leverage term
# to each posterior variance, and the log-likelihood is the restricted one.
em_step <- function(par, data) {
  d <- data$d
  k <- data$k
  n <- data$n
  p <- ncol(data$Cr)
  has_genetic <- d > 1e-8
  rot <- diagonalise(par$G, par$E)
  T_inv <- solve(rot$T)
  Zt <- data$Zr %*% t(rot$T)
  V <- outer(d, rot$lambda) + 1
  resid <- Zt
  leverage <- matrix(0, n, k)
  logdet_CWC <- 0
  Bt <- matrix(0, p, k)
  for (j in seq_len(k)) {
    sw <- 1 / sqrt(V[, j])
    q <- qr(sw * data$Cr)
    Bt[, j] <- qr.coef(q, sw * Zt[, j])
    resid[, j] <- Zt[, j] - data$Cr %*% Bt[, j]
    leverage[, j] <- rowSums(qr.Q(q)^2)
    logdet_CWC <- logdet_CWC + 2 * sum(log(abs(diag(qr.R(q)))))
  }
  logdet_E <- as.numeric(determinant(par$E)$modulus)
  loglik <- if (data$reml) {
    -0.5 * ((n - p) * k * log(2 * pi) + (n - p) * logdet_E + sum(log(V)) +
              sum(resid^2 / V) + logdet_CWC)
  } else {
    -0.5 * (n * k * log(2 * pi) + n * logdet_E + sum(log(V)) +
              sum(resid^2 / V))
  }

  # E step: posterior means and variances of the genetic and residual
  # parts of each rotated value. Under ML both posterior variances are
  # d lambda / V; REML adds the uncertainty in the fixed effects.
  DL <- outer(d, rot$lambda)
  post_var_g <- DL / V
  post_var_e <- DL / V
  if (data$reml) {
    post_var_g <- post_var_g + DL^2 * leverage / V
    post_var_e <- post_var_e + leverage / V
  }
  mean_g <- DL / V * resid
  mean_e <- resid / V
  S_g <- crossprod(mean_g[has_genetic, , drop = FALSE] /
                     sqrt(d[has_genetic])) +
    diag(colSums(post_var_g[has_genetic, , drop = FALSE] / d[has_genetic]), k)
  S_e <- crossprod(mean_e) + diag(colSums(post_var_e), k)

  # M step, back in the original coordinates.
  G <- T_inv %*% (S_g / sum(has_genetic)) %*% t(T_inv)
  E <- T_inv %*% (S_e / n) %*% t(T_inv)
  list(loglik = loglik, B = Bt %*% t(T_inv),
       next_par = list(G = (G + t(G)) / 2, E = (E + t(E)) / 2))
}

pack <- function(par) c(par$G[upper.tri(par$G, TRUE)],
                        par$E[upper.tri(par$E, TRUE)])

unpack <- function(x, k) {
  m <- k * (k + 1) / 2
  fill <- function(v) {
    M <- matrix(0, k, k)
    M[upper.tri(M, TRUE)] <- v
    M + t(M) - diag(diag(M), k)
  }
  list(G = fill(x[seq_len(m)]), E = fill(x[m + seq_len(m)]))
}

is_pd <- function(M, allow_zero = FALSE) {
  ev <- eigen(M, symmetric = TRUE, only.values = TRUE)$values
  if (allow_zero) all(ev >= 0) else all(ev > 1e-10)
}
