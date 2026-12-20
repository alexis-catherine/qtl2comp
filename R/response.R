# Per-strain response of a composition to a treatment such as diet.

#' Per-strain response of a composition to a treatment
#'
#' For inbred strains measured under two conditions, such as BXD strains on
#' chow and on a high-fat diet, returns each strain's response as one
#' composition: the Aitchison difference `closure(m1 / m0)` of its
#' geometric-mean compositions under the second and first condition. Its
#' ilr coordinates are the differences of the strains' mean ilr coordinates,
#' so scanning it with [scan1comp()] tests QTL-by-treatment interaction at
#' the strain level, where polygenic strain-by-treatment variance enters
#' through the kinship term.
#'
#' This is the safer test when replicates of a strain are spread over both
#' conditions: the mouse-level `scan1comp(intcovar = )` model has no
#' genotype-by-covariate random effect, so polygenic interaction inflates
#' its test.
#'
#' @param pheno Numeric matrix of compositions, one row per individual,
#'   with individual ids as row names. Zeros are an error.
#' @param strain Vector, named by individual, of strain labels.
#' @param group Vector, named by individual, of the two conditions. The
#'   response is the second level relative to the first (factor levels, or
#'   sorted unique values).
#' @return A matrix of compositions with one row per strain measured under
#'   both conditions, named by strain, with attribute `n` (individuals per
#'   strain and condition). Strains measured under only one condition are
#'   dropped with a message.
#' @family scans
#' @export
#' @examples
#' p <- matrix(c(0.5, 0.3, 0.2), 8, 3, byrow = TRUE,
#'             dimnames = list(paste0("m", 1:8), c("a", "b", "c")))
#' p[5:8, 1] <- 0.7
#' strain <- setNames(rep(c("s1", "s2"), 4), rownames(p))
#' diet <- setNames(rep(c("chow", "hfd"), each = 4), rownames(p))
#' comp_strain_response(p, strain, diet)
comp_strain_response <- function(pheno, strain, group) {
  pheno <- check_pheno(pheno)
  ids <- rownames(pheno)
  if (is.null(ids)) {
    stop("`pheno` must have individual ids as row names.", call. = FALSE)
  }
  for (arg in c("strain", "group")) {
    v <- get(arg)
    if (is.null(names(v)) || !all(ids %in% names(v))) {
      stop("`", arg, "` must be named by individual and cover every row of ",
           "`pheno`.", call. = FALSE)
    }
  }
  if (any(!is.finite(pheno)) || any(pheno <= 0)) {
    stop("`pheno` must be positive and finite; replace zeros first with ",
         "compcore::comp_replace_zeros().", call. = FALSE)
  }
  st <- as.character(strain[ids])
  g <- group[ids]
  lev <- if (is.factor(g)) levels(droplevels(g)) else sort(unique(g))
  if (length(lev) != 2) {
    stop("`group` must have exactly two conditions.", call. = FALSE)
  }
  g <- as.character(g)
  lev <- as.character(lev)
  logp <- log(pheno)
  n <- table(factor(st, unique(st)), factor(g, lev))
  both <- rownames(n)[n[, 1] > 0 & n[, 2] > 0]
  if (length(both) < nrow(n)) {
    message("Dropping ", nrow(n) - length(both), " strain(s) measured ",
            "under only one condition.")
  }
  mean_log <- function(s, l) colMeans(logp[st == s & g == l, , drop = FALSE])
  d <- t(vapply(both, function(s) mean_log(s, lev[2]) - mean_log(s, lev[1]),
                numeric(ncol(pheno))))
  out <- exp(d - apply(d, 1, max))
  out <- out / rowSums(out)
  dimnames(out) <- list(both, colnames(pheno))
  attr(out, "n") <- n[both, , drop = FALSE]
  out
}
