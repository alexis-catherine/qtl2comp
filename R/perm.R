# Permutation thresholds for scan1comp().

#' Permutation test for a composition scan
#'
#' Genome-wide significance thresholds for [scan1comp()] by permuting the
#' rows of the genotype probabilities against the phenotypes and recording
#' the largest `-log10 p` across the genome in each permutation. The null
#' model is fitted once per chromosome, exactly as in [scan1comp()] with
#' the same arguments, and reused for every permutation. Use at least 1,000
#' permutations for a 5% threshold.
#'
#' The X chromosome, if present, is included in the genome-wide maximum.
#'
#' In related samples, such as DO mice from several generations, permuting
#' genotypes ignores the kinship structure, so the thresholds are
#' approximate, as for qtl2's own permutations in such samples. With
#' replicate mice of inbred strains, give `perm_blocks` so that whole
#' strains are permuted, which keeps the replicates of a strain together.
#'
#' With `intcovar`, the covariates stay with the phenotypes and only the
#' genotypes move. Give the interactive covariate as `perm_strata` (for
#' example, permute within diet) so that each group keeps its own
#' genotypes; with replicate strains on both levels, give `perm_blocks` by
#' strain instead, which also keeps the polygenic strain-by-covariate
#' structure that inflates the interaction test (see [scan1comp()]). When
#' the region already has a strong additive QTL, this null is not exact
#' for the interaction test; compare the result with separate scans in
#' each group.
#'
#' @section Chunks and restarts: The permutations are drawn from `seed`
#'   before any is scanned, so a run gives the same result on any number of
#'   `cores`. To split a long run into chunks that can run as separate
#'   jobs, or be restarted, give each chunk its own seed and combine the
#'   chunks with `rbind()`, which uses qtl2's method for `scan1perm`
#'   objects:
#'
#'   ```
#'   chunks <- lapply(1:40, function(k) {
#'     scan1comp_perm(probs, pheno, kinship, n_perm = 25, seed = 35000 + k)
#'   })
#'   perm <- do.call(rbind, chunks)
#'   summary(perm)
#'   ```
#'
#'   Saving each chunk to a file as it finishes (for example with
#'   `saveRDS()`) lets a restart skip the chunks already done. Each chunk
#'   refits the null model, which takes a small share of the time when the
#'   chunk has 25 or more permutations.
#'
#' @inheritParams scan1comp
#' @param n_perm Number of permutations.
#' @param perm_strata Optional vector, named by individual, of strata;
#'   individuals are permuted only within strata (for example, within sex
#'   or generation).
#' @param perm_blocks Optional vector, named by individual, of blocks such
#'   as strain; whole blocks swap genotypes. Every individual in a block
#'   must share genotypes, as replicates of an inbred strain do.
#' @param seed Random seed. With `NULL`, one is drawn and stored in the
#'   result. The session's random numbers are not changed.
#' @param cores Number of cores to run permutations on; 0 means all. Uses
#'   forked processes on Linux and macOS and a socket cluster on Windows.
#'   Results do not depend on it.
#' @return A matrix with one column and `n_perm` rows of genome-wide maxima,
#'   of class `scan1perm`, so that [qtl2::summary_scan1perm()] gives
#'   thresholds. The seed is in `attr(x, "seed")`.
#' @family scans
#' @importFrom qtl2 summary_scan1perm
#' @export
#' @examples
#' sim <- sim_comp_cross(n = 60, n_chr = 2, seed = 1)
#' perm <- scan1comp_perm(sim$genoprobs, sim$pheno, sim$kinship,
#'                        n_perm = 20, seed = 1)
#' summary(perm, alpha = 0.2)
scan1comp_perm <- function(genoprobs, pheno, kinship, addcovar = NULL,
                           Xcovar = NULL, intcovar = NULL,
                           test = c("full", "interaction"), basis = NULL,
                           reml = TRUE, n_perm = 1000, perm_strata = NULL,
                           perm_blocks = NULL, seed = NULL,
                           max_iter = 2000, tol = 1e-8, cores = 1) {
  if (!is.null(perm_strata) && !is.null(perm_blocks)) {
    stop("Give `perm_strata` or `perm_blocks`, not both.", call. = FALSE)
  }
  test <- match.arg(test)
  cores <- check_cores(cores)
  setup <- setup_scan(genoprobs, pheno, kinship, addcovar, basis, reml,
                      Xcovar, max_iter, tol, cores, intcovar)
  check_test(test, setup$intcovar)
  ids <- setup$ids
  strata <- check_perm_groups(perm_strata, ids, "perm_strata")
  blocks <- check_perm_groups(perm_blocks, ids, "perm_blocks")
  if (is.null(seed)) {
    seed <- withr::with_preserve_seed(sample.int(.Machine$integer.max, 1))
  }
  # Draw every permutation first, so the result does not depend on
  # `cores`.
  orders <- withr::with_seed(seed, lapply(seq_len(n_perm), function(p)
    permute_ids(length(ids), strata, blocks)))
  maxima <- par_lapply(orders, function(order) {
    best <- 0
    for (chr in setup$chrs) {
      probs <- setup$genoprobs[[chr]][ids[order], , , drop = FALSE]
      res <- scan_markers(setup$prepared[[chr]], probs, setup$intcovar,
                          test)
      best <- max(best, res$neglog10p)
    }
    best
  }, cores)
  out <- matrix(unlist(maxima), ncol = 1, dimnames = list(NULL, "pheno"))
  attr(out, "seed") <- seed
  class(out) <- c("scan1perm", "matrix")
  out
}

# ---- internal helpers

check_perm_groups <- function(groups, ids, arg) {
  if (is.null(groups)) return(NULL)
  if (is.null(names(groups)) || !all(ids %in% names(groups))) {
    stop("`", arg, "` must be named by individual and cover every ",
         "individual in the scan.", call. = FALSE)
  }
  as.character(groups[ids])
}

# A permutation of 1..n: free, within strata, or of whole blocks. For
# blocks, each individual takes the genotypes of the first individual of
# the block its own block is mapped to.
permute_ids <- function(n, strata = NULL, blocks = NULL) {
  if (!is.null(blocks)) {
    unique_blocks <- unique(blocks)
    shuffled <- unique_blocks[sample.int(length(unique_blocks))]
    new_block <- shuffled[match(blocks, unique_blocks)]
    return(match(new_block, blocks))
  }
  if (is.null(strata)) return(sample.int(n))
  order <- seq_len(n)
  for (s in unique(strata)) {
    idx <- which(strata == s)
    order[idx] <- idx[sample.int(length(idx))]
  }
  order
}
