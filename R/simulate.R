# Small simulated data sets for examples, tests and vignettes.

#' Simulate a composition in a multi-parent cross
#'
#' Simulates founder allele probabilities for `n` individuals, a kinship
#' matrix computed from them, and a composition whose ilr coordinates have a
#' polygenic part, a residual part, and optionally one QTL. Meant for
#' examples and tests; the genotypes are a mosaic of founder haplotypes,
#' switching founder about every 5 markers, without a real breeding design.
#'
#' @param n Number of individuals.
#' @param n_chr Number of chromosomes.
#' @param n_markers Markers per chromosome, 1 cM apart.
#' @param parts Mean composition, named by part.
#' @param h2 Share of variance in each ilr coordinate that is polygenic.
#'   The polygenic part is drawn from `N(0, h2 * 2K)`, the scale
#'   [est_comp_vc()] fits, so `G = h2 * I` and `E = (1 - h2) * I`. The
#'   realised share differs a little because `diag(2K)` is not exactly 1.
#' @param qtl_effect Effect on each ilr coordinate of each founder allele
#'   dose at the QTL: a `n_founders x (D-1)` matrix, or `NULL` for no QTL.
#'   The default puts a QTL in the middle of chromosome 1 with founders A
#'   and B raising the first coordinate.
#' @param n_founders Number of founders.
#' @param seed Random seed. The session's random numbers are not changed.
#' @return A list with `genoprobs` (class `calc_genoprob`, allele
#'   probabilities), `map`, `kinship` (a list of LOCO matrices), `pheno`
#'   (proportions, ids as row names), `basis` and `qtl` (the QTL marker).
#' @family simulation
#' @export
#' @examples
#' sim <- sim_comp_cross(n = 50, n_chr = 2, seed = 1)
#' str(sim$pheno)
sim_comp_cross <- function(n = 200, n_chr = 3, n_markers = 50,
                           parts = c(CM = 0.55, Fib = 0.25, Endo = 0.15,
                                     Immune = 0.05),
                           h2 = 0.3, qtl_effect = "default", n_founders = 8,
                           seed = NULL) {
  if (is.null(seed)) {
    seed <- withr::with_preserve_seed(sample.int(.Machine$integer.max, 1))
  }
  D <- length(parts)
  k <- D - 1
  if (identical(qtl_effect, "default")) {
    qtl_effect <- matrix(0, n_founders, k)
    qtl_effect[1:2, 1] <- 1
  }
  founders <- LETTERS[seq_len(n_founders)]
  ids <- paste0("ind", seq_len(n))
  withr::with_seed(seed, {
    genoprobs <- list()
    map <- list()
    for (chr in seq_len(n_chr)) {
      markers <- paste0("c", chr, "m", seq_len(n_markers))
      probs <- array(0, c(n, n_founders, n_markers),
                     list(ids, founders, markers))
      for (i in seq_len(n)) {
        probs[i, , ] <- 0.5 * (mosaic(n_founders, n_markers) +
                                 mosaic(n_founders, n_markers))
      }
      genoprobs[[as.character(chr)]] <- probs
      map[[as.character(chr)]] <- stats::setNames(seq_len(n_markers) - 1,
                                                  markers)
    }
    attr(genoprobs, "is_x_chr") <- stats::setNames(rep(FALSE, n_chr),
                                                   names(genoprobs))
    attr(genoprobs, "crosstype") <- "do"
    attr(genoprobs, "alleles") <- founders
    attr(genoprobs, "alleleprobs") <- TRUE
    class(genoprobs) <- c("calc_genoprob", "list")

    kinship <- loco_kinship(genoprobs)
    K <- overall_kinship(genoprobs)
    basis <- compcore::comp_ilr_basis(D, parts = names(parts))
    mu <- as.numeric(compcore::comp_ilr(rbind(parts), basis))
    L <- chol(2 * K + diag(1e-6, n))
    polygenic <- crossprod(L, matrix(stats::rnorm(n * k), n)) * sqrt(h2)
    residual <- matrix(stats::rnorm(n * k), n) * sqrt(1 - h2)
    Z <- matrix(mu, n, k, byrow = TRUE) + polygenic + residual
    qtl <- NULL
    if (!is.null(qtl_effect)) {
      qtl <- dimnames(genoprobs[[1]])[[3]][ceiling(n_markers / 2)]
      Z <- Z + 2 * genoprobs[[1]][, , qtl] %*% qtl_effect
    }
  })
  pheno <- compcore::comp_ilr_inv(Z, basis)
  rownames(pheno) <- ids
  list(genoprobs = genoprobs, map = map, kinship = kinship, pheno = pheno,
       basis = basis, qtl = qtl, seed = seed)
}

# ---- internal helpers

# One haplotype along a chromosome: founder indicators that switch founder
# at random about every 5 markers. Short blocks spread the polygenic term
# over many loci, so that with LOCO kinship no single marker carries a
# large share of it.
mosaic <- function(n_founders, n_markers) {
  out <- matrix(0, n_founders, n_markers)
  current <- sample.int(n_founders, 1)
  for (m in seq_len(n_markers)) {
    if (stats::runif(1) < 1 / 5) current <- sample.int(n_founders, 1)
    out[current, m] <- 1
  }
  out
}

# Kinship as qtl2::calc_kinship() computes it from allele probabilities:
# the average over markers of the probability that two individuals share an
# allele.
chr_kinship_sum <- function(probs) {
  K <- 0
  for (m in seq_len(dim(probs)[3])) K <- K + tcrossprod(probs[, , m])
  K
}

overall_kinship <- function(genoprobs) {
  total <- 0
  n_markers <- 0
  for (probs in genoprobs) {
    total <- total + chr_kinship_sum(probs)
    n_markers <- n_markers + dim(probs)[3]
  }
  total / n_markers
}

loco_kinship <- function(genoprobs) {
  sums <- lapply(genoprobs, chr_kinship_sum)
  sizes <- vapply(genoprobs, function(p) dim(p)[3], numeric(1))
  out <- list()
  for (chr in names(genoprobs)) {
    if (length(genoprobs) == 1) {
      out[[chr]] <- sums[[chr]] / sizes[[chr]]
    } else {
      other <- setdiff(names(genoprobs), chr)
      out[[chr]] <- Reduce(`+`, sums[other]) / sum(sizes[other])
    }
  }
  out
}
