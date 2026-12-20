# Permutation test for scans of single log-ratios

Genome-wide thresholds for
[`scan1comp_lr()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp_lr.md)
that cover every log-ratio scanned. In each permutation the rows of the
genotype probabilities are shuffled once and every log-ratio is scanned
with the same shuffle, so the correlation among log-ratios is kept. The
null models are fitted once, as in the scan.

## Usage

``` r
scan1comp_lr_perm(
  genoprobs,
  pheno,
  kinship,
  logratios = "parts",
  addcovar = NULL,
  Xcovar = NULL,
  basis = NULL,
  reml = TRUE,
  n_perm = 1000,
  perm_strata = NULL,
  perm_blocks = NULL,
  seed = NULL,
  max_iter = 2000,
  tol = 1e-08,
  cores = 1
)
```

## Arguments

- genoprobs:

  Genotype or allele probabilities from
  [`qtl2::calc_genoprob()`](https://rdrr.io/pkg/qtl2/man/calc_genoprob.html)
  or
  [`qtl2::genoprob_to_alleleprob()`](https://rdrr.io/pkg/qtl2/man/genoprob_to_alleleprob.html).

- pheno:

  Matrix of proportions, one row per individual (ids as row names) and
  one column per part. Rows are closed to sum to 1. Zeros are an error:
  replace them first with
  [`compcore::comp_replace_zeros()`](https://alexisgarretson.com/compcore/reference/comp_replace_zeros.html).

- kinship:

  Kinship matrix, or a list of LOCO kinship matrices named by
  chromosome, as from
  [`qtl2::calc_kinship()`](https://rdrr.io/pkg/qtl2/man/calc_kinship.html).

- logratios:

  What to scan: `"parts"`, `"coords"`, a character vector of log-ratios,
  or a matrix of clr weights. See Details.

- addcovar:

  Optional numeric matrix of additive covariates with ids as row names.
  An intercept is always included.

- Xcovar:

  Additive covariates for the X chromosome only, from
  [`qtl2::get_x_covar()`](https://rdrr.io/pkg/qtl2/man/get_x_covar.html).

- basis:

  ilr basis for `logratios = "coords"`, from
  [`compcore::comp_ilr_basis()`](https://alexisgarretson.com/compcore/reference/comp_ilr_basis.html)
  or
  [`compcore::comp_sbp_basis()`](https://alexisgarretson.com/compcore/reference/comp_sbp_basis.html).
  Defaults to the pivot basis. Ignored otherwise.

- reml:

  If `TRUE` (default), fit by REML; otherwise by ML.

- n_perm:

  Number of permutations.

- perm_strata:

  Optional vector, named by individual, of strata; individuals are
  permuted only within strata (for example, within sex or generation).

- perm_blocks:

  Optional vector, named by individual, of blocks such as strain; whole
  blocks swap genotypes. Every individual in a block must share
  genotypes, as replicates of an inbred strain do.

- seed:

  Random seed. With `NULL`, one is drawn and stored in the result. The
  session's random numbers are not changed.

- max_iter, tol:

  Maximum EM iterations, and the relative change in log-likelihood that
  counts as converged.

- cores:

  Number of cores to run chromosomes on; 0 means all. Uses forked
  processes on Linux and macOS and a socket cluster on Windows. Results
  do not depend on it.

## Value

A matrix of class `scan1perm` with `n_perm` rows and one column per
log-ratio plus `max`, so that
[`qtl2::summary_scan1perm()`](https://rdrr.io/pkg/qtl2/man/summary_scan1perm.html)
gives thresholds. The seed is in `attr(x, "seed")`.

## Details

The result has one column per log-ratio, the genome-wide maximum of that
log-ratio alone, and a last column, `max`, the maximum over all of them.
Use the `max` threshold when you report every log-ratio scanned: it
controls the chance of any false peak across the genome and all the
log-ratios together. A per-log-ratio column is the threshold for a
single log-ratio chosen before the scan.

The notes on related samples, `perm_strata` and `perm_blocks` in
[`scan1comp_perm()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp_perm.md)
apply here too.

## See also

Other scans:
[`comp_strain_response()`](https://alexisgarretson.com/qtl2comp/reference/comp_strain_response.md),
[`est_comp_vc()`](https://alexisgarretson.com/qtl2comp/reference/est_comp_vc.md),
[`plot.comp_coef()`](https://alexisgarretson.com/qtl2comp/reference/plot.comp_coef.md),
[`plot.scan1comp()`](https://alexisgarretson.com/qtl2comp/reference/plot.scan1comp.md),
[`scan1comp()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp.md),
[`scan1comp_coef()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp_coef.md),
[`scan1comp_lr()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp_lr.md),
[`scan1comp_perm()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp_perm.md),
[`summary.comp_vc()`](https://alexisgarretson.com/qtl2comp/reference/summary.comp_vc.md)

## Examples

``` r
sim <- sim_comp_cross(n = 60, n_chr = 2, seed = 1)
perm <- scan1comp_lr_perm(sim$genoprobs, sim$pheno, sim$kinship,
                          n_perm = 20, seed = 1)
summary(perm, alpha = 0.2)
#> LOD thresholds (20 permutations)
#>     CM/rest Fib/rest Endo/rest Immune/rest  max
#> 0.2    1.92     1.96      2.11        2.15 2.65
```
