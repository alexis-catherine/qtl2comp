# Permutation test for a composition scan

Genome-wide significance thresholds for
[`scan1comp()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp.md)
by permuting the rows of the genotype probabilities against the
phenotypes and recording the largest `-log10 p` across the genome in
each permutation. The null model is fitted once, as in the scan. Use at
least 1,000 permutations for a 5% threshold.

## Usage

``` r
scan1comp_perm(
  genoprobs,
  pheno,
  kinship,
  addcovar = NULL,
  Xcovar = NULL,
  basis = NULL,
  reml = TRUE,
  n_perm = 1000,
  perm_strata = NULL,
  perm_blocks = NULL,
  seed = NULL,
  max_iter = 2000,
  tol = 1e-08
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

- addcovar:

  Optional numeric matrix of additive covariates with ids as row names.
  An intercept is always included.

- Xcovar:

  Additive covariates for the X chromosome only, from
  [`qtl2::get_x_covar()`](https://rdrr.io/pkg/qtl2/man/get_x_covar.html).

- basis:

  ilr basis from
  [`compcore::comp_ilr_basis()`](https://alexisgarretson.com/compcore/reference/comp_ilr_basis.html)
  or
  [`compcore::comp_sbp_basis()`](https://alexisgarretson.com/compcore/reference/comp_sbp_basis.html).
  Defaults to the pivot basis.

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

## Value

A matrix with one column and `n_perm` rows of genome-wide maxima, of
class `scan1perm`, so that
[`qtl2::summary_scan1perm()`](https://rdrr.io/pkg/qtl2/man/summary_scan1perm.html)
gives thresholds. The seed is in `attr(x, "seed")`.

## Details

The X chromosome, if present, is included in the genome-wide maximum.

In related samples, such as DO mice from several generations, permuting
genotypes ignores the kinship structure, so the thresholds are
approximate. With replicate mice of inbred strains, give `perm_blocks`
so that whole strains are permuted, which keeps the replicates of a
strain together.

## See also

Other scans:
[`est_comp_vc()`](https://alexisgarretson.com/qtl2comp/reference/est_comp_vc.md),
[`plot.comp_coef()`](https://alexisgarretson.com/qtl2comp/reference/plot.comp_coef.md),
[`plot.scan1comp()`](https://alexisgarretson.com/qtl2comp/reference/plot.scan1comp.md),
[`scan1comp()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp.md),
[`scan1comp_coef()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp_coef.md),
[`scan1comp_lr()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp_lr.md),
[`scan1comp_lr_perm()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp_lr_perm.md)

## Examples

``` r
sim <- sim_comp_cross(n = 60, n_chr = 2, seed = 1)
perm <- scan1comp_perm(sim$genoprobs, sim$pheno, sim$kinship,
                       n_perm = 20, seed = 1)
summary(perm, alpha = 0.2)
#> LOD thresholds (20 permutations)
#>     pheno
#> 0.2   1.9
```
