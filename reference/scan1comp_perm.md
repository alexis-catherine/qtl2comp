# Permutation test for a composition scan

Genome-wide significance thresholds for
[`scan1comp()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp.md)
by permuting the rows of the genotype probabilities against the
phenotypes and recording the largest `-log10 p` across the genome in
each permutation. The null model is fitted once per chromosome, exactly
as in
[`scan1comp()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp.md)
with the same arguments, and reused for every permutation. Use at least
1,000 permutations for a 5% threshold.

## Usage

``` r
scan1comp_perm(
  genoprobs,
  pheno,
  kinship,
  addcovar = NULL,
  Xcovar = NULL,
  intcovar = NULL,
  test = c("full", "interaction"),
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

- addcovar:

  Optional numeric matrix of additive covariates with ids as row names.
  An intercept is always included.

- Xcovar:

  Additive covariates for the X chromosome only, from
  [`qtl2::get_x_covar()`](https://rdrr.io/pkg/qtl2/man/get_x_covar.html).

- intcovar:

  Optional numeric matrix, with individual ids as row names, of
  covariates that interact with the QTL, such as a 0/1 column for diet
  or sex. Columns not already in `addcovar` (by name) are added to it,
  so the null model always contains them.

- test:

  With `intcovar`, which test to report. `"full"`, as in
  [`qtl2::scan1()`](https://rdrr.io/pkg/qtl2/man/scan1.html), tests the
  QTL and its interaction with `intcovar` together against the null
  model, with `(alleles - 1) (1 + m) (D - 1)` degrees of freedom for `m`
  interactive columns. `"interaction"` tests only the QTL-by-covariate
  terms, against the model with an additive QTL, with
  `(alleles - 1) m (D - 1)` degrees of freedom: it asks whether the
  allele effects on the composition differ between, say, diets. Ignored
  without `intcovar`.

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

- cores:

  Number of cores to run permutations on; 0 means all. Uses forked
  processes on Linux and macOS and a socket cluster on Windows. Results
  do not depend on it.

## Value

A matrix with one column and `n_perm` rows of genome-wide maxima, of
class `scan1perm`, so that
[`qtl2::summary_scan1perm()`](https://rdrr.io/pkg/qtl2/man/summary_scan1perm.html)
gives thresholds. The seed is in `attr(x, "seed")`.

## Details

The X chromosome, if present, is included in the genome-wide maximum.

In related samples, such as DO mice from several generations, permuting
genotypes ignores the kinship structure, so the thresholds are
approximate, as for qtl2's own permutations in such samples. With
replicate mice of inbred strains, give `perm_blocks` so that whole
strains are permuted, which keeps the replicates of a strain together.

With `intcovar`, the covariates stay with the phenotypes and only the
genotypes move. Give the interactive covariate as `perm_strata` (for
example, permute within diet) so that each group keeps its own
genotypes; with replicate strains on both levels, give `perm_blocks` by
strain instead, which also keeps the polygenic strain-by-covariate
structure that inflates the interaction test (see
[`scan1comp()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp.md)).
When the region already has a strong additive QTL, this null is not
exact for the interaction test; compare the result with separate scans
in each group.

## Chunks and restarts

The permutations are drawn from `seed` before any is scanned, so a run
gives the same result on any number of `cores`. To split a long run into
chunks that can run as separate jobs, or be restarted, give each chunk
its own seed and combine the chunks with
[`rbind()`](https://rdrr.io/r/base/cbind.html), which uses qtl2's method
for `scan1perm` objects:

    chunks <- lapply(1:40, function(k) {
      scan1comp_perm(probs, pheno, kinship, n_perm = 25, seed = 35000 + k)
    })
    perm <- do.call(rbind, chunks)
    summary(perm)

Saving each chunk to a file as it finishes (for example with
[`saveRDS()`](https://rdrr.io/r/base/readRDS.html)) lets a restart skip
the chunks already done. Each chunk refits the null model, which takes a
small share of the time when the chunk has 25 or more permutations.

## See also

Other scans:
[`comp_strain_response()`](https://alexisgarretson.com/qtl2comp/reference/comp_strain_response.md),
[`est_comp_vc()`](https://alexisgarretson.com/qtl2comp/reference/est_comp_vc.md),
[`plot.comp_coef()`](https://alexisgarretson.com/qtl2comp/reference/plot.comp_coef.md),
[`plot.scan1comp()`](https://alexisgarretson.com/qtl2comp/reference/plot.scan1comp.md),
[`scan1comp()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp.md),
[`scan1comp_coef()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp_coef.md),
[`scan1comp_lr()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp_lr.md),
[`scan1comp_lr_perm()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp_lr_perm.md),
[`summary.comp_vc()`](https://alexisgarretson.com/qtl2comp/reference/summary.comp_vc.md)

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
