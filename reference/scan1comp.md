# Genome scan of a composition

Scans a composition jointly: at each marker, a likelihood-ratio test of
the founder allele effects on all `D - 1` ilr coordinates at once, in
the multivariate linear mixed model of
[`est_comp_vc()`](https://alexisgarretson.com/qtl2comp/reference/est_comp_vc.md).
The genetic and residual covariance matrices `G` and `E` are fitted once
per chromosome under the null model (with that chromosome's LOCO
kinship, if given) and held fixed across markers, as in GEMMA (Zhou and
Stephens 2014).

## Usage

``` r
scan1comp(
  genoprobs,
  pheno,
  kinship,
  addcovar = NULL,
  Xcovar = NULL,
  basis = NULL,
  reml = TRUE,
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

- max_iter, tol:

  Maximum EM iterations, and the relative change in log-likelihood that
  counts as converged.

## Value

A matrix with one row per marker and one column, `-log10 p`, of class
`scan1comp` and `scan1`, so that
[`qtl2::find_peaks()`](https://rdrr.io/pkg/qtl2/man/find_peaks.html) and
[plot()](https://alexisgarretson.com/qtl2comp/reference/plot.scan1comp.md)
work on it. `find_peaks()` still calls the values `lod`, and its `drop`
and `prob` intervals treat them as LOD, so read those intervals as
rough. Attributes: `sample_size`, `df` (degrees of freedom by marker),
`basis` and `vc`, the null fit for each chromosome.

## Details

With `G` and `E` fixed, the statistic is chi-square with
`(alleles - 1) (D - 1)` degrees of freedom under the null. Results are
`-log10 p`, not LOD, so they compare across compositions with different
numbers of parts. LOD thresholds from qtl2 scans of single traits do not
apply: with 8 founders and 4 parts (21 degrees of freedom), `-log10 p`
of 4 matches a LOD of about 11.7. Use
[`scan1comp_perm()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp_perm.md)
for thresholds. The test does not depend on the ilr basis: any two bases
give the same values.

Zeros in `pheno` are an error; replace them first with
[`compcore::comp_replace_zeros()`](https://alexisgarretson.com/compcore/reference/comp_replace_zeros.html).
Multiplicative replacement works row by row, so it does not matter which
individuals the scan later drops.

On the X chromosome, give `Xcovar` from
[`qtl2::get_x_covar()`](https://rdrr.io/pkg/qtl2/man/get_x_covar.html);
its columns are added to the covariates for X only, and the null model
is refitted with them, as in
[`qtl2::scan1()`](https://rdrr.io/pkg/qtl2/man/scan1.html). Use genotype
probabilities (or allele probabilities from
[`qtl2::genoprob_to_alleleprob()`](https://rdrr.io/pkg/qtl2/man/genoprob_to_alleleprob.html))
as for the autosomes; columns that are not identifiable are dropped from
the test, and the degrees of freedom follow.

## References

Zhou X, Stephens M (2014). Efficient multivariate linear mixed model
algorithms for genome-wide association studies. Nature Methods
11:407-409. [doi:10.1038/nmeth.2848](https://doi.org/10.1038/nmeth.2848)

## See also

Other scans:
[`est_comp_vc()`](https://alexisgarretson.com/qtl2comp/reference/est_comp_vc.md),
[`plot.comp_coef()`](https://alexisgarretson.com/qtl2comp/reference/plot.comp_coef.md),
[`plot.scan1comp()`](https://alexisgarretson.com/qtl2comp/reference/plot.scan1comp.md),
[`scan1comp_coef()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp_coef.md),
[`scan1comp_lr()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp_lr.md),
[`scan1comp_lr_perm()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp_lr_perm.md),
[`scan1comp_perm()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp_perm.md)

## Examples

``` r
sim <- sim_comp_cross(n = 100, n_chr = 2, seed = 1)
out <- scan1comp(sim$genoprobs, sim$pheno, sim$kinship)
qtl2::find_peaks(out, sim$map, threshold = 3)
#>   lodindex lodcolumn chr pos      lod
#> 1        1     pheno   1  24 3.724865
plot(out, sim$map)
```
