# Founder allele effects on a composition

Estimates the effect of each founder allele at one marker on every ilr
coordinate by generalised least squares, under the null fit of `G` and
`E` for that chromosome, and maps them to centred log-ratio (clr)
effects. Effects are centred over founders.

## Usage

``` r
scan1comp_coef(
  genoprobs,
  pheno,
  kinship,
  marker,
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

- marker:

  Name of the marker.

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

A list of class `comp_coef` with `clr` (founders x parts), `ilr`
(founders x coordinates), `carriers` (number of individuals whose
probability for each founder allele is at least 0.5; for strains with
two copies, the number of carrier strains), and `chr`, `marker` and
`basis`.

## Details

The clr effects `V beta`, where `V` is the basis, do not depend on the
basis. The clr effect of an allele on part `i` is its effect on
`log(y_i)` relative to the geometric mean of all parts, and the
difference of two clr effects is the effect on that pairwise log-ratio.

## See also

Other scans:
[`comp_strain_response()`](https://alexisgarretson.com/qtl2comp/reference/comp_strain_response.md),
[`est_comp_vc()`](https://alexisgarretson.com/qtl2comp/reference/est_comp_vc.md),
[`plot.comp_coef()`](https://alexisgarretson.com/qtl2comp/reference/plot.comp_coef.md),
[`plot.scan1comp()`](https://alexisgarretson.com/qtl2comp/reference/plot.scan1comp.md),
[`scan1comp()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp.md),
[`scan1comp_lr()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp_lr.md),
[`scan1comp_lr_perm()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp_lr_perm.md),
[`scan1comp_perm()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp_perm.md),
[`summary.comp_vc()`](https://alexisgarretson.com/qtl2comp/reference/summary.comp_vc.md)

## Examples

``` r
sim <- sim_comp_cross(n = 100, n_chr = 1, seed = 1)
out <- scan1comp(sim$genoprobs, sim$pheno, sim$kinship)
top <- rownames(out)[which.max(out)]
scan1comp_coef(sim$genoprobs, sim$pheno, sim$kinship, marker = top)
#> Founder effects on the clr scale at c1m2 on chromosome 1 
#>       CM    Fib   Endo Immune carriers
#> A  0.257 -0.312  0.375 -0.320       26
#> B -0.351  0.175  1.248 -1.071       29
#> C -0.787  0.814 -0.091  0.064       19
#> D -0.816  0.815 -0.193  0.194       23
#> E  0.927 -0.104 -0.890  0.067       26
#> F  0.508 -0.304 -0.680  0.475       19
#> G -0.459 -0.305  0.173  0.590       22
#> H  0.721 -0.779  0.057  0.000       23
```
