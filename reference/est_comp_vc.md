# Fit genetic and residual covariance matrices of a composition

Fits the multivariate linear mixed model `Z = C B + u + e` to the ilr
coordinates `Z` of a composition, with `u ~ N(0, 2K (x) G)` and
`e ~ N(0, I (x) E)`, where `K` is the kinship matrix and `G` and `E` are
unstructured covariance matrices among the coordinates. Fitted by
restricted maximum likelihood (REML, the default) or maximum likelihood
with an EM algorithm. This is the null model that
[`scan1comp()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp.md)
fits on each chromosome.

## Usage

``` r
est_comp_vc(
  pheno,
  kinship,
  addcovar = NULL,
  basis = NULL,
  reml = TRUE,
  max_iter = 2000,
  tol = 1e-08
)
```

## Arguments

- pheno:

  Matrix of proportions, one row per individual (ids as row names) and
  one column per part. Rows are closed to sum to 1. Zeros are an error:
  replace them first with
  [`compcore::comp_replace_zeros()`](https://alexisgarretson.com/compcore/reference/comp_replace_zeros.html).

- kinship:

  Kinship matrix, as from
  [`qtl2::calc_kinship()`](https://rdrr.io/pkg/qtl2/man/calc_kinship.html).

- addcovar:

  Optional numeric matrix of additive covariates with ids as row names.
  An intercept is always included.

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

An object of class `comp_vc`: a list with `G`, `E` (ilr scale), `B`
(fixed effects), `loglik` (restricted with REML), `n_iter`, `converged`,
`reml`, `basis` and `ids`.

## Details

ML estimates of `G` and `E` are biased downward by the fixed effects,
which matters with many covariates such as DO generation or batch. REML
removes that bias, as in
[`qtl2::est_herit()`](https://rdrr.io/pkg/qtl2/man/est_herit.html), and
is the default.

Because `G` and `E` are unstructured, the fit is equivariant: under
another basis the estimates are `Q' G Q` and `Q' E Q`, and the
log-likelihood is unchanged. Basis-free summaries such as the
heritability of each pairwise log-ratio follow from
[`compcore::variation_matrix()`](https://alexisgarretson.com/compcore/reference/variation_matrix.html).

As in
[`qtl2::est_herit()`](https://rdrr.io/pkg/qtl2/man/est_herit.html), the
genetic covariance is `2K (x) G`: qtl2's kinship is a coancestry, and
twice it is the additive relationship matrix. With two parts,
`G / (G + E)` is the heritability
[`qtl2::est_herit()`](https://rdrr.io/pkg/qtl2/man/est_herit.html) gives
for the single log-ratio.

## References

Varadhan R, Roland C (2008). Simple and globally convergent methods for
accelerating the convergence of any EM algorithm. Scandinavian Journal
of Statistics 35:335-353.
[doi:10.1111/j.1467-9469.2007.00585.x](https://doi.org/10.1111/j.1467-9469.2007.00585.x)

## See also

Other scans:
[`plot.comp_coef()`](https://alexisgarretson.com/qtl2comp/reference/plot.comp_coef.md),
[`plot.scan1comp()`](https://alexisgarretson.com/qtl2comp/reference/plot.scan1comp.md),
[`scan1comp()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp.md),
[`scan1comp_coef()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp_coef.md),
[`scan1comp_lr()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp_lr.md),
[`scan1comp_lr_perm()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp_lr_perm.md),
[`scan1comp_perm()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp_perm.md)

## Examples

``` r
sim <- sim_comp_cross(n = 80, n_chr = 1, seed = 1)
vc <- est_comp_vc(sim$pheno, sim$kinship[["1"]])
vc
#> Genetic and residual covariance of 4 parts, 80 individuals; REML log-likelihood -342.51 after 300 EM iterations 
#> Heritability of pairwise log-ratios:
#>      CM/Fib     CM/Endo    Fib/Endo   CM/Immune  Fib/Immune Endo/Immune 
#>       0.212       0.088       0.039       0.460       0.175       0.366 
# heritability of every pairwise log-ratio
compcore::variation_matrix(vc$G, vc$basis) /
  compcore::variation_matrix(vc$G + vc$E, vc$basis)
#>                CM        Fib       Endo    Immune
#> CM            NaN 0.21163331 0.08750439 0.4601079
#> Fib    0.21163331        NaN 0.03910494 0.1746096
#> Endo   0.08750439 0.03910494        NaN 0.3664840
#> Immune 0.46010793 0.17460964 0.36648397       NaN
```
