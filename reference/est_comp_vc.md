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
`rel_change` (the relative change in log-likelihood at the last
iteration, to compare with `tol`), `reml`, `basis`, `ids`, `fitted` (the
fixed-effect prediction of each individual on the ilr `G` is per unit of
`2K`. By default it is first multiplied by the mean of `diag(2K)`
(`object$kinship_scale`), which puts it on the scale of the genetic
variance among the individuals measured. Heritabilities are then the
share of the variance in the sample that is genetic, as commonly
reported. In outbred mice the factor is close to 1 and changes little;
in inbred strains it is 2, and the heritabilities rise accordingly. With
`sample_scale = FALSE`, `G` is used as fitted, and the

## Details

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

## REML or ML

ML estimates of `G` and `E` are biased downward by the fixed effects,
because ML does not count the degrees of freedom the covariates use. The
bias grows with the number of covariates relative to the number of
individuals, as with DO generation or batch. REML removes it, as in
[`qtl2::est_herit()`](https://rdrr.io/pkg/qtl2/man/est_herit.html), and
is the default. The two can differ noticeably for heritability: in about
185 DO mice with several covariates, `h2_trace` was 0.18 by ML and 0.22
by REML for the same data. When comparing with ML estimates from other
software, or when the analysis plan fixes one, set `reml` to match, and
consider reporting both.

## Heritability summaries

`G` is per unit of `2K`, so the genetic covariance among the individuals
measured is `G` times the mean of `diag(2K)` minus the mean of the
off-diagonal of `2K`. Relatedness that all individuals share moves them
together, so it adds no variance among them. The factor depends on the
population: about 1 in BXD strains, 1.75 in the CC, 0.9 in the DO and
0.4 to 0.5 in an F2.
[summary()](https://alexisgarretson.com/qtl2comp/reference/summary.comp_vc.md)
applies that scaling by default and returns the trace heritability
`h2_trace`, its range over log-contrasts, the leading genetic direction
g_max, and pairwise log-ratio heritabilities and genetic correlations,
from
[`compcore::comp_vc_summary()`](https://alexisgarretson.com/compcore/reference/comp_vc_summary.html).

## References

Varadhan R, Roland C (2008). Simple and globally convergent methods for
accelerating the convergence of any EM algorithm. Scandinavian Journal
of Statistics 35:335-353.
[doi:10.1111/j.1467-9469.2007.00585.x](https://doi.org/10.1111/j.1467-9469.2007.00585.x)

## See also

Other scans:
[`comp_strain_response()`](https://alexisgarretson.com/qtl2comp/reference/comp_strain_response.md),
[`plot.comp_coef()`](https://alexisgarretson.com/qtl2comp/reference/plot.comp_coef.md),
[`plot.scan1comp()`](https://alexisgarretson.com/qtl2comp/reference/plot.scan1comp.md),
[`scan1comp()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp.md),
[`scan1comp_coef()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp_coef.md),
[`scan1comp_lr()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp_lr.md),
[`scan1comp_lr_perm()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp_lr_perm.md),
[`scan1comp_perm()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp_perm.md),
[`summary.comp_vc()`](https://alexisgarretson.com/qtl2comp/reference/summary.comp_vc.md)

## Examples

``` r
sim <- sim_comp_cross(n = 80, n_chr = 1, seed = 1)
vc <- est_comp_vc(sim$pheno, sim$kinship[["1"]])
vc
#> Genetic and residual covariance of 4 parts, 80 individuals; REML log-likelihood -342.51 after 351 EM iterations 
#> Heritability of pairwise log-ratios, G / (G + E) as in qtl2::est_herit() (summary() rescales G to the sample):
#>      CM/Fib     CM/Endo    Fib/Endo   CM/Immune  Fib/Immune Endo/Immune 
#>       0.212       0.087       0.039       0.460       0.175       0.366 
# heritability of every pairwise log-ratio
compcore::variation_matrix(vc$G, vc$basis) /
  compcore::variation_matrix(vc$G + vc$E, vc$basis)
#>                CM        Fib       Endo    Immune
#> CM            NaN 0.21161118 0.08744756 0.4600857
#> Fib    0.21161118        NaN 0.03903415 0.1745680
#> Endo   0.08744756 0.03903415        NaN 0.3664767
#> Immune 0.46008569 0.17456803 0.36647667       NaN
```
