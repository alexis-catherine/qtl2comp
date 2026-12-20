# Heritability summaries of a composition

Summaries of the genetic and residual covariance from
[`est_comp_vc()`](https://alexisgarretson.com/qtl2comp/reference/est_comp_vc.md):
total compositional heritability, its range over log-contrasts, the
leading genetic direction, and the heritability of every pairwise
log-ratio with the genetic correlations among them. See
[`compcore::comp_vc_summary()`](https://alexisgarretson.com/compcore/reference/comp_vc_summary.html)
for each summary.

## Usage

``` r
# S3 method for class 'comp_vc'
summary(object, sample_scale = TRUE, proportions = FALSE, ...)
```

## Arguments

- object:

  Output of
  [`est_comp_vc()`](https://alexisgarretson.com/qtl2comp/reference/est_comp_vc.md).

- sample_scale:

  If `TRUE` (default), multiply `G` by the mean of `diag(2K)` first; see
  Details.

- proportions:

  If `TRUE`, add heritabilities and genetic correlations of the
  proportions, by
  [`compcore::comp_to_proportion()`](https://alexisgarretson.com/compcore/reference/comp_to_proportion.html)
  over the fitted means of the individuals.

- ...:

  Passed to
  [`compcore::comp_vc_summary()`](https://alexisgarretson.com/compcore/reference/comp_vc_summary.html),
  such as `n_mc`, `seed` or `gmax_ref`.

## Value

A named numeric vector: `h2_trace` (total compositional heritability),
`h2_min`, `h2_max`, `gmax_share`, `gmax[part]`, `h2_logratio[a/b]`,
`rG_logratio[a/b ~ c/d]` and, with `proportions`, `h2_prop[part]` and
`rG_prop[a/b]`.

## Details

`G` is per unit of `2K`. By default it is first multiplied by the mean
of `diag(2K)` (`object$kinship_scale`), which puts it on the scale of
the genetic variance among the individuals measured. Heritabilities are
then the share of the variance in the sample that is genetic, as
commonly reported. In outbred mice the factor is close to 1 and changes
little; in inbred strains it is 2, and the heritabilities rise
accordingly. With `sample_scale = FALSE`, `G` is used as fitted, and the
heritability of a log-ratio is `G / (G + E)`, as in
[`print()`](https://rdrr.io/r/base/print.html) and in
[`qtl2::est_herit()`](https://rdrr.io/pkg/qtl2/man/est_herit.html) for a
single trait.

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
[`scan1comp_perm()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp_perm.md)

## Examples

``` r
sim <- sim_comp_cross(n = 80, n_chr = 1, seed = 1)
vc <- est_comp_vc(sim$pheno, sim$kinship[["1"]])
s <- summary(vc)
s[c("h2_trace", "h2_min", "h2_max")]
#>    h2_trace      h2_min      h2_max 
#> 0.261795282 0.001736019 0.597241894 
# as fitted, per unit of 2K
summary(vc, sample_scale = FALSE)["h2_trace"]
#>  h2_trace 
#> 0.2411456 
```
