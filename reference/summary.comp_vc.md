# Heritability summaries of a composition

Summaries of the genetic and residual covariance from
[`est_comp_vc()`](https://alexisgarretson.com/qtl2comp/reference/est_comp_vc.md):
the trace heritability `h2_trace`, its range over log-contrasts, the
leading genetic direction g_max, and the heritability of every pairwise
log-ratio with the genetic correlations among them. See
[`compcore::comp_vc_summary()`](https://alexisgarretson.com/compcore/reference/comp_vc_summary.html)
for each summary.

## Usage

``` r
# S3 method for class 'comp_vc'
summary(
  object,
  sample_scale = TRUE,
  proportions = FALSE,
  subtract_shared = TRUE,
  ...
)
```

## Arguments

- object:

  Output of
  [`est_comp_vc()`](https://alexisgarretson.com/qtl2comp/reference/est_comp_vc.md).

- sample_scale:

  If `TRUE` (default), put `G` on the scale of the sample first; see
  Details.

- proportions:

  If `TRUE`, add heritabilities and genetic correlations of the
  proportions, by
  [`compcore::comp_to_proportion()`](https://alexisgarretson.com/compcore/reference/comp_to_proportion.html)
  over the fitted means of the individuals.

- subtract_shared:

  If `TRUE` (default), leave out the relatedness that all individuals
  share when scaling `G`. `FALSE` gives the scaling used before this
  option was added. Ignored with `sample_scale = FALSE`.

- ...:

  Passed to
  [`compcore::comp_vc_summary()`](https://alexisgarretson.com/compcore/reference/comp_vc_summary.html),
  such as `n_mc`, `seed` or `gmax_ref`.

## Value

A named numeric vector: `h2_trace` (trace heritability, the genetic
share of the total variance of the composition), `h2_min`, `h2_max`,
`gmax_share`, `gmax[part]`, `h2_logratio[a/b]`, `rG_logratio[a/b ~ c/d]`
and, with `proportions`, `h2_prop[part]` and `rG_prop[a/b]`.

## Details

`h2_trace` is `tr(G) / tr(G + E)`. The trace of an ilr-scale covariance
is the sum of the clr variances, the total variance of the composition,
so `h2_trace` is the share of that total that is genetic: one number for
the whole composition, not the heritability of any one log-ratio. It
does not depend on the ilr basis and always lies between `h2_min` and
`h2_max`, the lowest and highest heritability of any log-contrast.

`G` is per unit of `2K`. By default it is first multiplied by the mean
of `diag(2K)` minus the mean of the off-diagonal of `2K`
(`object$kinship_scale - object$kinship_shared`), which puts it on the
scale of the genetic variance among the individuals measured.
Heritabilities are then the share of the variance in the sample that is
genetic. The off-diagonal matters because qtl2's kinship is well above
zero even between unrelated mice, which share founder alleles by chance.
The factor is about 1 in BXD strains, 1.75 in the CC, 0.9 in the DO and
0.4 to 0.5 in an F2.

With `subtract_shared = FALSE`, `G` is multiplied by the mean of
`diag(2K)` alone, as this function did before the option was added: 2 in
inbred strains and about 1 in outbred mice. This counts the relatedness
that all individuals share as variance among them, so it overstates the
genetic share of the variance in the sample. Use it to reproduce earlier
results.

With `sample_scale = FALSE`, `G` is used as fitted, and the heritability
of a log-ratio is `G / (G + E)`, as in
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
#> 0.215935957 0.001348687 0.535225441 
# as fitted, per unit of 2K
summary(vc, sample_scale = FALSE)["h2_trace"]
#>  h2_trace 
#> 0.2411456 
```
