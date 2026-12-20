# Per-strain response of a composition to a treatment

For inbred strains measured under two conditions, such as BXD strains on
chow and on a high-fat diet, returns each strain's response as one
composition: the Aitchison difference `closure(m1 / m0)` of its
geometric-mean compositions under the second and first condition. Its
ilr coordinates are the differences of the strains' mean ilr
coordinates, so scanning it with
[`scan1comp()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp.md)
tests QTL-by-treatment interaction at the strain level, where polygenic
strain-by-treatment variance enters through the kinship term.

## Usage

``` r
comp_strain_response(pheno, strain, group)
```

## Arguments

- pheno:

  Numeric matrix of compositions, one row per individual, with
  individual ids as row names. Zeros are an error.

- strain:

  Vector, named by individual, of strain labels.

- group:

  Vector, named by individual, of the two conditions. The response is
  the second level relative to the first (factor levels, or sorted
  unique values).

## Value

A matrix of compositions with one row per strain measured under both
conditions, named by strain, with attribute `n` (individuals per strain
and condition). Strains measured under only one condition are dropped
with a message.

## Details

This is the safer test when replicates of a strain are spread over both
conditions: the mouse-level `scan1comp(intcovar = )` model has no
genotype-by-covariate random effect, so polygenic interaction inflates
its test.

## See also

Other scans:
[`est_comp_vc()`](https://alexisgarretson.com/qtl2comp/reference/est_comp_vc.md),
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
p <- matrix(c(0.5, 0.3, 0.2), 8, 3, byrow = TRUE,
            dimnames = list(paste0("m", 1:8), c("a", "b", "c")))
p[5:8, 1] <- 0.7
strain <- setNames(rep(c("s1", "s2"), 4), rownames(p))
diet <- setNames(rep(c("chow", "hfd"), each = 4), rownames(p))
comp_strain_response(p, strain, diet)
#>            a         b         c
#> s1 0.4117647 0.2941176 0.2941176
#> s2 0.4117647 0.2941176 0.2941176
#> attr(,"n")
#>     
#>      chow hfd
#>   s1    2   2
#>   s2    2   2
```
