# Plot founder effects on a composition

Bar chart of the clr effect of each founder allele on each part. With
eight founders the bars use qtl2's colour-blind-friendly
[qtl2::CCcolors](https://rdrr.io/pkg/qtl2/man/CCcolors.html).

## Usage

``` r
# S3 method for class 'comp_coef'
plot(x, col = NULL, ...)
```

## Arguments

- x:

  Output of
  [`scan1comp_coef()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp_coef.md).

- col:

  Colours, one per founder. Defaults to
  [qtl2::CCcolors](https://rdrr.io/pkg/qtl2/man/CCcolors.html) with
  eight founders and Paul Tol's muted palette otherwise.

- ...:

  Passed to
  [`graphics::barplot()`](https://rdrr.io/r/graphics/barplot.html).

## Value

Nothing; draws a plot.

## See also

Other scans:
[`comp_strain_response()`](https://alexisgarretson.com/qtl2comp/reference/comp_strain_response.md),
[`est_comp_vc()`](https://alexisgarretson.com/qtl2comp/reference/est_comp_vc.md),
[`plot.scan1comp()`](https://alexisgarretson.com/qtl2comp/reference/plot.scan1comp.md),
[`scan1comp()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp.md),
[`scan1comp_coef()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp_coef.md),
[`scan1comp_lr()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp_lr.md),
[`scan1comp_lr_perm()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp_lr_perm.md),
[`scan1comp_perm()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp_perm.md),
[`summary.comp_vc()`](https://alexisgarretson.com/qtl2comp/reference/summary.comp_vc.md)
