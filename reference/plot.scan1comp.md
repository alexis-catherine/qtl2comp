# Plot a composition scan

Plots `-log10 p` along the genome with
[`qtl2::plot_scan1()`](https://rdrr.io/pkg/qtl2/man/plot_scan1.html).

## Usage

``` r
# S3 method for class 'scan1comp'
plot(x, map, col = "#332288", ylab = expression(-log[10] ~ italic(p)), ...)
```

## Arguments

- x:

  Output of
  [`scan1comp()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp.md).

- map:

  Marker map, as used by qtl2.

- col:

  Line colour.

- ylab:

  Axis label.

- ...:

  Passed to
  [`qtl2::plot_scan1()`](https://rdrr.io/pkg/qtl2/man/plot_scan1.html).

## Value

Nothing; draws a plot.

## See also

Other scans:
[`comp_strain_response()`](https://alexisgarretson.com/qtl2comp/reference/comp_strain_response.md),
[`est_comp_vc()`](https://alexisgarretson.com/qtl2comp/reference/est_comp_vc.md),
[`plot.comp_coef()`](https://alexisgarretson.com/qtl2comp/reference/plot.comp_coef.md),
[`scan1comp()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp.md),
[`scan1comp_coef()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp_coef.md),
[`scan1comp_lr()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp_lr.md),
[`scan1comp_lr_perm()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp_lr_perm.md),
[`scan1comp_perm()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp_perm.md),
[`summary.comp_vc()`](https://alexisgarretson.com/qtl2comp/reference/summary.comp_vc.md)
