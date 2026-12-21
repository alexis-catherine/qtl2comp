# Plot a composition scan

Plots `-log10 p` along the genome with
[`qtl2::plot_scan1()`](https://rdrr.io/pkg/qtl2/man/plot_scan1.html).

## Usage

``` r
# S3 method for class 'scan1comp'
plot(x, map, col = "#333333", ylab = expression(-log[10] ~ italic(p)), ...)
```

## Arguments

- x:

  Output of
  [`scan1comp()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp.md).

- map:

  Marker map, as used by qtl2.

- col:

  Line colour. Defaults to dark grey, so the joint test never shares a
  colour with a part or a founder in figures that also show those.

- ylab:

  Axis label.

- ...:

  Passed to
  [`qtl2::plot_scan1()`](https://rdrr.io/pkg/qtl2/man/plot_scan1.html),
  for example `bgcolor` for the panel background (qtl2's default is
  `"gray90"`; use `"white"` for a plain background) and `xlab`.
  Positions are in the units of `map`, so label the axis with them, such
  as `xlab = "Chr 1 position (Mb)"` for a physical map.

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
