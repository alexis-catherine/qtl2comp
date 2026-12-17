# Changelog

## qtl2comp 0.0.0.9000

- The genetic covariance is `2K (x) G`, with `K` from
  [`qtl2::calc_kinship()`](https://rdrr.io/pkg/qtl2/man/calc_kinship.html),
  as in
  [`qtl2::est_herit()`](https://rdrr.io/pkg/qtl2/man/est_herit.html) and
  [`qtl2::scan1()`](https://rdrr.io/pkg/qtl2/man/scan1.html). `G` and
  heritabilities now match qtl2’s; scan results do not change.

- The null model is fitted by REML by default (`reml = TRUE`), as in
  [`qtl2::est_herit()`](https://rdrr.io/pkg/qtl2/man/est_herit.html);
  `reml = FALSE` gives ML.

- The X chromosome is scanned, with `Xcovar` from
  [`qtl2::get_x_covar()`](https://rdrr.io/pkg/qtl2/man/get_x_covar.html)
  added to the covariates on X only.

- [`find_marker_genes()`](https://alexisgarretson.com/qtl2comp/reference/find_marker_genes.md)
  and
  [`screen_marker_eqtl()`](https://alexisgarretson.com/qtl2comp/reference/screen_marker_eqtl.md)
  flag composition QTL that coincide with cis or trans eQTL of marker
  genes, for compositions estimated by deconvolution.

- [`summary()`](https://rdrr.io/r/base/summary.html) of
  [`scan1comp_perm()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp_perm.md)
  output works without loading qtl2.

- [`sim_comp_cross()`](https://alexisgarretson.com/qtl2comp/reference/sim_comp_cross.md)
  switches founder about every 5 markers rather than 30, so its
  polygenic term no longer shows up as peaks under LOCO kinship, and its
  default QTL is larger (effect 1 rather than 0.6). Its polygenic part
  is drawn with `2K`, so `h2` is on the scale
  [`est_comp_vc()`](https://alexisgarretson.com/qtl2comp/reference/est_comp_vc.md)
  reports.

- First version:
  [`est_comp_vc()`](https://alexisgarretson.com/qtl2comp/reference/est_comp_vc.md),
  [`scan1comp()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp.md),
  [`scan1comp_perm()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp_perm.md),
  [`scan1comp_coef()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp_coef.md)
  and
  [`sim_comp_cross()`](https://alexisgarretson.com/qtl2comp/reference/sim_comp_cross.md),
  ported from the multivariate LMM of the CC DO cell-type composition
  project (35_mvlmm_ilr.R), with compcore transforms and multiplicative
  zero replacement.
