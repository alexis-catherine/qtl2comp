# qtl2comp 0.0.0.9000

* The genetic covariance is `2K (x) G`, with `K` from
  `qtl2::calc_kinship()`, as in `qtl2::est_herit()` and `qtl2::scan1()`.
  `G` and heritabilities now match qtl2's; scan results do not change.
* The null model is fitted by REML by default (`reml = TRUE`), as in
  `qtl2::est_herit()`; `reml = FALSE` gives ML.
* The X chromosome is scanned, with `Xcovar` from `qtl2::get_x_covar()`
  added to the covariates on X only.
* `find_marker_genes()` and `screen_marker_eqtl()` flag composition QTL
  that coincide with cis or trans eQTL of marker genes, for compositions
  estimated by deconvolution.
* `summary()` of `scan1comp_perm()` output works without loading qtl2.
* `sim_comp_cross()` switches founder about every 5 markers rather than
  30, so its polygenic term no longer shows up as peaks under LOCO
  kinship, and its default QTL is larger (effect 1 rather than 0.6).
  Its polygenic part is drawn with `2K`, so `h2` is on the scale
  `est_comp_vc()` reports.

* First version: `est_comp_vc()`, `scan1comp()`, `scan1comp_perm()`,
  `scan1comp_coef()` and `sim_comp_cross()`, ported from the multivariate
  LMM of the CC DO cell-type composition project (35_mvlmm_ilr.R), with
  compcore transforms and multiplicative zero replacement.
