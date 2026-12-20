# qtl2comp 0.0.0.9000

* `scan1comp()` and `scan1comp_perm()` take `intcovar`, covariates that
  interact with the QTL, such as diet. `test = "full"` tests the QTL and
  its interaction together, as in `qtl2::scan1()`; `test = "interaction"`
  tests only the QTL-by-covariate terms against an additive QTL. The model
  has no genotype-by-covariate random effect, so polygenic interaction
  inflates the interaction test; the scan warns when replicates of a
  strain are split over the covariate. New `comp_strain_response()` gives
  each strain's response to a treatment as one composition (the Aitchison
  difference of its mean compositions), which `scan1comp()` can map with
  that polygenic interaction in the kinship term.

* New `scan1comp_lr()` scans log-ratios one at a time, alongside the joint
  test of `scan1comp()`: each part against the rest (the default), each
  ilr coordinate of a basis such as a balance basis, or log-ratios chosen
  in advance such as `"periphery/center+corner"`. Each has its own null
  variance components and `alleles - 1` degrees of freedom, so a locus that
  moves a single log-ratio is no longer diluted over all `D - 1`
  coordinates. `scan1comp_lr_perm()` gives permutation thresholds per
  log-ratio and for the maximum over all of them.

* Fixes from a review and corner-case stress tests:
  - A composition with no variation in some log-ratio (every individual
    the same, or two parts in a fixed ratio) is now an error naming the
    log-ratio(s); before, the fit "converged" to a meaningless answer.
  - Covariates that duplicate the intercept or each other, such as one
    0/1 column per sex, are dropped with a message; before, they crashed
    the fit with an `eigen()` error.
  - A marker where every individual carries the same allele now scores 0
    whatever the allele; before, it gave a small nonzero `-log10 p` unless
    the allele was the first founder.
  - `find_marker_genes()` gains `min_lfc = 1`, so genes expressed alike in
    every type (such as Actb) are no longer returned as markers.
  - Clear errors for duplicated ids, infinite phenotypes, missing values in
    `genoprobs`, and missing, asymmetric or all-zero kinship; a warning when
    kinship is not positive semi-definite.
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
