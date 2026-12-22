# Changelog

## qtl2comp 0.0.0.9001

- [`summary()`](https://rdrr.io/r/base/summary.html) of an
  [`est_comp_vc()`](https://alexisgarretson.com/qtl2comp/reference/est_comp_vc.md)
  fit now scales `G` by the mean of `diag(2K)` minus the mean of the
  off-diagonal of `2K`, the genetic variance among the individuals
  measured. It used the mean of `diag(2K)` alone, which gave
  heritabilities that were too high (0.66 for a true 0.5 in simulated
  BXD-like strains). `subtract_shared = FALSE` gives the earlier
  numbers. Refit saved
  [`est_comp_vc()`](https://alexisgarretson.com/qtl2comp/reference/est_comp_vc.md)
  results to use the default.
- The regression tests now run on real BXD data: the baseline 12 h
  dark-period sleep composition (wake, NREM, REM) of 33 BXD lines from
  Diessler et al. (2018), with GeneNetwork genotypes, in a 173 KB test
  fixture built by `data-raw/bxd_sleep_fixture.R`. They check the chr 7
  composition QTL (105.6 Mb, -log10 p 3.66, DBA/2J allele moves time
  from wake to REM) and pinned permutation maxima. They replace the
  skipped tests that waited for deconvolved BXD heart proportions.

Changes from the feedback on the composition QTL rerun (18-19 Dec 2026):

- Scans and permutations are several times faster (about 4 times per
  permutation in DO-sized tests with OpenBLAS). Genotypes are rotated by
  the kinship eigenvectors once per chromosome for all transformed
  traits, instead of once per trait, and the test at every marker is
  solved for all markers together instead of with one
  [`qr()`](https://rdrr.io/r/base/qr.html) per marker. Results agree
  with the previous version to about 1e-14; markers near qr()’s rank
  cut-offs are still computed with
  [`qr()`](https://rdrr.io/r/base/qr.html).
- [`scan1comp()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp.md),
  [`scan1comp_perm()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp_perm.md),
  [`scan1comp_lr()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp_lr.md)
  and
  [`scan1comp_lr_perm()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp_lr_perm.md)
  gain `cores`, to run chromosomes (scans) or permutations in parallel.
  Permutations are now drawn before any is scanned, so results do not
  depend on `cores` and are unchanged for a given `seed`.
- [`scan1comp_perm()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp_perm.md)
  documents how to run permutations in chunks with their own seeds and
  combine them with [`rbind()`](https://rdrr.io/r/base/cbind.html).
- Scan results carry a `converged` attribute (by chromosome; by
  chromosome and log-ratio for
  [`scan1comp_lr()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp_lr.md)),
  null fits record `rel_change`, the relative change in log-likelihood
  at the last iteration, and the non-convergence warning reports it.
- New [`summary()`](https://rdrr.io/r/base/summary.html) method for
  [`est_comp_vc()`](https://alexisgarretson.com/qtl2comp/reference/est_comp_vc.md)
  fits: the trace heritability `h2_trace`, its range, g_max, and
  pairwise log-ratio heritabilities and genetic correlations, from
  [`compcore::comp_vc_summary()`](https://alexisgarretson.com/compcore/reference/comp_vc_summary.html).
  By default `G` is first rescaled by the mean of `diag(2K)`, so
  heritabilities are shares of the variance in the sample;
  `sample_scale = FALSE` keeps the per-`2K` scale of
  [`qtl2::est_herit()`](https://rdrr.io/pkg/qtl2/man/est_herit.html).
  [`est_comp_vc()`](https://alexisgarretson.com/qtl2comp/reference/est_comp_vc.md)
  results gain `fitted` and `kinship_scale`.
- Documentation: REML or ML for scans and heritability, the
  per-chromosome refit of the null model under LOCO kinship, scanning or
  dropping the X chromosome, `find_marker_genes(n_top = Inf)` for a
  wider marker screen, an optimised BLAS, and libuv for the tests on
  Debian and Ubuntu.
- Needs compcore 0.0.0.9002.

## qtl2comp 0.0.0.9000

- New vignette “Gene-by-environment scans” works through the interaction
  test on a simulated BXD-like panel on two diets: why polygenic G×E
  with strain replicates in both environments inflates the mouse-level
  test, and the two fixes
  ([`comp_strain_response()`](https://alexisgarretson.com/qtl2comp/reference/comp_strain_response.md)
  scans and strain-block permutations), with a note on outbred samples.

- [`scan1comp()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp.md)
  and
  [`scan1comp_perm()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp_perm.md)
  take `intcovar`, covariates that interact with the QTL, such as diet.
  `test = "full"` tests the QTL and its interaction together, as in
  [`qtl2::scan1()`](https://rdrr.io/pkg/qtl2/man/scan1.html);
  `test = "interaction"` tests only the QTL-by-covariate terms against
  an additive QTL. The model has no genotype-by-covariate random effect,
  so polygenic interaction inflates the interaction test; the scan warns
  when replicates of a strain are split over the covariate. New
  [`comp_strain_response()`](https://alexisgarretson.com/qtl2comp/reference/comp_strain_response.md)
  gives each strain’s response to a treatment as one composition (the
  Aitchison difference of its mean compositions), which
  [`scan1comp()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp.md)
  can map with that polygenic interaction in the kinship term.

- New
  [`scan1comp_lr()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp_lr.md)
  scans log-ratios one at a time, alongside the joint test of
  [`scan1comp()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp.md):
  each part against the rest (the default), each ilr coordinate of a
  basis such as a balance basis, or log-ratios chosen in advance such as
  `"periphery/center+corner"`. Each has its own null variance components
  and `alleles - 1` degrees of freedom, so a locus that moves a single
  log-ratio is no longer diluted over all `D - 1` coordinates.
  [`scan1comp_lr_perm()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp_lr_perm.md)
  gives permutation thresholds per log-ratio and for the maximum over
  all of them.

- Fixes from a review and corner-case stress tests:

  - A composition with no variation in some log-ratio (every individual
    the same, or two parts in a fixed ratio) is now an error naming the
    log-ratio(s); before, the fit “converged” to a meaningless answer.
  - Covariates that duplicate the intercept or each other, such as one
    0/1 column per sex, are dropped with a message; before, they crashed
    the fit with an [`eigen()`](https://rdrr.io/r/base/eigen.html)
    error.
  - A marker where every individual carries the same allele now scores 0
    whatever the allele; before, it gave a small nonzero `-log10 p`
    unless the allele was the first founder.
  - [`find_marker_genes()`](https://alexisgarretson.com/qtl2comp/reference/find_marker_genes.md)
    gains `min_lfc = 1`, so genes expressed alike in every type (such as
    Actb) are no longer returned as markers.
  - Clear errors for duplicated ids, infinite phenotypes, missing values
    in `genoprobs`, and missing, asymmetric or all-zero kinship; a
    warning when kinship is not positive semi-definite.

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
