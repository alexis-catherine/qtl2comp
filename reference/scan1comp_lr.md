# Genome scans of single log-ratios of a composition

Scans log-ratios of a composition one at a time, to run alongside the
joint test of
[`scan1comp()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp.md).
The joint test spends `(alleles - 1) (D - 1)` degrees of freedom at
every marker. That is the right test for a locus that shifts the whole
composition. It loses power, though, for a locus that moves a single
log-ratio, because the other coordinates then add degrees of freedom but
no signal. A scan of that one log-ratio tests it with `alleles - 1`
degrees of freedom.

## Usage

``` r
scan1comp_lr(
  genoprobs,
  pheno,
  kinship,
  logratios = "parts",
  addcovar = NULL,
  Xcovar = NULL,
  basis = NULL,
  reml = TRUE,
  max_iter = 2000,
  tol = 1e-08,
  cores = 1
)
```

## Arguments

- genoprobs:

  Genotype or allele probabilities from
  [`qtl2::calc_genoprob()`](https://rdrr.io/pkg/qtl2/man/calc_genoprob.html)
  or
  [`qtl2::genoprob_to_alleleprob()`](https://rdrr.io/pkg/qtl2/man/genoprob_to_alleleprob.html).

- pheno:

  Matrix of proportions, one row per individual (ids as row names) and
  one column per part. Rows are closed to sum to 1. Zeros are an error:
  replace them first with
  [`compcore::comp_replace_zeros()`](https://alexisgarretson.com/compcore/reference/comp_replace_zeros.html).

- kinship:

  Kinship matrix, or a list of LOCO kinship matrices named by
  chromosome, as from
  [`qtl2::calc_kinship()`](https://rdrr.io/pkg/qtl2/man/calc_kinship.html).

- logratios:

  What to scan: `"parts"`, `"coords"`, a character vector of log-ratios,
  or a matrix of clr weights. See Details.

- addcovar:

  Optional numeric matrix of additive covariates with ids as row names.
  An intercept is always included.

- Xcovar:

  Additive covariates for the X chromosome only, from
  [`qtl2::get_x_covar()`](https://rdrr.io/pkg/qtl2/man/get_x_covar.html).

- basis:

  ilr basis for `logratios = "coords"`, from
  [`compcore::comp_ilr_basis()`](https://alexisgarretson.com/compcore/reference/comp_ilr_basis.html)
  or
  [`compcore::comp_sbp_basis()`](https://alexisgarretson.com/compcore/reference/comp_sbp_basis.html).
  Defaults to the pivot basis. Ignored otherwise.

- reml:

  If `TRUE` (default), fit by REML; otherwise by ML.

- max_iter, tol:

  Maximum EM iterations, and the relative change in log-likelihood that
  counts as converged.

- cores:

  Number of cores to run chromosomes on; 0 means all. Uses forked
  processes on Linux and macOS and a socket cluster on Windows. Results
  do not depend on it.

## Value

A matrix with one row per marker and one column of `-log10 p` per
log-ratio, of class `scan1comp` and `scan1`, so that
[`qtl2::find_peaks()`](https://rdrr.io/pkg/qtl2/man/find_peaks.html) and
[plot()](https://alexisgarretson.com/qtl2comp/reference/plot.scan1comp.md)
(with `lodcolumn`) work on it; as for
[`scan1comp()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp.md),
the values are not LOD scores. Attributes: `sample_size`, `df` (a matrix
of degrees of freedom by marker and log-ratio), `weights` (the clr
weights of each log-ratio), `logratios` (the log-ratio values used, one
column per log-ratio, for follow-up with
[`qtl2::scan1coef()`](https://rdrr.io/pkg/qtl2/man/scan1coef.html) or
[`qtl2::est_herit()`](https://rdrr.io/pkg/qtl2/man/est_herit.html)),
`vc`, the null fit of each log-ratio on each chromosome, and
`converged`, a logical matrix (chromosomes by log-ratios) of whether
each null fit converged.

## Details

`logratios` chooses what to scan:

- `"parts"` (the default): each part against the geometric mean of all
  the others, `log(x_j / g(rest))`, one scan per part. These are the
  centred log-ratios, rescaled. Unlike a scan of each proportion, they
  do not share a common denominator that closure forces to move.

- `"coords"`: each ilr coordinate of `basis`. With a balance basis from
  [`compcore::comp_sbp_basis()`](https://alexisgarretson.com/compcore/reference/comp_sbp_basis.html),
  each coordinate is a split of the parts chosen for its meaning, such
  as myeloid against lymphoid cells.

- A character vector of log-ratios, such as
  `c("periphery/center+corner", "center/corner")`, parsed by
  [`compcore::parse_logratios()`](https://alexisgarretson.com/compcore/reference/parse_logratios.html):
  `log(g(numerator) / g(denominator))`.

- A numeric matrix of clr weights with one row per part (named after the
  parts) and one column per log-ratio. Each column must sum to zero.

Each log-ratio is its own trait: a univariate linear mixed model, with
its own genetic and residual variances fitted by REML (or ML) on each
chromosome under the null, as
[`qtl2::scan1()`](https://rdrr.io/pkg/qtl2/man/scan1.html) does for a
single phenotype. The statistic at each marker is a likelihood-ratio
test with the variances held fixed, chi-square with `alleles - 1`
degrees of freedom, reported as `-log10 p` as in
[`scan1comp()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp.md).

These scans are several tests at every marker, and the log-ratios are
correlated, so a genome-wide threshold has to cover all of them at once.
[`scan1comp_lr_perm()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp_lr_perm.md)
gives it: the `max` column of its result is the largest `-log10 p` over
every log-ratio and the whole genome in each permutation. Choose the
log-ratios before looking at the scans; a log-ratio picked because it
peaks is not covered by any threshold.

Unlike the joint test, scans of `"coords"` depend on the basis, and a
locus whose effect lies between coordinates is split over them. Report
them as a complement to
[`scan1comp()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp.md),
not instead of it.

## See also

Other scans:
[`comp_strain_response()`](https://alexisgarretson.com/qtl2comp/reference/comp_strain_response.md),
[`est_comp_vc()`](https://alexisgarretson.com/qtl2comp/reference/est_comp_vc.md),
[`plot.comp_coef()`](https://alexisgarretson.com/qtl2comp/reference/plot.comp_coef.md),
[`plot.scan1comp()`](https://alexisgarretson.com/qtl2comp/reference/plot.scan1comp.md),
[`scan1comp()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp.md),
[`scan1comp_coef()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp_coef.md),
[`scan1comp_lr_perm()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp_lr_perm.md),
[`scan1comp_perm()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp_perm.md),
[`summary.comp_vc()`](https://alexisgarretson.com/qtl2comp/reference/summary.comp_vc.md)

## Examples

``` r
sim <- sim_comp_cross(n = 100, n_chr = 2, seed = 1)
# each part against the rest
out <- scan1comp_lr(sim$genoprobs, sim$pheno, sim$kinship)
qtl2::find_peaks(out, sim$map, threshold = 3)
#>   lodindex   lodcolumn chr pos      lod
#> 1        1     CM/rest   1  24 4.705344
#> 2        4 Immune/rest   2  36 3.040236
# one balance chosen in advance
bal <- scan1comp_lr(sim$genoprobs, sim$pheno, sim$kinship,
                    logratios = "CM/Fib+Endo+Immune")
plot(bal, sim$map)
```
