# Genome scan of a composition

Scans a composition jointly: at each marker, a likelihood-ratio test of
the founder allele effects on all `D - 1` ilr coordinates at once, in
the multivariate linear mixed model of
[`est_comp_vc()`](https://alexisgarretson.com/qtl2comp/reference/est_comp_vc.md).
The genetic and residual covariance matrices `G` and `E` are fitted once
per chromosome under the null model (with that chromosome's LOCO
kinship, if given) and held fixed across markers, as in GEMMA (Zhou and
Stephens 2014).

## Usage

``` r
scan1comp(
  genoprobs,
  pheno,
  kinship,
  addcovar = NULL,
  Xcovar = NULL,
  intcovar = NULL,
  test = c("full", "interaction"),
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

- addcovar:

  Optional numeric matrix of additive covariates with ids as row names.
  An intercept is always included.

- Xcovar:

  Additive covariates for the X chromosome only, from
  [`qtl2::get_x_covar()`](https://rdrr.io/pkg/qtl2/man/get_x_covar.html).

- intcovar:

  Optional numeric matrix, with individual ids as row names, of
  covariates that interact with the QTL, such as a 0/1 column for diet
  or sex. Columns not already in `addcovar` (by name) are added to it,
  so the null model always contains them.

- test:

  With `intcovar`, which test to report. `"full"`, as in
  [`qtl2::scan1()`](https://rdrr.io/pkg/qtl2/man/scan1.html), tests the
  QTL and its interaction with `intcovar` together against the null
  model, with `(alleles - 1) (1 + m) (D - 1)` degrees of freedom for `m`
  interactive columns. `"interaction"` tests only the QTL-by-covariate
  terms, against the model with an additive QTL, with
  `(alleles - 1) m (D - 1)` degrees of freedom: it asks whether the
  allele effects on the composition differ between, say, diets. Ignored
  without `intcovar`.

- basis:

  ilr basis from
  [`compcore::comp_ilr_basis()`](https://alexisgarretson.com/compcore/reference/comp_ilr_basis.html)
  or
  [`compcore::comp_sbp_basis()`](https://alexisgarretson.com/compcore/reference/comp_sbp_basis.html).
  Defaults to the pivot basis.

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

A matrix with one row per marker and one column, `-log10 p`, of class
`scan1comp` and `scan1`, so that
[`qtl2::find_peaks()`](https://rdrr.io/pkg/qtl2/man/find_peaks.html) and
[plot()](https://alexisgarretson.com/qtl2comp/reference/plot.scan1comp.md)
work on it. `find_peaks()` still calls the values `lod`, and its `drop`
and `prob` intervals treat them as LOD, so read those intervals as
rough. Attributes: `sample_size`, `df` (degrees of freedom by marker),
`basis`, `vc` (the null fit for each chromosome) and `converged` (a
logical vector named by chromosome: whether each null fit converged);
with `intcovar`, also `intcovar` (its column names) and `test`.

## Details

With `G` and `E` fixed, the statistic is chi-square with
`(alleles - 1) (D - 1)` degrees of freedom under the null. Results are
`-log10 p`, not LOD, so they compare across compositions with different
numbers of parts. LOD thresholds from qtl2 scans of single traits do not
apply: with 8 founders and 4 parts (21 degrees of freedom), `-log10 p`
of 4 matches a LOD of about 11.7. Use
[`scan1comp_perm()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp_perm.md)
for thresholds. The test does not depend on the ilr basis: any two bases
give the same values.

Zeros in `pheno` are an error; replace them first with
[`compcore::comp_replace_zeros()`](https://alexisgarretson.com/compcore/reference/comp_replace_zeros.html).
Multiplicative replacement works row by row, so it does not matter which
individuals the scan later drops.

With `intcovar`, the scan adds QTL-by-covariate terms (the genotype
columns times each interactive covariate), as in
[`qtl2::scan1()`](https://rdrr.io/pkg/qtl2/man/scan1.html). `G` and `E`
are still fitted once under the null and shared by all individuals, so
the test assumes the same residual covariance in every group. When a
group, such as a high-fat diet, changes the variance of the composition,
check the result with separate scans in each group.

The model also has no genotype-by-covariate random effect, so polygenic
interaction (strains, or genetically similar individuals, responding
differently to the covariate across the genome) inflates the interaction
test. This is severe when replicates of inbred strains are spread over
both levels of the covariate, and the scan warns then: in BXD mice on
two diets the median interaction statistic was five times its null
expectation. There, either set thresholds with
[`scan1comp_perm()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp_perm.md)
and `perm_blocks` by strain, which keeps that structure, or scan each
strain's response from
[`comp_strain_response()`](https://alexisgarretson.com/qtl2comp/reference/comp_strain_response.md).
In outbred samples, check the calibration of the interaction scan (for
example, the median statistic) before reading its p-values.

The X chromosome is scanned whenever `genoprobs` includes it. To keep to
the autosomes, as is usual alongside univariate qtl2 scans, drop it
first, for example `genoprobs[, setdiff(names(genoprobs), "X")]`. On the
X chromosome, give `Xcovar` from
[`qtl2::get_x_covar()`](https://rdrr.io/pkg/qtl2/man/get_x_covar.html);
its columns are added to the covariates for X only, and the null model
is refitted with them, as in
[`qtl2::scan1()`](https://rdrr.io/pkg/qtl2/man/scan1.html). Use genotype
probabilities (or allele probabilities from
[`qtl2::genoprob_to_alleleprob()`](https://rdrr.io/pkg/qtl2/man/genoprob_to_alleleprob.html))
as for the autosomes; columns that are not identifiable are dropped from
the test, and the degrees of freedom follow.

## Which null fit

With LOCO kinship, `G` and `E` are refitted on every chromosome under
that chromosome's LOCO matrix, as
[`qtl2::scan1()`](https://rdrr.io/pkg/qtl2/man/scan1.html) refits the
variance components for each chromosome. Some implementations fit `G`
and `E` once with the whole-genome kinship and keep them while scanning
each chromosome with its LOCO matrix. That shortcut mixes two kinship
matrices, and in recombinant inbred panels such as the BXD, where one
chromosome's share of the kinship is large, it raised `-log10 p` by up
to 0.7 at a peak. The per-chromosome refit here is the consistent
choice, and
[`scan1comp_perm()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp_perm.md)
reuses the same fits, so thresholds and scans match. Expect some loci
from a fit-once scan to fall just under the threshold. LOCO kinship
itself matters in inbred panels: with one whole-genome kinship, the
chromosome carrying a QTL is partly explained by the kinship and its
peak shrinks.

## REML or ML

`reml = TRUE` (the default) fits `G` and `E` by restricted maximum
likelihood, as
[`qtl2::scan1()`](https://rdrr.io/pkg/qtl2/man/scan1.html) and
[`qtl2::est_herit()`](https://rdrr.io/pkg/qtl2/man/est_herit.html) do.
ML estimates of `G` and `E` are biased downward by the covariates, and
the bias grows with the number of covariates relative to the number of
individuals. The test at each marker is the same likelihood-ratio
statistic either way; only the `G` and `E` it is computed under change.
In practice REML gives slightly lower `-log10 p` (about 0.05 on average
and 0.15 at a peak in 58 CC strains), but
[`scan1comp_perm()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp_perm.md)
thresholds move by about as much, so calls rarely change. Use the same
`reml` for scans and permutations. For heritability, where the choice
changes the estimate more, see
[`est_comp_vc()`](https://alexisgarretson.com/qtl2comp/reference/est_comp_vc.md).

## Convergence

The EM fit of the null model stops when the relative change in
log-likelihood falls below `tol`, or after `max_iter` iterations. A fit
that stops at `max_iter` gives a warning that reports its last relative
change; the scan goes on with the last iterate. The `converged`
attribute of the result records the status of each chromosome, and
`attr(x, "vc")[[chr]]$rel_change` the last change. A change within a few
times `tol` makes no visible difference; if it is much larger, raise
`max_iter`.

## Speed

The null model is fitted once per chromosome (once in all with a single
kinship matrix). The test at every marker is then a few matrix products
shared across markers, so scans and permutations are dominated by
multiplying genotype probabilities by the kinship eigenvectors. An
optimised BLAS (OpenBLAS, Apple Accelerate or MKL) makes that several
times faster than R's reference BLAS. `cores` spreads the chromosomes
over several processes; set the BLAS to one thread when you do (for
OpenBLAS, `OPENBLAS_NUM_THREADS=1`).

## References

Zhou X, Stephens M (2014). Efficient multivariate linear mixed model
algorithms for genome-wide association studies. Nature Methods
11:407-409. [doi:10.1038/nmeth.2848](https://doi.org/10.1038/nmeth.2848)

## See also

Other scans:
[`comp_strain_response()`](https://alexisgarretson.com/qtl2comp/reference/comp_strain_response.md),
[`est_comp_vc()`](https://alexisgarretson.com/qtl2comp/reference/est_comp_vc.md),
[`plot.comp_coef()`](https://alexisgarretson.com/qtl2comp/reference/plot.comp_coef.md),
[`plot.scan1comp()`](https://alexisgarretson.com/qtl2comp/reference/plot.scan1comp.md),
[`scan1comp_coef()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp_coef.md),
[`scan1comp_lr()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp_lr.md),
[`scan1comp_lr_perm()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp_lr_perm.md),
[`scan1comp_perm()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp_perm.md),
[`summary.comp_vc()`](https://alexisgarretson.com/qtl2comp/reference/summary.comp_vc.md)

## Examples

``` r
sim <- sim_comp_cross(n = 100, n_chr = 2, seed = 1)
out <- scan1comp(sim$genoprobs, sim$pheno, sim$kinship)
qtl2::find_peaks(out, sim$map, threshold = 3)
#>   lodindex lodcolumn chr pos      lod
#> 1        1     pheno   1  24 3.724869
plot(out, sim$map)


# A QTL-by-group interaction test
group <- matrix(rep(0:1, 50), dimnames = list(rownames(sim$pheno), "group"))
int <- scan1comp(sim$genoprobs, sim$pheno, sim$kinship, intcovar = group,
                 test = "interaction")
```
