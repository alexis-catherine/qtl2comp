# Get started

qtl2comp maps QTL for compositional traits, such as cell-type
proportions from deconvolved expression data, in populations analysed
with R/qtl2. A composition of `D` parts is mapped to `D - 1` isometric
log-ratio (ilr) coordinates with compcore and scanned jointly with a
multivariate linear mixed model.

``` r

library(qtl2comp)
```

## Data

[`sim_comp_cross()`](https://alexisgarretson.com/qtl2comp/reference/sim_comp_cross.md)
makes a small data set in the shape qtl2 uses: allele probabilities by
chromosome, a marker map, LOCO kinship matrices and a matrix of
proportions with individual ids as row names. It has one QTL in the
middle of chromosome 1, at which founders A and B raise the share of
cardiomyocytes against the other cell types.

``` r

sim <- sim_comp_cross(n = 200, n_chr = 3, seed = 1)
round(head(sim$pheno), 3)
#>         CM   Fib  Endo Immune
#> ind1 0.511 0.107 0.226  0.156
#> ind2 0.726 0.210 0.040  0.024
#> ind3 0.921 0.020 0.039  0.020
#> ind4 0.554 0.351 0.065  0.030
#> ind5 0.554 0.219 0.191  0.036
#> ind6 0.534 0.029 0.348  0.089
```

Log-ratios need positive parts. With real data, replace zeros first. The
multiplicative method works row by row, so later subsetting does not
change it.

``` r

pheno <- compcore::comp_replace_zeros(pheno, delta = 1e-3)
```

Zeros in deconvolved proportions reflect estimation error rather than a
missing count, so check that peaks hold over a few values of `delta`.
Deconvolution output often has no exact zeros but a floor of tiny
values, such as 1e-6. No error is raised, yet those values give extreme
log-ratios that can drive a peak; `below_delta = TRUE` treats every
value below `delta` as a zero, so compare scans with and without it.
[`vignette("compositional-primer", package = "compcore")`](https://alexisgarretson.com/compcore/articles/compositional-primer.html),
section 7, shows how much `delta` can change log-ratio variances.

Covariates go in `addcovar`, a numeric matrix with individual ids as row
names, as in qtl2. The model always has an intercept, so code a factor
such as sex as one 0/1 column; a column that duplicates the intercept or
another column, such as a second column for the other sex, is dropped
with a message. A composition in which some log-ratio does not vary,
such as two parts in a fixed ratio, is an error that names that
log-ratio.

## Scan

[`scan1comp()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp.md)
fits the genetic and residual covariance matrices of the ilr coordinates
once per chromosome, by REML under the null model with that chromosome’s
LOCO kinship, then tests the founder effects on all coordinates jointly
at each marker. Results are `-log10 p`, with `(alleles - 1)(D - 1)`
degrees of freedom. The X chromosome is scanned whenever `genoprobs`
includes it, so either pass `Xcovar = qtl2::get_x_covar(cross)` (used on
X only) or, to keep to the autosomes as most univariate scans do, drop X
first with `genoprobs[, setdiff(names(genoprobs), "X")]`. A message says
when X is scanned without `Xcovar`, but it is easy to miss in a long
log.

Two choices change the numbers a little, and are worth stating in a
methods section. The variance components are fitted by REML
(`reml = TRUE`, the default), as in
[`qtl2::scan1()`](https://rdrr.io/pkg/qtl2/man/scan1.html); ML gives
slightly higher `-log10 p` and slightly higher permutation thresholds.
And with LOCO kinship they are refitted on every chromosome, again as in
[`qtl2::scan1()`](https://rdrr.io/pkg/qtl2/man/scan1.html), rather than
fitted once with the whole-genome kinship as some mvLMM code does; in
recombinant inbred panels the fit-once shortcut can inflate peaks by
several tenths.
[`?scan1comp`](https://alexisgarretson.com/qtl2comp/reference/scan1comp.md)
has the details. Whichever you choose, use the same for the scan and the
permutations.

``` r

out <- scan1comp(sim$genoprobs, sim$pheno, sim$kinship)
plot(out, sim$map)
```

![](qtl2comp_files/figure-html/unnamed-chunk-5-1.png)

`-log10 p` is not a LOD score, and the two can be far apart. A LOD of
`L` is a likelihood-ratio statistic of `2 log(10) L`, so the same
`-log10 p` needs a larger LOD the more degrees of freedom the test has.
Here is the LOD that matches `-log10 p` of 4 and of 6 with 8 founders:

``` r

df <- c(`one log-ratio` = 7, `3 parts` = 14, `4 parts` = 21)
lod_for <- function(neglog10p) {
  stats::qchisq(10^-neglog10p, df, lower.tail = FALSE) / (2 * log(10))
}
round(rbind(`-log10 p = 4` = lod_for(4), `-log10 p = 6` = lod_for(6)), 1)
#>              one log-ratio 3 parts 4 parts
#> -log10 p = 4           6.5     9.2    11.7
#> -log10 p = 6           8.8    11.9    14.6
```

So LOD thresholds from qtl2 scans of single traits, such as 6 to 8 in DO
mice, do not apply to
[`scan1comp()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp.md)
output; use the permutation thresholds below.
[`qtl2::find_peaks()`](https://rdrr.io/pkg/qtl2/man/find_peaks.html)
still names its column `lod`, and its `drop` and `prob` intervals treat
the values as LOD, so read them as rough.

The result does not depend on the ilr basis. A balance basis built for
its meaning gives the same values as the default pivot basis, up to the
convergence tolerance of the fit.

``` r

partition <- cbind(c(1, -1, -1, -1), c(0, 1, 1, -1), c(0, 1, -1, 0))
rownames(partition) <- colnames(sim$pheno)
balance <- compcore::comp_sbp_basis(partition)
out_b <- scan1comp(sim$genoprobs, sim$pheno, sim$kinship, basis = balance)
max(abs(unclass(out_b) - unclass(out)))
#> [1] 0.001239304
```

## Thresholds

Genome-wide thresholds come from permutations; use at least 1,000. In
related samples, such as DO mice from several generations, permuting
genotype rows is only approximate. With replicates of inbred strains,
pass `perm_blocks` so that whole strains are permuted.

``` r

perm <- scan1comp_perm(sim$genoprobs, sim$pheno, sim$kinship, n_perm = 50,
                       seed = 1)
thr <- summary(perm, alpha = 0.05)
qtl2::find_peaks(out, sim$map, threshold = thr)
#>   lodindex lodcolumn chr pos      lod
#> 1        1     pheno   1  23 8.063166
```

Large runs are easier in chunks: give each chunk its own seed, save it
as it finishes, and combine the chunks with
[`rbind()`](https://rdrr.io/r/base/cbind.html). A restart then picks up
from the last chunk saved. `cores` runs permutations in parallel, with
the same result as on one core.

``` r

chunks <- lapply(1:2, function(k) {
  scan1comp_perm(sim$genoprobs, sim$pheno, sim$kinship, n_perm = 25,
                 seed = 35000 + k)
})
perm_all <- do.call(rbind, chunks)
dim(perm_all)
#> [1] 50  1
```

Most of the time goes into multiplying genotype probabilities by the
kinship eigenvectors, so an optimised BLAS (OpenBLAS, Apple Accelerate
or MKL) speeds scans and permutations up several times over R’s
reference BLAS. With `cores` above 1, set the BLAS to one thread
(`OPENBLAS_NUM_THREADS=1` for OpenBLAS) so the processes do not compete.

## Single log-ratios

The joint test spreads its degrees of freedom over every way the
composition can change. When a locus may move only one part against the
rest, or a balance chosen in advance,
[`scan1comp_lr()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp_lr.md)
scans those log-ratios one at a time, each with `alleles - 1` degrees of
freedom, and
[`scan1comp_lr_perm()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp_lr_perm.md)
gives thresholds that cover all of them. Report them beside the joint
scan;
[`vignette("joint-scans")`](https://alexisgarretson.com/qtl2comp/articles/joint-scans.md)
shows both.

``` r

by_part <- scan1comp_lr(sim$genoprobs, sim$pheno, sim$kinship)
round(apply(by_part, 2, max), 2)
#>     CM/rest    Fib/rest   Endo/rest Immune/rest 
#>       10.48        2.57        3.01        3.43
```

## Founder effects

[`scan1comp_coef()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp_coef.md)
estimates the founder effects at a marker and maps them to centred
log-ratio (clr) effects, `V beta`, which do not depend on the basis. The
difference between two parts’ clr effects is the effect on that pairwise
log-ratio. `carriers` counts the individuals carrying each founder
allele, worth checking before trusting a rare allele’s effect.

When the proportions come from deconvolution, check each peak for
marker-gene eQTL; see
[`vignette("marker-screen")`](https://alexisgarretson.com/qtl2comp/articles/marker-screen.md).

``` r

peak <- rownames(out)[which.max(out)]
eff <- scan1comp_coef(sim$genoprobs, sim$pheno, sim$kinship, marker = peak)
eff
#> Founder effects on the clr scale at c1m24 on chromosome 1 
#>       CM    Fib   Endo Immune carriers
#> A  1.572 -0.379 -0.682 -0.511       51
#> B  1.220 -0.542 -0.346 -0.331       45
#> C -0.569  0.455  0.328 -0.215       43
#> D -0.867  0.252  0.092  0.524       41
#> E  0.205 -0.040 -0.080 -0.085       47
#> F -0.460  0.350  0.608 -0.499       46
#> G -0.250 -0.254 -0.184  0.689       62
#> H -0.850  0.158  0.264  0.429       44
plot(eff)
```

![](qtl2comp_files/figure-html/unnamed-chunk-9-1.png)

## Further reading

- [`vignette("joint-scans")`](https://alexisgarretson.com/qtl2comp/articles/joint-scans.md)
  compares the joint scan with one scan per part, and with scans of
  single log-ratios from
  [`scan1comp_lr()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp_lr.md).
- [`vignette("heritability")`](https://alexisgarretson.com/qtl2comp/articles/heritability.md)
  turns the null fit into heritabilities and genetic correlations on the
  log-ratio and proportion scales.
- [`vignette("strain-panels")`](https://alexisgarretson.com/qtl2comp/articles/strain-panels.md)
  maps a composition in a panel of inbred strains with replicate mice,
  with permutations by strain.
- [`vignette("marker-screen")`](https://alexisgarretson.com/qtl2comp/articles/marker-screen.md)
  checks peaks in deconvolved proportions for marker-gene eQTL.
