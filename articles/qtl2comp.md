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
[`vignette("compositional-primer", package = "compcore")`](https://alexisgarretson.com/compcore/articles/compositional-primer.html)
shows how much `delta` can change log-ratio variances.

## Scan

[`scan1comp()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp.md)
fits the genetic and residual covariance matrices of the ilr coordinates
once per chromosome, by REML under the null model with that chromosome’s
LOCO kinship, then tests the founder effects on all coordinates jointly
at each marker. Results are `-log10 p`, with `(alleles - 1)(D - 1)`
degrees of freedom. For the X chromosome, pass
`Xcovar = qtl2::get_x_covar(cross)`; those covariates are used on X
only.

``` r

out <- scan1comp(sim$genoprobs, sim$pheno, sim$kinship)
plot(out, sim$map)
```

![](qtl2comp_files/figure-html/unnamed-chunk-5-1.png)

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

![](qtl2comp_files/figure-html/unnamed-chunk-8-1.png)

## Further reading

- [`vignette("joint-scans")`](https://alexisgarretson.com/qtl2comp/articles/joint-scans.md)
  compares the joint scan with one scan per part.
- [`vignette("heritability")`](https://alexisgarretson.com/qtl2comp/articles/heritability.md)
  turns the null fit into heritabilities and genetic correlations on the
  log-ratio and proportion scales.
- [`vignette("strain-panels")`](https://alexisgarretson.com/qtl2comp/articles/strain-panels.md)
  maps a composition in a panel of inbred strains with replicate mice,
  with permutations by strain.
- [`vignette("marker-screen")`](https://alexisgarretson.com/qtl2comp/articles/marker-screen.md)
  checks peaks in deconvolved proportions for marker-gene eQTL.
