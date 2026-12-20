# Strain panels

Recombinant inbred panels such as the Collaborative Cross (CC) and BXD
are often phenotyped with several mice per strain. Replicates share
their genotypes exactly, which matters twice in a scan: the kinship
matrix has to tie them together, and permutations have to move whole
strains. This article builds a small CC-like panel by hand and maps a
composition in it.

``` r

library(qtl2comp)
library(compcore)
```

## A simulated panel

Take the marker map and the shape of the genotype probabilities from
[`sim_comp_cross()`](https://alexisgarretson.com/qtl2comp/reference/sim_comp_cross.md),
and give each of 60 inbred strains one mosaic of founder haplotypes per
chromosome, switching founder about every 5 markers. Inbred strains
carry two copies of that haplotype, so their founder probabilities are 0
or 1. The founders take the CC names so that plots use qtl2’s colours.

``` r

base <- sim_comp_cross(n = 60, n_chr = 3, qtl_effect = NULL, seed = 1)
founders <- names(qtl2::CCcolors)
strains <- sub("ind", "S", rownames(base$pheno))

strain_probs <- base$genoprobs
withr::with_seed(5, {
  for (chr in names(strain_probs)) {
    p <- strain_probs[[chr]]
    p[] <- 0
    for (i in seq_len(dim(p)[1])) {
      founder <- sample.int(8, 1)
      for (m in seq_len(dim(p)[3])) {
        if (stats::runif(1) < 1 / 5) founder <- sample.int(8, 1)
        p[i, founder, m] <- 1
      }
    }
    dimnames(p)[1:2] <- list(strains, founders)
    strain_probs[[chr]] <- p
  }
})
attr(strain_probs, "alleles") <- founders
```

Three mice of each strain share the strain’s genotypes. Their ids carry
the strain name.

``` r

n_rep <- 3
mouse_strain <- rep(strains, each = n_rep)
mice <- paste0(mouse_strain, "_", seq_len(n_rep))
names(mouse_strain) <- mice

genoprobs <- strain_probs
for (chr in names(genoprobs)) {
  p <- strain_probs[[chr]][mouse_strain, , , drop = FALSE]
  dimnames(p)[[1]] <- mice
  genoprobs[[chr]] <- p
}
kinship <- qtl2::calc_kinship(genoprobs, "loco")
```

The composition has four cell types. Each strain gets a polygenic value
with covariance from the strain kinship matrix, a QTL in the middle of
chromosome 2 at which the PWK and CAST alleles raise fibroblasts against
endothelial cells (a clr effect of +1 on fibroblasts and -1 on
endothelial cells per strain carrying either allele), and each mouse its
own residual.

``` r

parts <- c(CM = 0.55, Fib = 0.25, Endo = 0.15, Immune = 0.05)
basis <- comp_ilr_basis(4, parts = names(parts))
mu <- as.numeric(comp_ilr(rbind(parts), basis))

K_strain <- qtl2::calc_kinship(strain_probs)
qtl <- dimnames(genoprobs[["2"]])[[3]][25]
fib_endo <- parse_logratios("Fib/Endo", names(parts))
qtl_effect <- crossprod(basis, fib_endo)[, 1]

pheno <- withr::with_seed(2, {
  L <- chol(K_strain + diag(1e-6, nrow(K_strain)))
  polygenic <- crossprod(L, matrix(rnorm(60 * 3), 60)) * sqrt(0.2)
  carrier <- rowSums(strain_probs[["2"]][, c("CAST", "PWK"), qtl])
  strain_value <- polygenic + outer(carrier, qtl_effect)
  Z <- matrix(mu, length(mice), 3, byrow = TRUE) +
    strain_value[mouse_strain, ] +
    matrix(rnorm(length(mice) * 3, sd = sqrt(0.8)), length(mice))
  comp_ilr_inv(Z, basis)
})
rownames(pheno) <- mice
```

## Scan

The scan takes the mouse-level genotypes, phenotypes and LOCO kinship
matrices as they are. In the kinship matrix, replicates of a strain have
the same entries as the strain has with itself, so the genetic part of
the model is shared by the replicates and only the residual differs.

``` r

out <- scan1comp(genoprobs, pheno, kinship)
plot(out, base$map)
```

![](strain-panels_files/figure-html/scan-1.png)

## Permutations by strain

Permuting mice one at a time breaks up the replicates: each permuted
data set has 180 different genotypes where the panel has 60, something
no real panel of these strains could produce, so the null distribution
it gives is not the one the data were drawn from. `perm_blocks` swaps
genotypes between whole strains and keeps the replicates together. Use
at least 1,000 permutations in practice; 100 keep this article quick.

``` r

perm_strain <- scan1comp_perm(genoprobs, pheno, kinship, n_perm = 100,
                              perm_blocks = mouse_strain, seed = 1)
perm_mouse <- scan1comp_perm(genoprobs, pheno, kinship, n_perm = 100,
                             seed = 1)
cbind(by_strain = summary(perm_strain, alpha = c(0.05, 0.1))[, 1],
      by_mouse = summary(perm_mouse, alpha = c(0.05, 0.1))[, 1])
#>      by_strain by_mouse
#> 0.05  3.093913 3.107042
#> 0.1   2.758868 2.779905
qtl2::find_peaks(out, base$map,
                 threshold = summary(perm_strain, alpha = 0.05))
#>   lodindex lodcolumn chr pos      lod
#> 1        1     pheno   2  24 4.600905
```

Here the two thresholds are close, because the mixed model already
accounts for the replicates through the kinship matrix; they need not be
in other designs, and only the strain permutation is justified.

Sixty strains is a small sample for a test with `7 x 3 = 21` degrees of
freedom. The simulated QTL is large, yet over repeated simulations of
this panel its peak ranges from about 2.5 to 4.5 on the `-log10 p`
scale, so expect to detect only large effects in panels of this size.

With `perm_blocks`, `perm_strata` cannot be used as well. In a panel
with mice of both sexes, add sex through `addcovar` as one 0/1 column.

## Founder effects

``` r

peak <- rownames(out)[which.max(out)]
eff <- scan1comp_coef(genoprobs, pheno, kinship, marker = peak)
eff
#> Founder effects on the clr scale at c2m25 on chromosome 2 
#>          CM    Fib   Endo Immune carriers
#> AJ   -0.342  0.091  0.323 -0.073       24
#> B6   -0.201 -0.702  0.510  0.393        9
#> 129   0.008 -0.238  0.372 -0.143       33
#> NOD   0.171 -0.165  0.057 -0.062       33
#> NZO   0.598 -0.099 -0.232 -0.266       15
#> CAST  0.134  0.752 -0.689 -0.196       30
#> PWK  -0.222  0.877 -0.881  0.225       21
#> WSB  -0.146 -0.516  0.540  0.121       15
plot(eff)
```

![](strain-panels_files/figure-html/coef-1.png)

Effects are centred over founders, so the simulated pattern appears as
CAST and PWK above the other six on fibroblasts and below them on
endothelial cells. The difference of two parts’ clr effects is the
effect on that pairwise log-ratio. Both show the pattern here. B6,
carried by three strains, has effects almost as large that are noise.
`carriers` counts mice, so divide by the number of replicates for the
number of strains that carry each allele. However many mice were
phenotyped, an allele carried by three strains has three independent
genotypes behind its effect.

``` r

eff$carriers / n_rep
#>   AJ   B6  129  NOD  NZO CAST  PWK  WSB 
#>    8    3   11   11    5   10    7    5
```

## Strain means

Averaging the replicates of each strain and scanning the strain means is
a common alternative. It loses the information that the spread among
replicates carries about the residual covariance, and the strain means
have a residual variance divided by the number of replicates, which the
model then takes as part of `E`. With equal numbers of replicates per
strain the two approaches give similar tests; with unequal numbers, scan
the mice.
