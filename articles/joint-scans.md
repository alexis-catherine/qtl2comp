# Joint and single-part scans

The usual way to map a composition is one scan per part, each proportion
treated as its own trait. This article runs those scans with
[`qtl2::scan1()`](https://rdrr.io/pkg/qtl2/man/scan1.html) beside the
joint scan of
[`scan1comp()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp.md)
on the same data, to show what the joint test changes.

``` r

library(qtl2comp)
library(compcore)
sim <- sim_comp_cross(n = 200, n_chr = 3, seed = 1)
```

In the simulation, founders A and B at the middle of chromosome 1 raise
the first pivot coordinate, cardiomyocytes against the other three cell
types.

## One scan per part

Scan each proportion as a separate trait with qtl2’s linear mixed model
and LOCO kinship. qtl2 reports LOD scores; converting them to `-log10 p`
with 7 degrees of freedom (8 founders) puts them on the scale of
[`scan1comp()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp.md).

``` r

single <- qtl2::scan1(sim$genoprobs, sim$pheno, sim$kinship)
lod_to_p <- function(lod, df) {
  -stats::pchisq(2 * log(10) * lod, df, lower.tail = FALSE,
                 log.p = TRUE) / log(10)
}
single_p <- single
single_p[] <- lod_to_p(single, df = 7)

tol <- c("#332288", "#88CCEE", "#44AA99", "#CC6677")
ylim <- c(0, max(single_p) * 1.05)
for (j in 1:4) {
  qtl2::plot_scan1(single_p, sim$map, lodcolumn = j, col = tol[j],
                   add = j > 1, ylim = ylim,
                   ylab = expression(-log[10]~italic(p)))
}
graphics::legend("topright", colnames(sim$pheno), col = tol, lwd = 2,
                 bty = "n", ncol = 4)
```

![](joint-scans_files/figure-html/single-1.png)

The QTL appears in several parts. Closure forces it: when cardiomyocytes
go up, the other shares must go down, so a single locus gives a peak in
more than one proportion, and the four scans are views of one signal
rather than separate findings. They are also four tests at every marker,
and a genome-wide threshold has to allow for that.

## One joint scan

[`scan1comp()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp.md)
tests the founder effects on all three ilr coordinates at once: one test
per marker, with `7 x 3 = 21` degrees of freedom.

``` r

joint <- scan1comp(sim$genoprobs, sim$pheno, sim$kinship)
chr <- rep(names(sim$map), lengths(sim$map))
peaks <- rbind(joint = tapply(joint[, 1], chr, max))
for (part in colnames(single_p)) {
  peaks <- rbind(peaks, tapply(single_p[, part], chr, max))
  rownames(peaks)[nrow(peaks)] <- part
}
round(peaks, 2)
#>            1    2    3
#> joint   8.06 2.68 2.78
#> CM     10.04 2.26 2.97
#> Fib     2.70 2.00 2.19
#> Endo    4.29 1.82 2.53
#> Immune  3.39 2.72 0.99
```

Each row is the largest `-log10 p` on each chromosome. The joint test
counts each locus once, its p-value already allows for every way the
composition could change, and its permutation threshold
([`scan1comp_perm()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp_perm.md))
covers the whole composition in one step.

## Scans of ilr coordinates depend on the basis

Scanning ilr coordinates one at a time avoids closure, but the answer
then depends on the basis. The first pivot coordinate lines up with the
simulated QTL. Rotate the basis, and the same signal is spread over
coordinates differently:

``` r

pivot <- comp_ilr(sim$pheno)
Q <- qr.Q(qr(withr::with_seed(5, matrix(stats::rnorm(9), 3))))
rotated <- comp_ilr(sim$pheno, comp_ilr_basis(4, rotation = Q,
                                              parts = colnames(sim$pheno)))
coord_peak <- function(Z) {
  Z <- unclass(Z)
  attr(Z, "basis") <- NULL
  out <- qtl2::scan1(sim$genoprobs, Z, sim$kinship)
  apply(out[names(sim$map[["1"]]), ], 2, function(lod) max(lod_to_p(lod, 7)))
}
round(rbind(pivot = coord_peak(pivot), rotated = coord_peak(rotated)), 2)
#>            z1   z2   z3
#> pivot   13.16 2.03 2.88
#> rotated  2.14 6.51 6.74
```

The joint test is the same in every basis, because it uses all
coordinates and their full genetic and residual covariance
([`vignette("qtl2comp")`](https://alexisgarretson.com/qtl2comp/articles/qtl2comp.md)
shows this with a balance basis).

## Scans of single log-ratios alongside the joint test

The joint test spends `7 x 3 = 21` degrees of freedom at every marker.
That suits a locus that shifts the whole composition. A locus that moves
a single log-ratio, though, adds signal to one direction and only noise
to the others, so the joint test loses power there. In a trial on the
Diversity Outbred open-field data of Recla et al. (2014), a locus on
chromosome 12 that moved only the share of time spent in the periphery
was clear in a scan of that log-ratio but fell short in the joint test.

[`scan1comp_lr()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp_lr.md)
scans log-ratios one at a time, each with 7 degrees of freedom. By
default it scans each part against the geometric mean of the rest.
`logratios = "coords"` scans each coordinate of a basis, such as a
balance basis from
[`comp_sbp_basis()`](https://alexisgarretson.com/compcore/reference/comp_sbp_basis.html),
and a character vector scans log-ratios chosen in advance.

``` r

by_part <- scan1comp_lr(sim$genoprobs, sim$pheno, sim$kinship)
chosen <- scan1comp_lr(sim$genoprobs, sim$pheno, sim$kinship,
                       logratios = "CM+Fib/Endo+Immune")
lr_peaks <- rbind(joint = tapply(joint[, 1], chr, max))
for (s in list(by_part, chosen)) {
  for (lr in colnames(s)) {
    lr_peaks <- rbind(lr_peaks, tapply(s[, lr], chr, max))
    rownames(lr_peaks)[nrow(lr_peaks)] <- lr
  }
}
round(lr_peaks, 2)
#>                        1    2    3
#> joint               8.06 2.68 2.78
#> CM/rest            10.48 2.21 1.82
#> Fib/rest            1.61 2.20 2.57
#> Endo/rest           2.72 2.10 3.01
#> Immune/rest         3.43 2.50 1.09
#> CM+Fib/Endo+Immune  4.61 1.40 1.95
```

The simulated QTL acts on cardiomyocytes against the rest, so that
log-ratio scores higher than the joint test at the same marker.

Several log-ratios are several tests at every marker.
[`scan1comp_lr_perm()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp_lr_perm.md)
permutes the genotypes once per permutation and scans every log-ratio
with the same shuffle; its `max` column, the largest `-log10 p` over
every log-ratio and the whole genome, gives a threshold that covers them
all.

``` r

lr_perm <- scan1comp_lr_perm(sim$genoprobs, sim$pheno, sim$kinship,
                             n_perm = 50, seed = 1)
summary(lr_perm, alpha = 0.1)
#> LOD thresholds (50 permutations)
#>     CM/rest Fib/rest Endo/rest Immune/rest  max
#> 0.1    2.77     2.73      2.98        3.09 4.08
```

Use at least 1,000 permutations in practice. Choose the log-ratios
before looking at the scans, and report them beside the joint scan
rather than instead of it: scans of coordinates depend on the basis, as
the previous section showed, and a locus whose effect falls between the
chosen log-ratios is split over them.

## Which parts move

A joint peak says that the composition changes, not which parts.
[`scan1comp_coef()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp_coef.md)
answers that with clr effects, which do not depend on the basis.

``` r

peak <- rownames(joint)[which.max(joint)]
eff <- scan1comp_coef(sim$genoprobs, sim$pheno, sim$kinship, marker = peak)
plot(eff)
```

![](joint-scans_files/figure-html/coef-1.png)

Founders A and B raise cardiomyocytes at the expense of the other parts,
the one effect that the single-part scans split into separate peaks.
