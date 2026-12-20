# Gene-by-environment scans

A gene-by-environment (G×E) locus is one whose allele effects on a
composition differ between environments: a diet, a sex, a drug, a
housing condition.
[`scan1comp()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp.md)
tests for one with `intcovar`, as
[`qtl2::scan1()`](https://rdrr.io/pkg/qtl2/man/scan1.html) does. This
article shows how to run that test, why it can be badly miscalibrated in
strain panels where the same strains are phenotyped in both
environments, and what to do instead.

The short version:

| Design | Test to use | Thresholds |
|----|----|----|
| One mouse per genotype, each in one environment (DO, F2, HS) | `scan1comp(intcovar = , test = "interaction")` | [`scan1comp_perm()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp_perm.md) with `perm_strata` by environment; check calibration |
| Inbred strains with replicates in **both** environments (BXD, CC) | [`scan1comp()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp.md) on [`comp_strain_response()`](https://alexisgarretson.com/qtl2comp/reference/comp_strain_response.md) | [`scan1comp_perm()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp_perm.md) on the strain responses |

``` r

library(qtl2comp)
library(compcore)
```

## The interaction test

With an interactive covariate `x` (say 0 for chow, 1 for high-fat diet),
the model at each marker adds the genotype columns times `x` to the
additive QTL model. Two tests are available:

- `test = "full"` (the default, as in qtl2) tests the QTL and its
  interaction together against the null model.
- `test = "interaction"` tests only the QTL-by-`x` terms against the
  model with an additive QTL. It asks whether the allele effects differ
  between environments, with `(alleles - 1) (D - 1)` degrees of freedom
  for one 0/1 covariate.

As in every
[`scan1comp()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp.md)
scan, the genetic and residual covariance matrices `G` and `E` are
fitted once under the null and then held fixed. That null has one
polygenic effect per individual, **the same in both environments**.
Everything below follows from that.

## A strain panel on two diets

Build a BXD-like panel by hand: 60 inbred strains from two founders, B
and D, with founder probabilities of 0 or 1 and a switch of founder
about every 5 markers.

``` r

base <- sim_comp_cross(n = 60, n_chr = 3, qtl_effect = NULL, seed = 1)
strains <- sub("ind", "BXD", rownames(base$pheno))

strain_probs <- lapply(base$genoprobs, function(p) {
  p <- p[, 1:2, , drop = FALSE]
  p[] <- 0
  p
})
withr::with_seed(5, {
  for (chr in names(strain_probs)) {
    p <- strain_probs[[chr]]
    for (i in seq_len(dim(p)[1])) {
      founder <- sample.int(2, 1)
      for (m in seq_len(dim(p)[3])) {
        if (stats::runif(1) < 1 / 5) founder <- 3 - founder
        p[i, founder, m] <- 1
      }
    }
    dimnames(p)[1:2] <- list(strains, c("B", "D"))
    strain_probs[[chr]] <- p
  }
})
attributes(strain_probs) <- attributes(base$genoprobs)
attr(strain_probs, "alleles") <- c("B", "D")
```

Four mice of each strain are fed chow and four a high-fat diet, so each
strain has eight replicates split across the two diets.

``` r

n_rep <- 4
design <- expand.grid(rep = seq_len(n_rep), diet = c("chow", "hfd"),
                      strain = strains, stringsAsFactors = FALSE)
mice <- with(design, paste(strain, diet, rep, sep = "_"))
mouse_strain <- setNames(design$strain, mice)
diet <- setNames(design$diet, mice)
hfd <- matrix(as.numeric(diet == "hfd"), dimnames = list(mice, "hfd"))

genoprobs <- strain_probs
for (chr in names(genoprobs)) {
  p <- strain_probs[[chr]][mouse_strain, , , drop = FALSE]
  dimnames(p)[[1]] <- mice
  genoprobs[[chr]] <- p
}
kinship <- qtl2::calc_kinship(genoprobs, "loco")
```

The composition is body composition as three parts: fat, lean and bone.
The simulation has

- a diet effect: the high-fat diet raises fat against lean;
- a polygenic strain effect, the same on both diets;
- **polygenic G×E**: a second polygenic strain effect that acts only on
  the high-fat diet, so strains differ in how much their composition
  responds to the diet, as real strains do;
- an additive QTL on chromosome 1 (the D allele raises fat against lean
  on both diets);
- a diet-specific QTL on chromosome 2 (the D allele raises fat against
  lean on the high-fat diet only);
- nothing on chromosome 3: the polygenic effects come from chromosomes 1
  and 2 only, so chromosome 3 is truly null and shows how a scan behaves
  where there is nothing to find.

``` r

parts <- c(Fat = 0.25, Lean = 0.70, Bone = 0.05)
basis <- comp_ilr_basis(3, parts = names(parts))
mu <- as.numeric(comp_ilr(rbind(parts), basis))
fat_lean <- crossprod(basis, parse_logratios("Fat/Lean", names(parts)))[, 1]

K_strain <- qtl2::calc_kinship(strain_probs[, c("1", "2")])
qtl_add <- dimnames(strain_probs[["1"]])[[3]][25]
qtl_int <- dimnames(strain_probs[["2"]])[[3]][25]

pheno <- withr::with_seed(2, {
  L <- chol(K_strain + diag(1e-6, nrow(K_strain)))
  draw <- function(v) crossprod(L, matrix(rnorm(60 * 2), 60)) * sqrt(v)
  polygenic <- draw(0.10)
  polygenic_gxe <- draw(0.10)
  rownames(polygenic) <- rownames(polygenic_gxe) <- strains
  d_add <- strain_probs[["1"]][, "D", qtl_add]
  d_int <- strain_probs[["2"]][, "D", qtl_int]
  x <- hfd[, 1]
  s <- mouse_strain
  Z <- matrix(mu, length(mice), 2, byrow = TRUE) +
    outer(x, 0.5 * fat_lean) +
    polygenic[s, ] + x * polygenic_gxe[s, ] +
    outer(d_add[s], 0.5 * fat_lean) +
    outer(x * d_int[s], 0.7 * fat_lean) +
    matrix(rnorm(length(mice) * 2, sd = 0.3), length(mice))
  comp_ilr_inv(Z, basis)
})
rownames(pheno) <- mice
```

## The mouse-level interaction scan is inflated

Run the interaction test on the mice, as you would in an outbred sample.
The scan warns that replicates of a strain differ in `intcovar`.

``` r

naive <- scan1comp(genoprobs, pheno, kinship, intcovar = hfd,
                   test = "interaction")
#> Warning: 60 group(s) of individuals with identical genotypes (replicates of a
#> strain) differ in `intcovar`. The model has no genotype-by-covariate random
#> effect, so polygenic interaction inflates the interaction test; use perm_blocks
#> by strain in scan1comp_perm(), or scan comp_strain_response().
plot(naive, base$map)
```

![](gene-by-environment_files/figure-html/naive-1.png)

The diet-specific QTL on chromosome 2 is there, but so is everything
else: chromosome 3 has no QTL of any kind, yet it is covered in
`-log10 p` values far above any usual threshold. A quick summary of
calibration is the genomic-control factor λ, the median of the test
statistics over the median of their null distribution, here taken over
chromosome 3, which has no QTL. It is close to 1 for a well-calibrated
scan (a little above 1 is normal for a polygenic trait in a panel with
long-range linkage). In a real genome, most markers are far from any
QTL, so λ over all markers works the same way.

``` r

lambda <- function(scan, chr = "3") {
  markers <- names(base$map[[chr]])
  df <- attr(scan, "df")[markers]
  stat <- stats::qchisq(10^-unclass(scan)[markers, 1], df,
                        lower.tail = FALSE)
  stats::median(stat) / stats::qchisq(0.5, stats::median(df))
}
additive <- scan1comp(genoprobs, pheno, kinship, addcovar = hfd)
c(interaction = lambda(naive), additive = lambda(additive))
#> interaction    additive 
#>   2.7301574   0.9757854
qtl2::find_peaks(naive, base$map, threshold = 4)
#>   lodindex lodcolumn chr pos       lod
#> 1        1     pheno   1  38  7.552749
#> 2        1     pheno   2  24 34.035815
#> 3        1     pheno   3  49  6.623653
```

The additive scan is fine; the interaction scan is not.

### Why replicates across environments matter

Take one strain whose composition happens to respond strongly to the
high-fat diet, for polygenic reasons. All four of its high-fat mice are
shifted together, the same way. The null model has one polygenic effect
per strain, shared by both diets, so it cannot absorb a shift that
appears on one diet only. The shift stays in the residual, which the
model treats as independent from mouse to mouse: the strain’s single
response is counted four times.

At any marker, the interaction term splits the strains into B and D
carriers and asks whether their diet responses differ. With 60 strain
responses, some split always lines up partly with the polygenic
responses by chance; counted four times over, that chance alignment
looks like strong evidence. The test has roughly 480 mice behind it in
the model’s view, but only 60 independent strain responses in reality.
This is the classic pseudoreplication problem of testing a
strain-by-treatment effect in a model that has no strain-by-treatment
term.

It depends on the design, not on compositions: a univariate
[`qtl2::scan1()`](https://rdrr.io/pkg/qtl2/man/scan1.html) with
`intcovar` on one log-ratio of these mice is inflated in the same way.
Two things are needed for it: polygenic G×E (common for diet, drug and
sex responses) and replicates of a genotype in more than one
environment. Without replicates (one mouse per genotype, as in Diversity
Outbred mice) no group of mice shares exactly the same response, and the
inflation is much milder; see the last section.

## Fix 1: scan each strain’s response

Collapse each strain to a single response: the Aitchison difference of
its mean compositions on the two diets, `closure(m_hfd / m_chow)`, where
each mean is the geometric mean over the strain’s mice. Its ilr
coordinates are the differences of the strain’s mean ilr coordinates, so
a QTL whose effect differs between diets is a QTL for the response, and
an additive QTL drops out.
[`comp_strain_response()`](https://alexisgarretson.com/qtl2comp/reference/comp_strain_response.md)
computes it.

``` r

response <- comp_strain_response(pheno, mouse_strain, diet)
head(response, 3)
#>            Fat       Lean      Bone
#> BXD1 0.5198994 0.13930500 0.3407956
#> BXD2 0.6046472 0.12323809 0.2721147
#> BXD3 0.8384007 0.04065677 0.1209426
attr(response, "n")[1:3, ]
#>       
#>        chow hfd
#>   BXD1    4   4
#>   BXD2    4   4
#>   BXD3    4   4
```

A response is a composition of relative changes, not a body composition:
its parts say how much each part grew on the high-fat diet relative to
the others, so a strain whose fat rose against lean on the high-fat diet
has a large `Fat` share in its response.

Now each strain is one row, and the polygenic G×E is the polygenic
variance of the response, which the kinship term of an ordinary scan
models. Scan it with the strain genotypes:

``` r

kinship_strain <- qtl2::calc_kinship(strain_probs, "loco")
out <- scan1comp(strain_probs, response, kinship_strain)
plot(out, base$map)
```

![](gene-by-environment_files/figure-html/response-scan-1.png)

``` r

lambda(out)
#> [1] 0.9512208
```

The calibration is back, the diet-specific QTL on chromosome 2 stands
out, and the additive QTL on chromosome 1 is gone, as it should be from
a test of interaction. Permutation thresholds come from the strain
responses too; there are no replicates left to keep together.

``` r

perm <- scan1comp_perm(strain_probs, response, kinship_strain,
                       n_perm = 200, seed = 1)
summary(perm, alpha = c(0.05, 0.1))
#> LOD thresholds (200 permutations)
#>      pheno
#> 0.05  3.12
#> 0.1   2.91
qtl2::find_peaks(out, base$map, threshold = summary(perm, alpha = 0.1))
#>   lodindex lodcolumn chr pos      lod
#> 1        1     pheno   2  24 8.639188
```

Use at least 1,000 permutations in practice; 200 keep this article
quick.

Two caveats. The geometric means give every strain equal weight, so
strains with very unequal numbers of mice are treated as equally
precise. And the strain-level scan has as many observations as strains:
with 50 to 60 strains, only large interaction effects are detectable,
which is the true power of this design for G×E, not a cost of the
method.

## Fix 2: permute whole strains

If you want to keep the mouse-level test, its thresholds must come from
permutations that move whole strains, each with all of its mice on both
diets. `perm_blocks` does this: every permuted data set keeps the
strains’ polygenic responses intact and only reassigns which genotypes
they carry, so the inflation is in the null distribution too.

``` r

perm_blocks <- scan1comp_perm(genoprobs, pheno, kinship, intcovar = hfd,
                              test = "interaction", n_perm = 50,
                              perm_blocks = mouse_strain, seed = 1)
#> Warning: 60 group(s) of individuals with identical genotypes (replicates of a
#> strain) differ in `intcovar`. The model has no genotype-by-covariate random
#> effect, so polygenic interaction inflates the interaction test; use perm_blocks
#> by strain in scan1comp_perm(), or scan comp_strain_response().
summary(perm_blocks, alpha = c(0.05, 0.1))
#> LOD thresholds (50 permutations)
#>      pheno
#> 0.05  11.0
#> 0.1   10.2
max(naive[names(base$map[["2"]]), ])
#> [1] 34.03581
```

The threshold is far above the usual range, which is the inflation
showing through, ; the simulated diet-specific QTL on chromosome 2 is
large enough to clear it. These thresholds are valid. The mouse-level
p-values are still not: only the permutation threshold can be read, and
it needs many more permutations of a slower scan. When every strain was
measured in both environments, prefer Fix 1, whose p-values are
calibrated directly. Permuting mice one at a time (no `perm_blocks`)
breaks the strains up and gives thresholds that are far too low.

## Checking a candidate: effects in each environment

Whatever the scan, look at the allele effects separately in each
environment before calling a locus diet-specific. A G×E locus shows
effects that differ between diets; an additive one shows the same effect
in both.

``` r

effect_by_diet <- function(chr, marker) {
  sapply(c("chow", "hfd"), function(d) {
    keep <- mice[diet == d]
    probs <- lapply(genoprobs, function(p) p[keep, , , drop = FALSE])
    attributes(probs) <- attributes(genoprobs)
    K <- qtl2::calc_kinship(probs, "loco")
    eff <- scan1comp_coef(probs, pheno[keep, ], K, marker = marker)
    eff$clr["D", ] - eff$clr["B", ]
  })
}
round(effect_by_diet("1", qtl_add), 2)
#>       chow   hfd
#> Fat   0.54  0.57
#> Lean -0.45 -0.38
#> Bone -0.09 -0.19
round(effect_by_diet("2", qtl_int), 2)
#>       chow   hfd
#> Fat   0.02  0.73
#> Lean  0.04 -0.61
#> Bone -0.06 -0.12
```

Each table gives the clr effect of the D allele relative to B on each
part, in each diet. At the additive QTL the effects agree; at the
interaction QTL they are near zero on chow and large on the high-fat
diet. Separate fits also allow each diet its own `G` and `E`, which
guards against a second, milder problem: the joint scans assume the same
residual covariance in both environments, and a diet that changes the
variance of the composition can make a marker look interactive.

## Outbred samples

In Diversity Outbred mice, heterogeneous stocks or F2 crosses, each
mouse is its own genotype and lives in one environment, so there are no
replicates to count twice. Polygenic G×E is still present and is still
missing from the null model, but only relatives share it, and only in
part. The inflation is then usually mild, yet not zero, so check λ for
the interaction scan before reading its p-values, and set thresholds
with
[`scan1comp_perm()`](https://alexisgarretson.com/qtl2comp/reference/scan1comp_perm.md)
and `perm_strata` by environment, which keeps each environment’s own
sample of genotypes.

Here is the same polygenic G×E in a simulated outbred sample of 400
mice, half on each diet, with no QTL:

``` r

ob <- sim_comp_cross(n = 400, n_chr = 3, qtl_effect = NULL,
                     parts = parts, seed = 7)
ob_diet <- matrix(rep(0:1, 200), dimnames = list(rownames(ob$pheno), "hfd"))
K <- qtl2::calc_kinship(ob$genoprobs)
ob_pheno <- withr::with_seed(8, {
  L <- chol(2 * K + diag(1e-6, nrow(K)))
  gxe <- crossprod(L, matrix(rnorm(400 * 2), 400)) * sqrt(0.10)
  Z <- unclass(comp_ilr(ob$pheno, basis)) + ob_diet[, 1] * gxe
  comp_ilr_inv(Z, basis)
})
rownames(ob_pheno) <- rownames(ob$pheno)
ob_scan <- scan1comp(ob$genoprobs, ob_pheno, ob$kinship, intcovar = ob_diet,
                     test = "interaction")
lambda(ob_scan)
#> [1] 0.8880869
```

Here λ stays close to 1. Larger samples, closer relatives (such as
siblings in both environments) or stronger G×E push it up, so check it
in every interaction scan.

## A real example

In 526 BXD males from the Auwerx1 study (Mouse Phenome Database), with
about four mice per strain on each of chow and a high-fat diet, the
mouse-level interaction scan of the fat/lean composition had λ of 5.3 to
5.9 at three ages, about 40% of markers had p \< 0.05, and strain-block
permutation thresholds were 12 to 14 on the `-log10 p` scale. The
response scan of the same data had λ of 1.2 to 1.3 and 5% thresholds
near 3.8. The polygenic diet response was heritable (0.24 to 0.57), but
no single locus explained it at genome-wide significance, and the
fat/lean locus on chromosome 11 proved additive: the D allele had the
same effect on both diets.
