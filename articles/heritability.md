# Heritability and genetic correlations

[`est_comp_vc()`](https://alexisgarretson.com/qtl2comp/reference/est_comp_vc.md)
fits the null model of a scan on its own: genetic and residual
covariance matrices, `G` and `E`, of the ilr coordinates of a
composition, with a kinship matrix for the genetic part. `G` and `E`
play the roles that compcore and compQG call `VA` and `VR`, so they go
straight into the `VA` and `VR` arguments of compcore’s functions. This
article turns that fit into heritabilities and genetic correlations on
the log-ratio and proportion scales, with the tools in compcore. The
ideas are set out in
[`vignette("compositional-primer", package = "compcore")`](https://alexisgarretson.com/compcore/articles/compositional-primer.html).

``` r

library(qtl2comp)
library(compcore)
```

## Fit

Simulate 400 mice with four cell types and no QTL.
[`sim_comp_cross()`](https://alexisgarretson.com/qtl2comp/reference/sim_comp_cross.md)
draws the ilr coordinates with genetic covariance `2K (x) h2 I` and
residual covariance `I (x) (1 - h2) I`, on the same scale as
[`est_comp_vc()`](https://alexisgarretson.com/qtl2comp/reference/est_comp_vc.md)
(see below), so every log-ratio has true heritability `h2`.

``` r

sim <- sim_comp_cross(n = 400, n_chr = 3, h2 = 0.4, qtl_effect = NULL,
                      seed = 2)
K <- qtl2::calc_kinship(sim$genoprobs)
vc <- est_comp_vc(sim$pheno, K)
vc
#> Genetic and residual covariance of 4 parts, 400 individuals; REML log-likelihood -1623.89 after 21 EM iterations 
#> Heritability of pairwise log-ratios, G / (G + E) as in qtl2::est_herit() (summary() rescales G to the sample):
#>      CM/Fib     CM/Endo    Fib/Endo   CM/Immune  Fib/Immune Endo/Immune 
#>       0.445       0.301       0.394       0.371       0.425       0.334
```

The printout gives the heritability of every pairwise log-ratio,
`variation_matrix(G) / variation_matrix(G + E)`. None of these depends
on the ilr basis.

As in
[`qtl2::est_herit()`](https://rdrr.io/pkg/qtl2/man/est_herit.html), the
genetic covariance among mice is `2K (x) G`: qtl2’s kinship `K` is the
probability that two alleles are shared, and twice it is the additive
relationship matrix. With two parts, `G / (G + E)` is the heritability
[`qtl2::est_herit()`](https://rdrr.io/pkg/qtl2/man/est_herit.html) gives
for the single log-ratio. The genetic variance among the mice measured
is `G` times the mean of the diagonal of `2K` minus the mean of its
off-diagonal, because relatedness that all mice share adds no variance
among them. Here that factor is

``` r

vc$kinship_scale - vc$kinship_shared
#> [1] 0.8732923
```

## Summaries in one call

[`summary()`](https://rdrr.io/r/base/summary.html) gives the usual
basis-free summaries at once: the trace heritability `h2_trace`,
`tr(G) / tr(G + E)`; its range over all log-contrasts (`h2_min`,
`h2_max`); the leading genetic direction g_max as clr loadings with its
share of `tr(G)`; and the heritability of every pairwise log-ratio with
the genetic correlations among them. It calls
[`compcore::comp_vc_summary()`](https://alexisgarretson.com/compcore/reference/comp_vc_summary.html).

The trace of an ilr-scale covariance matrix is the sum of the clr
variances, the total variance of the composition, so `h2_trace` is the
share of that total that is genetic. It is one number for the whole
composition rather than the heritability of any one log-ratio, and it
always lies between `h2_min` and `h2_max`.

``` r

s <- summary(vc)
round(s[c("h2_trace", "h2_min", "h2_max", "gmax_share")], 3)
#>   h2_trace     h2_min     h2_max gmax_share 
#>      0.346      0.264      0.442      0.418
round(s[grep("^h2_logratio", names(s))], 3)
#>      h2_logratio[CM/Fib]     h2_logratio[CM/Endo]   h2_logratio[CM/Immune] 
#>                    0.412                    0.274                    0.340 
#>    h2_logratio[Fib/Endo]  h2_logratio[Fib/Immune] h2_logratio[Endo/Immune] 
#>                    0.362                    0.392                    0.305
```

By default [`summary()`](https://rdrr.io/r/base/summary.html) first
multiplies `G` by that factor, so that heritabilities are shares of the
variance among the mice measured. The factor is about 1 in BXD strains,
1.75 in the CC, 0.9 in the DO and 0.4 to 0.5 in an F2.
`subtract_shared = FALSE` multiplies by the mean of `diag(2K)` alone, as
earlier versions did, which overstates that share. With
`sample_scale = FALSE` it uses `G` as fitted, matching the printout
above and
[`qtl2::est_herit()`](https://rdrr.io/pkg/qtl2/man/est_herit.html); the
simulated heritability of 0.4 is on that scale. Say which one a table
reports.

``` r

round(summary(vc, sample_scale = FALSE)["h2_trace"], 3)
#> h2_trace 
#>    0.377
```

The fit is by REML by default. ML estimates of `G` are biased downward
by the covariates, and the gap can be several hundredths of heritability
with a few hundred mice and many covariates
([`?est_comp_vc`](https://alexisgarretson.com/qtl2comp/reference/est_comp_vc.md)).
When an analysis plan or another program fixes ML, fit with
`reml = FALSE` and say so.

## Log-ratios chosen in advance

Most studies have a few log-ratios with a biological meaning, such as
one cell type against the rest or against a reference type.
[`parse_logratios()`](https://alexisgarretson.com/compcore/reference/parse_logratios.html)
writes them as clr weights, and
[`logratio_summaries()`](https://alexisgarretson.com/compcore/reference/logratio_summaries.html)
gives their heritabilities and genetic correlations. A `+` takes a
geometric mean.

``` r

W <- parse_logratios(c("CM/Fib+Endo+Immune", "Fib/Endo", "Immune/Endo"),
                     colnames(sim$pheno))
round(logratio_summaries(vc$G, vc$G + vc$E, vc$basis, W), 3)
#>               h2_logratio[CM/Fib+Endo+Immune] 
#>                                         0.366 
#>                         h2_logratio[Fib/Endo] 
#>                                         0.394 
#>                      h2_logratio[Immune/Endo] 
#>                                         0.334 
#>    rG_logratio[CM/Fib+Endo+Immune ~ Fib/Endo] 
#>                                        -0.181 
#> rG_logratio[CM/Fib+Endo+Immune ~ Immune/Endo] 
#>                                        -0.036 
#>           rG_logratio[Fib/Endo ~ Immune/Endo] 
#>                                         0.359
```

The true heritability of every log-ratio is 0.4. Two log-ratios that
share a part are genetically correlated even when `G` is a multiple of
the identity, because they share that part’s variation: here the true
genetic correlations are 0 for the first two pairs and 0.5 for
`Fib/Endo` with `Immune/Endo`. These correlations are free of closure,
and they are the ones to report as genetic correlations within a
composition.

## Proportion scale

[`comp_to_proportion()`](https://alexisgarretson.com/compcore/reference/comp_to_proportion.html)
maps `G` and `E` to the proportions. The default `"exact"` method
integrates over the phenotypic distribution by Monte Carlo; the
ilr-scale mean is the intercept of the null fit.

``` r

props <- comp_to_proportion(vc$B["intercept", ], vc$G, vc$E, vc$basis,
                            n_mc = 2e4, seed = 1)
round(props$h2, 3)
#>     CM    Fib   Endo Immune 
#>  0.373  0.431  0.236  0.284
round(props$rG, 2)
#>           CM   Fib  Endo Immune
#> CM      1.00 -0.82 -0.21  -0.19
#> Fib    -0.82  1.00 -0.19  -0.26
#> Endo   -0.21 -0.19  1.00  -0.01
#> Immune -0.19 -0.26 -0.01   1.00
```

Proportion-scale heritabilities differ from log-ratio ones, and from
part to part, although every log-ratio has the same true heritability:
each proportion is a nonlinear function of all the coordinates, so its
genetic and residual variances are not in a fixed ratio. The genetic
correlations of the proportions are partly forced by closure: the
genetic covariances of each part with all the others add up to minus its
own genetic variance. Report them only when the question is about the
percentages as measured.

With covariates, give `mu` as the matrix of fixed-effect predictions,
one row per mouse, so that the Monte Carlo integral averages over the
covariate values in the data. Take the columns that the fit kept,
because
[`est_comp_vc()`](https://alexisgarretson.com/qtl2comp/reference/est_comp_vc.md)
drops covariates that are constant or that duplicate others:

``` r

C <- cbind(intercept = 1, addcovar[vc$ids, , drop = FALSE])
C <- C[, rownames(vc$B), drop = FALSE]
props <- comp_to_proportion(C %*% vc$B, vc$G, vc$E, vc$basis, seed = 1)
```

## How sure to be

[`est_comp_vc()`](https://alexisgarretson.com/qtl2comp/reference/est_comp_vc.md)
gives point estimates only, and they are noisy. In repeated simulations
of 400 mice like the one above, log-ratio heritabilities have a standard
deviation of about 0.1, as the spread of the pairwise values in the
printout suggests, and genetic correlations vary much more. For
intervals, refit on data simulated from the estimates (a parametric
bootstrap), or fit the same composition in a Bayesian animal model with
compQG.
