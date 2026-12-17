# qtl2comp

QTL mapping of compositional traits, such as cell-type proportions, with
[R/qtl2](https://kbroman.org/qtl2/). Proportions are mapped to isometric
log-ratio coordinates with
[compcore](https://github.com/alexis-catherine/compcore) and scanned
jointly with a multivariate linear mixed model, so results do not depend
on the choice of log-ratio basis.

## Installation

``` r

# install.packages("remotes")
remotes::install_github("alexis-catherine/qtl2comp")
```

## Example

``` r

library(qtl2comp)
sim <- sim_comp_cross(n = 200, seed = 1)
out <- scan1comp(sim$genoprobs, sim$pheno, sim$kinship)
plot(out, sim$map)
eff <- scan1comp_coef(sim$genoprobs, sim$pheno, sim$kinship,
                      marker = rownames(out)[which.max(out)])
plot(eff)
```

See
[`vignette("qtl2comp")`](https://alexisgarretson.com/qtl2comp/articles/qtl2comp.md)
and, for deconvolved cell types,
[`vignette("marker-screen")`](https://alexisgarretson.com/qtl2comp/articles/marker-screen.md).

## Possible future additions

- Scans of single named log-ratios.
- A scan across a grid of zero-replacement values.
- Separate X chromosome permutation thresholds.
- Leave-marker-out deconvolution checks for flagged peaks.
