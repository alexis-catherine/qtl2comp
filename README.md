# qtl2comp

<!-- badges: start -->
[![R-CMD-check](https://github.com/alexis-catherine/qtl2comp/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/alexis-catherine/qtl2comp/actions/workflows/R-CMD-check.yaml)
<!-- badges: end -->

QTL mapping of compositional traits, such as cell-type proportions, with
[R/qtl2](https://kbroman.org/qtl2/). Proportions are mapped to isometric
log-ratio coordinates with [compcore](https://alexisgarretson.com/compcore/)
and scanned jointly with a multivariate linear mixed model, so results do
not depend on the choice of log-ratio basis.

It is built for multi-parent and recombinant inbred mouse populations
(Diversity Outbred, Collaborative Cross, BXD) and reports founder effects
as centred log-ratio effects. It shares its transforms with
[compQG](https://alexisgarretson.com/compQG/) through compcore.

Documentation: <https://alexisgarretson.com/qtl2comp/>

## Installation

```r
# install.packages("remotes")
remotes::install_github("alexis-catherine/qtl2comp")
```

## Example

```r
library(qtl2comp)
sim <- sim_comp_cross(n = 200, seed = 1)
out <- scan1comp(sim$genoprobs, sim$pheno, sim$kinship)
plot(out, sim$map)
eff <- scan1comp_coef(sim$genoprobs, sim$pheno, sim$kinship,
                      marker = rownames(out)[which.max(out)])
plot(eff)
```

See [Get started](https://alexisgarretson.com/qtl2comp/articles/qtl2comp.html)
and, for deconvolved cell types, the
[marker-gene screen](https://alexisgarretson.com/qtl2comp/articles/marker-screen.html).

## Possible future additions

- Scans of single named log-ratios.
- A scan across a grid of zero-replacement values.
- Separate X chromosome permutation thresholds.
- Checks that drop one marker gene at a time from the deconvolution, for
  peaks flagged by the marker screen.

## Related packages

Sibling packages: [compQG](https://alexisgarretson.com/compQG/) (animal
models of compositions), [rrQG](https://alexisgarretson.com/rrQG/) (random
regression for non-compositional traits) and
[compcore](https://alexisgarretson.com/compcore/) (shared log-ratio tools).

## Citation

`citation("qtl2comp")` gives the reference to cite. Please also cite
R/qtl2 (`citation("qtl2")`).

## Getting help

Report bugs and ask questions at
<https://github.com/alexis-catherine/qtl2comp/issues>, with a small
reproducible example (`sim_comp_cross()` makes one quickly).
