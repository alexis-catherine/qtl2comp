# qtl2comp

<!-- badges: start -->
[![R-CMD-check](https://github.com/alexis-catherine/qtl2comp/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/alexis-catherine/qtl2comp/actions/workflows/R-CMD-check.yaml)
<!-- badges: end -->

QTL mapping of compositional traits, such as cell-type proportions, with
[R/qtl2](https://kbroman.org/qtl2/). Proportions are mapped to isometric
log-ratio coordinates with [compcore](https://alexisgarretson.com/compcore/)
and scanned jointly with a multivariate linear mixed model, so results do
not depend on the choice of log-ratio basis. Scans of single log-ratios,
such as each part against the rest, can be run alongside the joint scan.
Scans report `-log10 p`, not LOD, so LOD thresholds from single-trait
qtl2 scans do not apply; use the permutation thresholds.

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

Scans and permutations spend most of their time in matrix products, so
R linked to an optimised BLAS (OpenBLAS on Linux, Accelerate on macOS, or
MKL) runs them several times faster than R's reference BLAS.

To run the tests on Debian or Ubuntu, building testthat's dependency fs
from source needs the libuv headers: `sudo apt install libuv1-dev`.

## Example

```r
library(qtl2comp)
sim <- sim_comp_cross(n = 200, seed = 1)
out <- scan1comp(sim$genoprobs, sim$pheno, sim$kinship)
plot(out, sim$map)
perm <- scan1comp_perm(sim$genoprobs, sim$pheno, sim$kinship, n_perm = 1000)
qtl2::find_peaks(out, sim$map, threshold = summary(perm))
eff <- scan1comp_coef(sim$genoprobs, sim$pheno, sim$kinship,
                      marker = rownames(out)[which.max(out)])
plot(eff)
```

See [Get started](https://alexisgarretson.com/qtl2comp/articles/qtl2comp.html)
and, for deconvolved cell types, the
[marker-gene screen](https://alexisgarretson.com/qtl2comp/articles/marker-screen.html).

## Possible future additions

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
