# Simulate a composition in a multi-parent cross

Simulates founder allele probabilities for `n` individuals, a kinship
matrix computed from them, and a composition whose ilr coordinates have
a polygenic part, a residual part, and optionally one QTL. Meant for
examples and tests; the genotypes are a mosaic of founder haplotypes,
switching founder about every 5 markers, without a real breeding design.

## Usage

``` r
sim_comp_cross(
  n = 200,
  n_chr = 3,
  n_markers = 50,
  parts = c(CM = 0.55, Fib = 0.25, Endo = 0.15, Immune = 0.05),
  h2 = 0.3,
  qtl_effect = "default",
  n_founders = 8,
  seed = NULL
)
```

## Arguments

- n:

  Number of individuals.

- n_chr:

  Number of chromosomes.

- n_markers:

  Markers per chromosome, 1 cM apart.

- parts:

  Mean composition, named by part.

- h2:

  Share of variance in each ilr coordinate that is polygenic. The
  polygenic part is drawn from `N(0, h2 * 2K)`, the scale
  [`est_comp_vc()`](https://alexisgarretson.com/qtl2comp/reference/est_comp_vc.md)
  fits, so `G = h2 * I` and `E = (1 - h2) * I`. The realised share
  differs a little because `diag(2K)` is not exactly 1.

- qtl_effect:

  Effect on each ilr coordinate of each founder allele dose at the QTL:
  a `n_founders x (D-1)` matrix, or `NULL` for no QTL. The default puts
  a QTL in the middle of chromosome 1 with founders A and B raising the
  first coordinate.

- n_founders:

  Number of founders.

- seed:

  Random seed. The session's random numbers are not changed.

## Value

A list with `genoprobs` (class `calc_genoprob`, allele probabilities),
`map`, `kinship` (a list of LOCO matrices), `pheno` (proportions, ids as
row names), `basis` and `qtl` (the QTL marker).

## Examples

``` r
sim <- sim_comp_cross(n = 50, n_chr = 2, seed = 1)
str(sim$pheno)
#>  num [1:50, 1:4] 0.419 0.858 0.793 0.565 0.358 ...
#>  - attr(*, "dimnames")=List of 2
#>   ..$ : chr [1:50] "ind1" "ind2" "ind3" "ind4" ...
#>   ..$ : chr [1:4] "CM" "Fib" "Endo" "Immune"
```
