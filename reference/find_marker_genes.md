# Marker genes of each cell type

Picks the genes most specific to each cell type from a gene-by-type
signature, such as the mean expression of each gene in each cell type of
a single-cell reference used for deconvolution. A gene's specificity for
type `t` is `log2((x_t + pseudo) / (mean of the other types + pseudo))`,
among genes with `x_t` above `min_expr` and specificity of at least
`min_lfc`. Genes expressed alike in every type, such as housekeeping
genes, are never markers, so a type can get fewer than `n_top` genes.

## Usage

``` r
find_marker_genes(
  signature,
  n_top = 100,
  min_expr = 0.5,
  pseudo = 0.01,
  min_lfc = 1
)
```

## Arguments

- signature:

  Numeric matrix with genes as rows (named) and cell types as columns
  (named), on a normalised scale such as counts per 10,000.

- n_top:

  Number of marker genes to keep per cell type; `Inf` keeps every gene
  that passes `min_expr` and `min_lfc`.

- min_expr:

  Minimum expression in the cell type itself.

- pseudo:

  Pseudocount added before taking the ratio.

- min_lfc:

  Minimum specificity (log2 fold change over the mean of the other
  types). The default, 1, keeps genes at least twice as high in the type
  as elsewhere.

## Value

A named list with one character vector of genes per cell type, most
specific first.

## Details

The top 100 genes per type are a convenient screen, but a deconvolution
method does not read only those: BayesPrism, for example, can use every
gene in its reference, so a gene outside the top 100 with a strong eQTL
can still move an estimated proportion. For a wider screen, use
`n_top = Inf`, which keeps every gene that passes `min_expr` and
`min_lfc`, and raise `min_lfc` (to 2, say) to set the minimum
specificity a gene needs to count.

## See also

Other marker screen:
[`screen_marker_eqtl()`](https://alexisgarretson.com/qtl2comp/reference/screen_marker_eqtl.md)

## Examples

``` r
signature <- rbind(Myh6 = c(CM = 50, Fib = 0.1, Endo = 0.2),
                   Col1a1 = c(1, 80, 0.5),
                   Pecam1 = c(0.3, 0.2, 40),
                   Actb = c(30, 30, 30))
find_marker_genes(signature, n_top = 2)
#> $CM
#> [1] "Myh6"
#> 
#> $Fib
#> [1] "Col1a1"
#> 
#> $Endo
#> [1] "Pecam1"
#> 
```
